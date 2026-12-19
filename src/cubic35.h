// Resolution at third order, including a singular stationary Hessian.
// At this stage only stationary minimizers on strict data need coverage.
// No stationarity or second-order condition is imposed on the witness.
#ifndef PRABHAKAR_CUBIC35_H
#define PRABHAKAR_CUBIC35_H
namespace cubic35 {
using namespace bv34;
// A contour refusal at a high level must not suppress successes on a fixed
// coarser grid, which ensure consistency as the shape intervals contract.
inline B kernel(const Shape& s,const B& r,int lev,B& W,B& C){
    bool ok=false;B answer,score;
    for(int j=0;;){
        try{
            auto t=radial(s.f,s.a,s.v,s.de,s.al,r,s.d,j);
            auto u=radial(s.f,s.a,s.v,s.de,s.al,r,s.d+2,j);
            B a=-(s.k*logb(r)+t.first),w=r*t.second,c=w*(w-r*u.second);
            fin(a);fin(w);fin(c);
            B size;
            for(const B& x:{a,w,c})size=size+high(x)-low(x);
            if(!ok||arb_lt(size,score)){ok=true;score=size;answer=a;W=w;C=c;}
        }catch(const Miss&){}
        if(s.f<3||j>=lev||(j>0&&j>lev/2))break;
        j=j==0?1:2*j;
    }
    if(!ok)throw Miss();
    return answer;
}
#include "quartic37.h"
inline List run(List req,int n,int d,int lev){
    int f=as<int>(req["family"]),h=f==1?1:f==4?3:2,D=d+1,m=d*(d+3)/2;
    if(f<1||f>4)throw Miss();
    bool group=as<bool>(req["chart33"]);
    IntegerVector count=req["count"];int N=count.size(),total=0;
    if(N<1||N>n)throw Miss();
    for(int t:count){if(t<=0||t>n)throw Miss();total+=t;}
    V a=readvec(req["lo"]),b=readvec(req["hi"]),Y=readvec(req["Y35"]),s(h);
    if(total!=n||Y.size()!=size_t(N*d)||a.size()!=size_t(h+(group?N:m))||
       b.size()!=a.size())throw Miss();
    for(int j=0;j<h;++j)s[j]=hull(a[j],b[j]);
    Shape th(f,d,s);
    B R=rational(as<std::string>(req["radius35"]));
    B L=rational(as<std::string>(req["lip35"]));
    B T=rational(as<std::string>(req["norm35"]));
    B one(1),half(.5),nn(n),tau=R*L;
    pos(R);pos(L);pos(T);if(!arb_le(R,B(.125)))throw Miss();
    List exclude=List::create(_["exclude"]=true);
    B J=nn*B(.5*d)*logb(B(2)*pib());
    V center(m);
    auto col=[&](int j){return d+j*(j+1)/2;};
    auto row=[](int j){return j*(j+3)/2;};
    if(!group){
        J=J+nn*half*logb(rational(as<std::string>(req["jac"])));
        for(int j=0;j<m;++j)center[j]=(a[h+j]+b[h+j])*half;
    }else{
        // Here Y contains the original, distinct observations.
        // Form an exactly represented nearby triangular reference.
        V w(N),mu(d);B sum;
        for(int i=0;i<N;++i){
            w[i]=(a[h+i]+b[h+i])*B(.5*count[i]);pos(w[i]);sum=sum+w[i];
            for(int j=0;j<d;++j)arb_addmul(mu[j],w[i],Y[d*i+j],pr);
        }
        for(int j=0;j<d;++j){mu[j]=mu[j]/sum;center[j]=point(mu[j]);}
        Mat A(d),F(d);
        for(int i=0;i<N;++i)for(int j=0;j<d;++j){
            B v=w[i]*(Y[d*i+j]-mu[j])/nn;
            for(int k=0;k<=j;++k)arb_addmul(A.at(j,k),v,Y[d*i+k]-mu[k],pr);
        }
        for(int j=0;j<d;++j)for(int k=0;k<j;++k)arb_set(A.at(k,j),A.at(j,k));
        if(!arb_mat_cho(F.m,A.m,pr))throw Miss();
        V diff(d*D);B norm;
        for(int j=0;j<d;++j)for(int k=0;k<=d;++k){
            if(k>j&&k!=d)continue;
            B y=k==d?mu[j]:j35::get(F,j,k);
            if(k<d)center[col(j)+k]=point(y);
            B t=point(y)-y;
            for(int l=0;l<j;++l)arb_submul(t,F.at(j,l),diff[l*D+k],pr);
            diff[j*D+k]=t/j35::get(F,j,j);
            norm=norm+sq33(diff[j*D+k]);
        }
        if(!arb_le(norm,sq33(R/B(8))))throw Miss();
    }
    if(req.containsElementNamed("quartic37"))
        return fourth(th,n,d,lev,group,Y,count,center,J,R,L,as<bool>(req["critical37"]));
    V g(m),x(d),p(m),v(m);
    Mat H(m),K(m),Inv(m);
    CharacterVector origin(m);
    for(int j=0;j<d;++j){
        int k=row(j)+j;
        J=J+nn*logb(center[col(j)+j]);
        g[k]=-nn;arb_set(H.at(k,k),nn);
    }
    for(int i=0;i<N;++i){
        B u;
        for(int j=0;j<d;++j){
            B t=Y[d*i+j]-center[j];
            for(int k=0;k<j;++k)arb_submul(t,center[col(j)+k],x[k],pr);
            x[j]=t/center[col(j)+j];fin(x[j]);
            u=u+half*sq33(x[j]);
            int r=row(j);
            for(int k=0;k<=j+1;++k){
                v[r+k]=k>j?B(-1):x[k];
                p[r+k]=x[j]*v[r+k];
            }
        }
        // The universal estimate needs only T. Leave slack at both
        // comparisons so equality cannot prevent eventual resolution.
        B t=one+B(2)*u;
        if(arb_gt(t,T*B(.75)))return exclude;
        if(!arb_le(t,T))throw Miss();
        B W,C,y=kernel(th,one/(one+u),lev,W,C);
        J=J+B(count[i])*y;W=W*B(count[i]);C=C*B(count[i]);
        for(int j=0;j<d;++j){
            int r=row(j);
            for(int k=r;k<=r+j+1;++k){
                arb_addmul(g[k],W,p[k],pr);
                B hess=C*p[k],gram=W*v[k];
                for(int l=0;l<=k;++l)arb_addmul(H.at(k,l),hess,p[l],pr);
                for(int l=r;l<=k;++l)arb_addmul(H.at(k,l),gram,v[l],pr);
            }
        }
    }
    for(int k=0;k<m;++k){
        for(int j=0;j<k;++j)arb_set(H.at(j,k),H.at(k,j));
        arb_add(H.at(k,k),H.at(k,k),B(5)*tau,pr);
    }
    // H now holds P. The regularized inverse always exists for the
    // point matrix, even on cells containing no stationary point.
    arb_mat_mul(K.m,H.m,H.m,pr);
    for(int k=0;k<m;++k)arb_add(K.at(k,k),K.at(k,k),sq33(tau),pr);
    if(!arb_mat_inv(Inv.m,K.m,pr))throw Miss();
    V y(m),r(m),dy(m);
    B norm,dnorm;
    for(int k=0;k<m;++k)for(int j=0;j<m;++j)arb_submul(r[k],H.at(k,j),g[j],pr);
    for(int k=0;k<m;++k){
        for(int j=0;j<m;++j)arb_addmul(y[k],Inv.at(k,j),r[j],pr);
        norm=norm+sq33(y[k]);dy[k]=point(y[k]);dnorm=dnorm+sq33(dy[k]);
    }
    if(arb_gt(norm,sq33(B(2.75)*R)))return exclude;
    if(!arb_le(dnorm,sq33(B(3)*R)))throw Miss();
    auto model=[&](const V& w){
        B F=J;
        for(int k=0;k<m;++k){
            B t;
            for(int j=0;j<m;++j)arb_addmul(t,H.at(k,j),w[j],pr);
            F=F+w[k]*(g[k]+half*t);
        }
        return F;
    };
    B lb=model(y)-B(4)*tau*sq33(R),ub=model(dy);
    CharacterVector step(m);
    for(int k=0;k<m;++k){
        step[k]=endpt(dy[k],false);
        if(group)origin[k]=endpt(center[k],false);
    }
    return List::create(_["lb"]=endpt(lb,false),_["ub"]=endpt(ub,true),
        _["step"]=step,_["origin"]=origin,_["exclude"]=false);
}
}
static List cubic35run(List req,int n,int d,int lev){
    try{return cubic35::run(req,n,d,lev);}catch(const Miss&){return List::create();}
}
#endif
