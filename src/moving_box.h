// Closed-shape certificates, including stationary enclosures at a=1/2.
// This file is included once by fixed_cert.cpp. See inst/moving-box.md.
namespace pnfix {
#include "box_ordinary.h"
namespace cell {
thread_local slong pr=160;
using B=Ball;
B real(double s){B t;arb_set_d(t,s);return t;}
B plus(const B& a,const B& b){B r;arb_add(r,a,b,pr);return r;}
B sub(const B& a,const B& b){B r;arb_sub(r,a,b,pr);return r;}
B mul(const B& a,const B& b){B r;arb_mul(r,a,b,pr);return r;}
B divi(const B& a,const B& b){B r;pos(b);arb_div(r,a,b,pr);return r;}
B loga(const B& a){B r;pos(a);arb_log(r,a,pr);return r;}
B lg(const B& a){B r;pos(a);arb_lgamma(r,a,pr);fin(r);return r;}
B low(const B& a){B r;bound(r,a,false,pr);return r;}
B high(const B& a){B r;bound(r,a,true,pr);return r;}
B vmax(const B& a,const B& b){B r;arb_max(r,a,b,pr);return r;}
B vmin(const B& a,const B& b){B r;arb_min(r,a,b,pr);return r;}
B sq(const B& a){return mul(a,a);}
B pi2(){B z;arb_const_pi(z,pr);return mul(real(2),z);}
double down(const B& a){return directed(a,false,pr);}
double up(const B& a){return directed(a,true,pr);}

// A double-precision iteration proposes positive witnesses. Each candidate
// is independently verified against the original observations by Geometry.
void pinned_fast(Geometry& G, Vec& lo, const Timer& timer) {
    int n=G.n,m=G.d+1;
    demand(n<=2048);
    std::vector<double> Z(n*m),D(m*m),v(n),z(m);
    for(int l=0;l<m;++l){
        double s=0;
        for(int i=0;i<n;++i)s=std::max(s,std::abs(Z[i*m+l]=midpoint(G.Z(i,l))));
        demand(s>0);for(int i=0;i<n;++i)Z[i*m+l]/=s;
    }
    const double k=m*.5;
    Vec y(n),q(n);
    for(int j=0;j<n;++j){
        timer.check();
        std::fill(v.begin(),v.end(),1.);
        bool verified=false;
        for(int t=1;t<=3000;++t) {
            v[j]=1.0/m;
            if(t%32==0)timer.check();
            for(int a=0;a<m;++a)for(int b=0;b<=a;++b){
                double u=0;
                for(int i=0;i<n;++i)u+=Z[i*m+a]*v[i]*Z[i*m+b];
                u/=n;
                for(int r=0;r<b;++r)u-=D[a*m+r]*D[b*m+r];
                if(a==b){demand(std::isfinite(u)&&u>0);D[a*m+b]=std::sqrt(u);}
                else D[a*m+b]=u/D[b*m+b];
            }
            double err=0;
            for(int i=0;i<n;++i)if(i!=j){
                double u=0;
                for(int a=0;a<m;++a){
                    double s=Z[i*m+a];
                    for(int r=0;r<a;++r)s-=D[a*m+r]*z[r];
                    z[a]=s/D[a*m+a];u+=z[a]*z[a];
                }
                double next=k/(k+.5*u);
                demand(next>0&&std::isfinite(next));
                err=std::max(err,v[i]/next-1);v[i]=next;
            }
            if(t%16==0 && (err<1e-6||t%256==0)){
                for(int i=0;i<n;++i)y[i]=real(v[i]*.75);
                G.solve(y,q);
                verified=arb_lt(mul(real(m),y[j]),real(1));
                for(int i=0;i<n;++i)if(i!=j)
                    verified=verified && arb_lt(mul(y[i],plus(q[i],real(k))),real(k));
                if(verified)break;
            }
        }
        demand(verified);
        for(int i=0;i<n;++i) if(!j||arb_lt(y[i],lo[i])) lo[i]=y[i];
    }
}
void pinned(Geometry& G, Vec& lo,const Timer& timer){
    try{return pinned_fast(G,lo,timer);}catch(const Refusal&){}
    int n=G.n,m=G.d+1;
    demand(n<=2048);
    const B k=real(m*.5);
    Vec y(n),q(n);
    for(int j=0;j<n;++j){
        Vec v(n,real(1));
        v[j]=real(1./m);
        bool ok=false;
        for(int t=1;t<=512&&!ok;++t){
            if(t%8==0)timer.check();
            G.solve(v,q);
            for(int i=0;i<n;++i)if(i!=j)v[i]=low(divi(mul(k,real(.995)),plus(k,q[i])));
            if(t%16==0){
                for(int i=0;i<n;++i)y[i]=mul(v[i],real(.75));
                G.solve(y,q);
                ok=arb_lt(mul(real(m),y[j]),real(1));
                for(int i=0;i<n;++i)if(i!=j)ok=ok&&arb_lt(mul(y[i],plus(q[i],k)),k);
            }
        }
        demand(ok);
        for(int i=0;i<n;++i)if(!j||arb_lt(y[i],lo[i]))lo[i]=y[i];
    }
}
int seed(Geometry& G,const B& k,Vec& lo,const Timer& timer){
    int n=G.n;
    B b=real((G.d+1)*.5);
    if(arb_gt(k,plus(b,real(.05))) || (G.n>2048 && arb_gt(k,b))){
        Vec v(n,real(1)),q(n);
        for(int j=0;j<256;++j) {
            timer.check();G.solve(v,q);
            B e=real(1);
            for(int i=0;i<n;++i)
                e=low(vmin(e,divi(sub(k,mul(v[i],q[i])),mul(k,v[i]))));
            if(arb_is_positive(e)){
                for(int i=0;i<n;++i)lo[i]=low(mul(v[i],mul(e,real(.75))));
                return 1;
            }
            for(int i=0;i<n;++i)v[i]=high(divi(b,q[i]));
        }
    }
    pinned(G,lo,timer);return n;
}

struct Weights {
    int family;
    std::unique_ptr<Kernel> mn,mx;
    std::unique_ptr<BoxOrdinary> ord;
    B ratio,k;
    Weights(int f,const double* l,const double* h,int d):family(f) {
        k=plus(real(l[0]),real(d*.5));
        if(f==3){ord.reset(new BoxOrdinary(l,h,d,pr));return;}
        double r[3]={l[0],f==1?h[1]:l[1],1},s[3]={h[0],f==1?l[1]:h[1],1};
        mn.reset(new Kernel(f,r,d,pr)); mx.reset(new Kernel(f,s,d,pr));
        ratio=divi(mn->m,mx->m);
    }
    B operator()(const B& u,bool upper) {
        B z;
        if(ord)ord->eval(z,u,true);
        else{
            (upper?mx:mn)->eval(z,u,true);
            if(family==2){
                B small=plus(mn->m,u),big=plus(mx->m,u);
                z=mul(z,upper?divi(big,small):divi(small,big));
            }else z=upper?divi(z,ratio):mul(z,ratio);
        }
        return upper?high(z):low(vmax(z,divi(k,plus(k,u))));
    }
};
// D(a,delta,alpha): part subtracted from gamma(a) dispersion.
// D(Gamma(αa+δ)^α) = p logΓ(b+α(p+1))−(p+1)logΓ(b+αp)+logΓ(b).
B disp(B a,B delta,B alpha,B p) {
    B b=plus(mul(a,alpha),delta),t=plus(b,mul(alpha,p));
    return plus(lg(b),sub(mul(p,lg(plus(t,alpha))),mul(plus(p,real(1)),lg(t))));
}
B trigcap(const B& a){return plus(divi(real(1),sq(a)),divi(real(1),a));}
B interp(int f,const double* l,const double* h,B p,int n,B& transfer) {
    B a=real(l[0]),A=real(h[0]),d=real(l[1]),D=real(h[1]),one=real(1);
    B ca=trigcap(a),cd;
    transfer=real(0);
    if(f==2){
        B inv=divi(one,sub(one,mul(A,D)));
        ca=plus(ca,sq(mul(D,inv)));
        cd=sq(vmax(p,mul(A,inv)));
    } else {
        cd=trigcap(d);
        if(f==3) {
            // Transfer all (delta,alpha) to (delta_max,alpha_min), at fixed a.
            cd=real(0);
            transfer=mul(real(n),vmax(real(0),sub(disp(a,d,real(h[2]),p),
                                                 disp(a,D,real(l[2]),p))));
        }
    }
    return mul(real(n*.125),plus(mul(ca,sq(sub(A,a))),mul(cd,sq(sub(D,d)))));
}
B regret(B rho,int n,int d) {
    B t=real(1);pos(sub(t,rho));
    return mul(real(n*(d+1)*.5),sub(sub(real(0),rho),loga(sub(t,rho))));
}
// If -E <= D <= E in Loewner order then tr(D^2) <= tr(E^2).
// Whiten the half-width of the moment matrix by the midpoint factor.
B quadratic(Geometry& G,const Vec& lo,const Vec& hi,const B& rho) {
    int m=G.d+1;
    Matrix E(m,m);
    B tr=real(0);
    for(int i=0;i<G.n;++i){
        B w=divi(sub(hi[i],lo[i]),real(2.*G.n));
        for(int j=0;j<m;++j)for(int k=0;k<=j;++k){
            B r;arb_mul(r,G.R(j,i),G.R(k,i),pr);
            arb_addmul(E(j,k),r,w,pr);
        }
    }
    for(int j=0;j<m;++j)for(int k=0;k<=j;++k){
        B r;arb_mul(r,E(j,k),E(j,k),pr);
        tr=plus(tr,mul(real(j==k?1:2),r));
    }
    return mul(real(.25*G.n),divi(tr,sub(real(1),rho)));
}
int run(double* X,int n,int d,int f,const double* l,const double* h,int bits,
    int steps,const Timer& timer,double* out,double* mu,double* omega,double* wl,
    double* wh,double* shape){
    pr=f==3?std::max(384,bits):bits;
    int axes=f==3?3:2;
    for(int i=0;i<axes;++i){
        demand(std::isfinite(l[i])&&std::isfinite(h[i])&&l[i]>0&&h[i]>=l[i]);
        shape[i]=l[i]+.5*(h[i]-l[i]);
        demand(shape[i]>=l[i]&&shape[i]<=h[i]);
    }
    demand(l[0]>=.5&&h[0]<=32);
    if(f==1||f==3)demand(l[1]>=1./32&&h[1]<=32);
    if(f==2)demand(arb_ge(mul(real(l[0]),real(l[1])),real(1./128))&&
                   arb_le(mul(real(h[0]),real(h[1])),real(127./128)));
    if(f==3)demand(l[2]>=.125&&h[2]<=31./32);
    Weights W(f,l,h,d);
    Geometry G(X,n,d,pr);
    Vec lo(n),hi(n),v(n),ql(n),qh(n);
    out[5]=pr;out[6]=seed(G,W.k,lo,timer);
    B p=real(.5*d),one=real(1),zero=real(0),top=high(divi(W.k,real(l[0])));
    B cap=high(divi(W.k,real(l[0]*2)));
    for(int i=0;i<n;++i){hi[i]=top;pos(lo[i]);}
    double last=2;
    for(int j=1;j<=steps;++j){
        timer.check();
        G.solve(lo,ql);B bl=high(vmin(G.b,cap));
        G.solve(hi,qh);B bh=low(G.b);
        B rho=zero;
        for(int i=0;i<n;++i){
            if(i%32==0)timer.check();
            B ux=high(sub(ql[i],bh)),uy=low(vmax(zero,sub(qh[i],bl)));
            if(arb_is_negative(uy))uy=zero;
            demand(arb_ge(ux,uy));
            B x=W(ux,false),y=W(uy,true);
            if(arb_gt(x,lo[i]))lo[i]=x;
            if(arb_lt(y,hi[i]))hi[i]=y;
            demand(arb_le(lo[i],hi[i]));
            rho=vmax(rho,divi(sub(hi[i],lo[i]),plus(hi[i],lo[i])));
        }
        out[3]=j;
        double now=up(rho);
        if(now<1.e-8||(j>=12 && now>=last*(1-1.e-9)))break;
        last=now;
    }
    B rho=zero;
    for(int i=0;i<n;++i){
        wl[i]=down(lo[i]);wh[i]=up(hi[i]);
        demand(wl[i]>0&&wl[i]<=wh[i]);
        lo[i]=real(wl[i]);hi[i]=real(wh[i]);
        v[i]=mul(real(.5),plus(lo[i],hi[i]));
        rho=vmax(rho,divi(sub(hi[i],lo[i]),plus(hi[i],lo[i])));
    }
    G.solve(v,ql,true);G.model(mu,omega);
    B base=mul(real(n),plus(mul(p,loga(pi2())),mul(real(.5),G.ld)));
    B risk=high(vmin(regret(rho,n,d),quadratic(G,lo,hi,rho))),transfer,curv=interp(f,l,h,p,n,transfer),best;
    out[7]=up(rho);out[8]=up(risk);out[9]=up(curv);out[10]=up(transfer);
    for(int j=0;j<(f==3?2:4);++j){
        timer.check();
        double s[3]={j%2?h[0]:l[0],(j>1||f==3)?h[1]:l[1],l[2]};
        Kernel K(f,s,d,pr);B total=base;
        for(int i=0;i<n;++i) {
            B r=low(sub(ql[i],G.b)),val;
            if(arb_is_negative(r))r=zero;
            K.eval(val,r,false);total=plus(total,val);
        }
        B floor=low(sub(total,risk));
        out[11+j]=down(floor);
        if(!j||arb_lt(floor,best))best=floor;
    }
    // Reprice actual binary64 geometry. Do not substitute a price of M(v).
    G.solve(lo,ql,true);
    double point[7]={};
    Kernel C(f,shape,d,pr);
    price(X,mu,omega,n,d,pr,C,hi,G.ld,point,timer);
    out[0]=down(sub(sub(best,curv),transfer));out[1]=point[1];
    demand(out[0]<=out[1]);
    out[2]=up(sub(real(out[1]),real(out[0])));
    return arb_le(mul(real(100),real(out[2])),one)?0:1;
}
}
}
extern "C" void pn_moving_box(double* X,int n,int d,int family,double* shape,int bits,
   int limit,double time,double* out,double* mu,double* omega,double* wl,double* wh,
   double* fit,int* status) noexcept {
    pnfix::Timer t(time);
    try {
        pnfix::demand(n>d&&d>=1&&d<=64&&n<=100000&&n*(d+1)<=200000&&
                     family>=1&&family<=3&&limit>=1&&limit<=100000&&bits>=100&&
                     bits<=1024&&std::isfinite(time)&&time>0);
        for(int i=0;i<n*d;++i)pnfix::demand(std::isfinite(X[i]));
        *status=pnfix::cell::run(X,n,d,family,shape,shape+3,bits,limit,t,
                                  out,mu,omega,wl,wh,fit);
        t.check();
    }catch(const pnfix::Timeout&){*status=2;}
     catch(const pnfix::Refusal&){*status=4;}
     catch(const std::range_error&){*status=4;}
     catch(const std::bad_alloc&){*status=6;}
     catch(...){*status=5;}
}
// Universal frame certificate, including a = 1/2.
extern "C" void pn_universal_weights(double* X,int n,int d,int bits,double seconds,
                         double* wl,double* wh,int* status) noexcept {
    using namespace pnfix;
    Timer t(seconds);*status=5;
    try {
        t.check();cell::pr=bits;
        Geometry G(X,n,d,bits);Vec L(n),q(n);
        cell::pinned(G,L,t);
        for(int i=0;i<n;++i){
            wl[i]=cell::down(L[i]);wh[i]=d+1;demand(wl[i]>0);
        }
        t.check();*status=0;
    } catch(const Timeout&){*status=2;}
      catch(const Refusal&){*status=4;}
      catch(...){*status=5;}
}
