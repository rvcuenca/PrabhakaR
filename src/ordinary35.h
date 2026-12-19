#ifndef PRABHAKAR_ORDINARY35_H
#define PRABHAKAR_ORDINARY35_H
// Raw ordinary law. Everything is a ball bound, including the quadrature,
// the derivative moments and the auxiliary cached stationary weights.
// Included in namespace pn32 after betabox34.h. See ordinary35.md.
namespace j35 {
struct Ordinary {
    B a,de,al,k,b,base;
    B ga[3],Ha[3][3];
    bool normalized=false;
    static double mid(const B& v){return arf_get_d(arb_midref(v.a),ARF_RND_NEAR);}
    Ordinary(const B& x,const B& y,const B& z,int d):
        a(x),de(y),al(z),k(x+B(.5*d)),b(x*z+y) {
        pos(a);pos(de);pos(al);
        if(!arb_lt(al,B(1))||!arb_lt(k,B(37)))throw Miss();
    }
    void normalizer(){
        if(normalized)return;
        auto dig=[](const B& t){return bb34::dig(t);};
        auto tri=[](const B& t){return bb34::tri(t);};
        base=lgb(a)-lgb(k)-lgb(b)+logb(pib());
        B sb=dig(b),tb=tri(b),v[]={al,B(1),a};
        for(int i=0;i<3;++i){
            ga[i]=-sb*v[i];
            for(int j=0;j<3;++j)Ha[i][j]=-tb*v[i]*v[j];
        }
        ga[0]=ga[0]+dig(a)-dig(k);
        Ha[0][0]=Ha[0][0]+tri(a)-tri(k);
        Ha[0][2]=Ha[2][0]=Ha[0][2]-sb;
        normalized=true;
    }
    double saddle(const B& u) const {
        double t=mid(de),h=mid(k)*mid(al),x=t+h;
        for(int i=0;i<14;++i)x=t+h/(1+mid(u)/std::pow(x,mid(al)));
        return std::sqrt(std::min(81.,std::max(1.,x)));
    }
    // A vertical parabolic contour shifted by c, scaled at its real node.
    // grid() bounds the entire real integral, not just the positive half.
    struct Grid {B h,err;int count;};
    Grid grid(const B& c,bool jet,double goal) const {
        if(!arb_ge(c,B(1))||!arb_le(c,B(9)))throw Miss();
        const B one(1),two(2),half(.5),K=k+B(jet?0:1);
        auto strip=[&](double ratio){
            B t(ratio),r=c*t,rr=r*r,L=logb(t),v=one-two*de;
            B M=max32_radial(rr,v+al*K+B(jet?4:0));
            return rr-c*c+v*L-two*al*K*min33(B(0),L)+
                   half*(M*logb(M/rr)+rr-M);
        };
        B boundary=max32_radial(strip(.5),strip(1.5)),center=strip(1);
        double a0=goal+std::max(0.,mid(boundary));
        double step=3.14*mid(c)/a0;
        double N=std::ceil(std::sqrt(2*(goal+std::max(0.,mid(center))))/step);
        if(!(N>=1&&N<=30000&&step>0))throw Miss();
        B h(step),T=h*B(N),den;
        arb_expm1(den,pib()*c/h,pr);pos(den);
        B err=B(6)*expb(boundary)/den+two*expb(center-half*T*T)/T;
        if(jet)arb_mul_2exp_si(err,err,20);
        pos(err);
        return {h,err,int(N)};
    }
    // L=log(w/c), z=(w/c)^(2 alpha), V=exp(w^2-c^2)*(w/c)^(1-2 delta).
    void node(const B& c,const B& t,Z32& L,Z32& z,Z32& V) const {
        Z32 arg,tmp;
        acb_set_arb_arb(arg.z,B(1),t/c);
        principal32_log(L,arg);
        acb_mul_arb(tmp.z,L.z,B(2)*al,pr);
        acb_exp(z.z,tmp.z,pr);
        acb_set_arb_arb(tmp.z,-t*t,B(2)*c*t);
        acb_addmul_arb(tmp.z,L.z,B(1)-B(2)*de,pr);
        acb_exp(V.z,tmp.z,pr);
        check32_complex(V);check32_complex(z);
    }
    // The contour first and second derivatives are centered at t=0.
    void row(const B& u,B& value,B* grad,B H[][4]){
        normalizer();
        B one(1),two(2),c(saddle(u)),lc=logb(c);
        B C=expb(two*al*lc),Q0=u+C,q=one/Q0,r=C*q,s=u*q;
        pos(Q0);
        B ref[]={-logb(Q0),-two*lc,-two*k*lc*r,-k*q};
        B D[4],F[4][4],I;
        double goal=std::min(2200.,.70*double(pr)+20.);
        auto limit=[&](const B& x){
            double rad=mag_get_d(arb_radref(x.a));
            if(rad>1.e-14)goal=std::min(goal,55.);
        };
        limit(a);limit(al);limit(de);limit(u);
        Grid grid0=grid(c,true,goal);
        Z32 L,z,V,R,A,Y,Z,lw,iw,expK,f,tmp,tmp2,term,G[4],E[4][4];
        for(int m=0;m<=grid0.count;++m){
            node(c,grid0.h*B(m),L,z,V);
            // R=(u+w^(2 alpha))/(u+C). Y=(z-1)/R.
            acb_sub_ui(Y.z,z.z,1,pr);
            acb_mul_arb(R.z,Y.z,r,pr);
            acb_add_ui(R.z,R.z,1,pr);
            principal32_log(A,R);
            acb_mul_arb(tmp.z,A.z,-k,pr);acb_exp(expK.z,tmp.z,pr);
            acb_mul(f.z,V.z,expK.z,pr);check32_complex(f);
            if(m)acb_mul_2exp_si(f.z,f.z,1);
            arb_add(I,I,acb_realref(f.z),pr);
            acb_inv(iw.z,R.z,pr);
            acb_mul(Y.z,Y.z,iw.z,pr);
            acb_mul(Z.z,z.z,iw.z,pr);
            acb_mul_arb(Z.z,Z.z,r,pr);
            acb_mul_arb(iw.z,iw.z,q,pr);
            acb_add_arb(lw.z,L.z,lc,pr);
            acb_mul_2exp_si(lw.z,lw.z,1);
            acb_neg(G[0].z,A.z);
            acb_mul_arb(G[1].z,L.z,B(-2),pr);
            acb_mul(tmp.z,L.z,Z.z,pr);
            acb_addmul_arb(tmp.z,Y.z,lc*r*s,pr);
            acb_mul_arb(G[2].z,tmp.z,-two*k,pr);
            acb_mul_arb(G[3].z,Y.z,k*r*q,pr);
            acb_mul(tmp.z,lw.z,Z.z,pr);
            acb_neg(E[2][0].z,tmp.z);acb_neg(E[3][0].z,iw.z);
            acb_mul(tmp2.z,iw.z,tmp.z,pr);
            acb_mul_arb(E[3][2].z,tmp2.z,k,pr);
            acb_mul(tmp.z,E[3][2].z,lw.z,pr);
            acb_mul_arb(E[2][2].z,tmp.z,-u,pr);
            acb_sqr(tmp.z,iw.z,pr);
            acb_mul_arb(E[3][3].z,tmp.z,k,pr);
            for(int i=0;i<4;++i){
                acb_mul(term.z,f.z,G[i].z,pr);
                arb_add(D[i],D[i],acb_realref(term.z),pr);
                for(int j=0;j<=i;++j){
                    acb_mul(tmp.z,term.z,G[j].z,pr);
                    if(i>=2 && j!=1)acb_addmul(tmp.z,f.z,E[i][j].z,pr);
                    arb_add(F[i][j],F[i][j],acb_realref(tmp.z),pr);
                }
            }
        }
        B err=grid0.err/grid0.h;
        arb_add_error(I,err);pos(I);
        value=base-c*c+(two*de-one)*lc+k*logb(Q0)-logb(I*grid0.h);
        for(int i=0;i<4;++i){
            arb_add_error(D[i],err);
            D[i]=D[i]/I;
            grad[i]=(i<3?ga[i]:B(0))-ref[i]-D[i];fin(grad[i]);
            for(int j=0;j<=i;++j){
                arb_add_error(F[i][j],err);
                H[j][i]=H[i][j]=(i<3?Ha[i][j]:B(0))+D[i]*D[j]-F[i][j]/I;
                fin(H[i][j]);
            }
        }
        fin(value);
    }
    enum { degree=24 };
    struct Poly {
        B coeff[2][degree],err[2],C;
        double c,x,w;
    };
    std::vector<Poly> cache;
    static B mag(const Z32& z){B u;acb_abs(u,z.z,pr);fin(u);return u;}
    // Local interpolation of the two contour sums. The continuous radius
    // enters only through x=u/(u+C). See vertex.md for the Taylor remainder.
    Poly interpolate(double cd,double xd,double wd,const B& C){
        Poly y;
        y.C=C;y.c=cd;y.x=xd;y.w=wd;
        B c(cd),x(xd),w(wd),one(1),two(2);
        Grid g=grid(c,false,42.);
        B S[degree+1],remain[2];
        Z32 L,z,V,Q,D,lQ,tmp,base,cur,first;
        for(int i=0;i<=g.count;++i){
            B t=g.h*B(i);
            node(c,t,L,z,V);
            acb_sub_ui(D.z,z.z,1,pr);
            acb_mul_arb(Q.z,D.z,one-x,pr);
            acb_add_ui(Q.z,Q.z,1,pr);
            principal32_log(lQ,Q);
            acb_mul_arb(tmp.z,lQ.z,-k,pr);
            acb_exp(base.z,tmp.z,pr);
            acb_mul(cur.z,base.z,V.z,pr);
            if(i)acb_mul_2exp_si(cur.z,cur.z,1);
            acb_div(D.z,D.z,Q.z,pr);
            acb_div(first.z,cur.z,Q.z,pr);
            B ratio=w*mag(D),fac;
            arb_pow_ui(fac,ratio,degree,pr);fin(fac);
            for(int j=0;j<2;++j){
                B lambda=ratio*(k+B(degree+j))/B(degree+1);
                B term=(j?mag(first):mag(cur))*fac;
                if(arb_lt(lambda,one))term=term/(one-lambda);
                else{
                    B absQ=mag(Q);
                    B low=max32_radial(c/sqp(c*c+t*t),absQ*(one-ratio));
                    term=term*powb(absQ/low,k+B(degree+j));
                }
                remain[j]=remain[j]+term;
            }
            for(int l=0;l<=degree;++l){
                arb_add(S[l],S[l],acb_realref(cur.z),pr);
                if(l<degree)acb_mul(cur.z,cur.z,D.z,pr);
            }
        }
        for(int j=0;j<2;++j){
            B fac(1);
            for(int l=0;l<degree;++l){
                y.coeff[j][l]=fac*(j?S[l]-(one-x)*S[l+1]:S[l]);
                fac=fac*(k+B(l+j))/B(l+1);
            }
            y.err[j]=fac*remain[j]+g.err/g.h;fin(y.err[j]);
        }
        return y;
    }
    B point_weight(const B& u){
        const double sc=saddle(u);
        double cd=std::floor(sc+.5);
        B C=powb(B(cd*cd),al);
        B x=u/(u+C);
        const double xm=std::max(0.,std::min(1.,mid(x)));
        double w=.125;
        if(mid(k)>8||mid(al)>.65)w=.0625;
        if(xm>.75 && mid(al)>.65)w*=.5;
        Poly* hit=nullptr;
        B dx;
        for(auto& v:cache){
            if(v.c!=cd || std::abs(xm-v.x)>v.w)continue;
            B a0=x-B(v.x);
            if(arb_le(bv34::ab(a0),B(v.w))){
                hit=&v;dx=a0;break;
            }
        }
        if(!hit){
            if(cache.size()>=256)throw Miss();
            for(int trial=0;trial<7;++trial){
                // Center an interval entirely within [0,1].
                double xc=std::max(w,std::min(1.-w,xm));
                dx=x-B(xc);
                // If outward rounding crosses a segment endpoint, use a
                // bound for the actual x only, clamped to [0,1].
                if(!arb_le(bv34::ab(dx),B(w))){
                    B left=B(xc)-B(w),right=B(xc)+B(w);
                    if((xc>w&&!arb_ge(x,left))||(xc<1.-w&&!arb_le(x,right)))throw Miss();
                }
                Poly v=interpolate(cd,xc,w,C);
                if(arb_lt(v.err[0],v.coeff[0][0]*B(2.e-12)) &&
                   arb_lt(v.err[1],v.coeff[1][0]*B(2.e-12))){
                    cache.push_back(v);hit=&cache.back();break;
                }
                w*=.5;
            }
        }
        if(!hit)throw Miss();
        B y[2];
        for(int j=0;j<2;++j){
            for(int i=degree-1;i>=0;--i)y[j]=y[j]*dx+hit->coeff[j][i];
            arb_add_error(y[j],hit->err[j]);pos(y[j]);
        }
        B value=k*y[1]/((C+u)*y[0]);pos(value);return value;
    }
    B weight(const B& u){
        if(arb_is_negative(u))throw Miss();
        if(arb_is_exact(u))return point_weight(u);
        return hull(point_weight(lower0(u)),point_weight(edge(u,true)));
    }
};
}
#endif
