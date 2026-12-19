// Include <flint/acb.h> before namespace pnfix, then include this file after Ball.
// Singleton ordinary law. See mellin-fallback.md for periodization and tails.
#ifndef PN_MELLIN_FALLBACK_H
#define PN_MELLIN_FALLBACK_H
struct MellinFallback {
    struct Z {
        acb_t x;
        Z(){acb_init(x);}
        Z(const Z& o){acb_init(x);acb_set(x,o.x);}
        Z& operator=(const Z& o){acb_set(x,o.x);return *this;}
        ~Z(){acb_clear(x);}
        operator acb_ptr(){return x;}
        operator acb_srcptr()const{return x;}
    };
    slong pr;
    Ball a,de,alpha,p,k,m,b,one,sigma,period,h,eta,tail[2],left[2],right[2];
    std::vector<Z> coefficients;
    int N;
    void moment(arb_ptr y,arb_srcptr r)const{
        Ball t;
        arb_add(t,a,r,pr);pos(t);arb_gamma(y,t,pr);
        arb_gamma(t,a,pr);arb_div(y,y,t,pr);
        arb_gamma(t,b,pr);arb_mul(y,y,t,pr);
        arb_mul(t,r,alpha,pr);arb_add(t,t,b,pr);pos(t);arb_rgamma(t,t,pr);
        arb_mul(y,y,t,pr);arb_pow(t,m,r,pr);arb_div(y,y,t,pr);pos(y);
    }
    MellinFallback(arb_srcptr aa,arb_srcptr dd,arb_srcptr al,arb_srcptr pp,slong bits):
        pr(std::max<slong>(192,bits)) {
        arb_set(a,aa);arb_set(de,dd);arb_set(alpha,al);arb_set(p,pp);arb_one(one);
        pos(a);pos(de);pos(p);pos(alpha);demand(arb_lt(alpha,one));
        demand(arb_is_exact(a)&&arb_is_exact(de)&&arb_is_exact(alpha)&&arb_is_exact(p));
        Ball t,v,z,w,L,ls,pi,q,q1,q2,q3,rr,d,decay;
        arb_add(k,a,p,pr);arb_mul_2exp_si(sigma,k,-1);
        arb_mul_ui(eta,sigma,15,pr);arb_mul_2exp_si(eta,eta,-4);
        arb_mul(b,a,alpha,pr);arb_add(b,b,de,pr);arb_gamma(m,b,pr);
        arb_mul(m,m,a,pr);arb_add(t,b,alpha,pr);arb_gamma(t,t,pr);arb_div(m,m,t,pr);pos(m);
        // Period and truncation merely tune performance. Both error estimates
        // are recomputed using the chosen values in enclosing arithmetic.
        double sig=midpoint(sigma);
        demand(sig>=.25&&sig<=64);
        double per=12.+54./sig;
        arb_set_d(period,per);arb_const_pi(pi,pr);arb_mul_2exp_si(t,pi,1);
        arb_div(h,t,period,pr);
        N=1+static_cast<int>((60.+4.*sig)*per/6.28);
        demand(N>0&&N<=4096);
        arb_sub(q,p,sigma,pr);moment(q1,q);
        arb_sub(q2,q,eta,pr);moment(q3,q2);
        arb_mul(v,eta,period,pr);arb_expm1(d,v,pr);pos(d);
        arb_neg(t,h);arb_expm1(decay,t,pr);arb_neg(decay,decay);pos(decay);
        arb_mul_ui(t,h,N+1,pr);arb_neg(t,t);arb_exp(t,t,pr);
        arb_mul_2exp_si(t,t,1);arb_div(t,t,period,pr);arb_div(t,t,decay,pr);
        for(int j=0;j<2;++j) {
            arb_add_ui(ls,sigma,j,pr);
            arb_add_ui(rr,p,j,pr);moment(left[j],rr);
            arb_mul(v,ls,period,pr);arb_expm1(v,v,pr);pos(v);arb_div(left[j],left[j],v,pr);
            arb_add(v,ls,eta,pr);arb_const_e(z,pr);arb_div(z,v,z,pr);
            arb_pow(z,z,v,pr);arb_mul(z,z,q3,pr);arb_div(right[j],z,d,pr);
            arb_set_ui(v,2);arb_pow(v,v,ls,pr);arb_gamma(w,ls,pr);
            arb_mul(w,w,v,pr);arb_mul(w,w,q1,pr);arb_mul(tail[j],w,t,pr);
            pos(tail[j]);pos(left[j]);pos(right[j]);
        }
        // c_j = Gamma(sigma+ijh) F(p-sigma-ijh)/period.
        arb_gamma(L,b,pr);arb_gamma(t,a,pr);arb_div(L,L,t,pr);arb_div(L,L,period,pr);
        arb_log(t,m,pr);arb_neg(t,t);
        coefficients.resize(N+1);
        for(int i=0;i<=N;++i) {
            Z s,f,c,g;
            arb_mul_ui(v,h,i,pr);acb_set_arb_arb(s,sigma,v);
            acb_neg(f,s);acb_add_arb(f,f,p,pr);
            acb_mul_arb(c,f,t,pr);acb_exp(c,c,pr);acb_mul_arb(c,c,L,pr);
            acb_add_arb(g,f,a,pr);acb_gamma(g,g,pr);acb_mul(c,c,g,pr);
            acb_mul_arb(g,f,alpha,pr);acb_add_arb(g,g,b,pr);acb_rgamma(g,g,pr);
            acb_mul(c,c,g,pr);acb_gamma(g,s,pr);acb_mul(c,c,g,pr);
            if(i)acb_mul_2exp_si(c,c,1);
            demand(acb_is_finite(c));
            coefficients[i]=c;
        }
    }
    bool eval(arb_ptr y,arb_srcptr u,bool wh) const {
        if(!arb_is_positive(u)||!arb_is_exact(u)||!arb_is_finite(u))return false;
        Ball theta,l,phase,cs,sn,r,t,v,w,g[2];
        arb_log(l,u,pr);arb_mul(theta,l,h,pr);arb_neg(theta,theta);
        arb_sin_cos(sn,cs,theta,pr);
        Z step,rot,z;
        acb_set_arb_arb(step,cs,sn);
        for(int i=0;i<=N;++i) {
            if(i%32==0){
                Ball st,ct;
                arb_mul_ui(phase,theta,i,pr);arb_sin_cos(st,ct,phase,pr);
                acb_set_arb_arb(rot,ct,st);
            }else acb_mul(rot,rot,step,pr);
            acb_mul(z,rot,coefficients[i],pr);
            arb_add(g[0],g[0],acb_realref(z.x),pr);
            if(wh){
                arb_mul_ui(t,acb_imagref(z.x),i,pr);arb_add(r,r,t,pr);
            }
        }
        if(wh) {
            arb_mul(g[1],g[0],sigma,pr);arb_submul(g[1],h,r,pr);
        }
        arb_pow(t,u,eta,pr);
        for(int j=0;j<=(wh?1:0);++j) {
            arb_add_ui(v,sigma,j,pr);arb_pow(v,u,v,pr);
            arb_mul(v,v,left[j],pr);arb_div(w,right[j],t,pr);arb_add(v,v,w,pr);
            arb_add_error(g[j],v);arb_add_error(g[j],tail[j]);
            if(!arb_is_finite(g[j])||!arb_is_positive(g[j]))return false;
        }
        if(wh) {arb_mul(t,u,g[0],pr);arb_div(y,g[1],t,pr);return arb_is_finite(y)&&arb_is_positive(y);}
        arb_log(t,g[0],pr);arb_mul(y,l,sigma,pr);arb_sub(y,y,t,pr);
        return arb_is_finite(y);
    }
};
#endif
