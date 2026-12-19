// Ordinary PN only. All arithmetic in a call is enclosed at the indicated
// precision. The shifted Mellin bound is documented in inst/global-value.md.
#ifndef PN_ORDINARY_9026_H
#define PN_ORDINARY_9026_H
#include <flint/arb.h>
#include <algorithm>
#include <vector>
#include <stdexcept>
class PNOrd {
    struct Real {
        arb_t x;
        Real(){arb_init(x);}
        Real(const Real& y){arb_init(x);arb_set(x,y.x);}
        Real& operator=(const Real& y){arb_set(x,y.x);return *this;}
        ~Real(){arb_clear(x);}
        operator arb_ptr(){return x;}
        operator arb_srcptr() const{return x;}
    };
    static constexpr int terms=36, degree=512;
    slong pr;
    Real a,del,al,p,k,m,b,base[2],bound[2],tau,cut;
    std::vector<Real> taylor[2],coef[2];
    static bool pos(arb_srcptr v){return arb_is_finite(v)&&arb_is_positive(v);}
    void build(int j){
        Real r,h,t,y,fac,w,g;
        arb_add_ui(h,k,j,pr);
        arb_add_ui(t,p,j,pr);
        arb_pow(w,m,t,pr);arb_gamma(g,b,pr); arb_div(g,g,w,pr);
        arb_gamma(w,a,pr);arb_div(base[j],g,w,pr);
        arb_one(fac);
        coef[j].resize(terms);
        taylor[j].resize(degree+1);
        for(int i=0;i<=degree;i++){
            arb_add_ui(r,h,i,pr);
            arb_gamma(g,r,pr);arb_div(g,g,fac,pr);
            arb_mul(t,al,r,pr); arb_add(t,t,del,pr);
            arb_rgamma(w,t,pr);arb_mul(taylor[j][i],w,g,pr);
            if(i<terms){
                arb_mul_ui(t,al,i,pr);arb_sub(t,del,t,pr);
                arb_rgamma(w,t,pr);arb_mul(coef[j][i],w,g,pr);
                if(i&1)arb_neg(coef[j][i],coef[j][i]);
            }
            arb_mul_ui(fac,fac,i+1,pr);
        }
        Real B,pi,lambda,product,v;
        arb_mul(B,al,tau,pr);arb_sub(B,del,B,pr);
        arb_add_ui(y,B,terms,pr);
        if(!pos(y)) throw std::range_error("ordinary contour");
        arb_one(product);
        for(int i=0;i<terms;i++){
            arb_add_ui(r,B,i,pr);arb_abs(r,r);arb_sub_ui(t,tau,i,pr);
            arb_div(r,r,t,pr);arb_max(r,r,al,pr);arb_mul(product,product,r,pr);
        }
        arb_const_pi(pi,pr);
        arb_one(r);arb_sub(r,r,al,pr);arb_mul(lambda,r,pi,pr);
        arb_mul_2exp_si(lambda,lambda,-1);
        arb_div(t,al,y,pr);arb_div(t,t,lambda,pr);arb_add_ui(t,t,1,pr);
        arb_div(t,t,lambda,pr);
        arb_add(r,h,tau,pr);arb_gamma(g,r,pr);arb_gamma(w,y,pr);arb_div(g,g,w,pr);
        arb_set_ui(v,2);arb_div(v,v,pi,pr);arb_sqrt(v,v,pr);
        arb_mul(g,g,v,pr);arb_mul(g,g,product,pr);arb_mul(bound[j],g,t,pr);
        if(!pos(base[j])||!pos(bound[j]))throw std::range_error("ordinary constants");
    }
    bool eval(arb_ptr out,arb_srcptr u,int j){
        if(!arb_is_finite(u)||!arb_is_nonnegative(u))return false;
        Real t,x,h,r,s;
        if(arb_le(u,cut)){
            arb_div(x,u,m,pr);
            int N=64;
            while(N<degree){
                arb_set_ui(t,N);arb_div_ui(t,t,12,pr);
                if(arb_le(x,t))break;
                N*=2;
            }
            do {
                arb_zero(t);
                arb_union(r,t,taylor[j][N],pr);
                for(int i=N-1;i>=0;--i){
                    arb_mul(t,r,x,pr);arb_sub(r,taylor[j][i],t,pr);
                }
                if(arb_rel_accuracy_bits(r)>=64||N==degree)break;
                N*=2;
            }while(true);
        }else{
            if(!pos(u))return false;
            arb_div(x,m,u,pr);
            arb_set(r,coef[j].back());
            for(int i=terms-2;i>=0;--i){
                arb_mul(r,r,x,pr);arb_add(r,r,coef[j][i],pr);
            }
            arb_pow(s,x,tau,pr);arb_mul(s,s,bound[j],pr);arb_add_error(r,s);
            arb_add_ui(h,k,j,pr);arb_pow(t,x,h,pr);arb_mul(r,r,t,pr);
        }
        arb_mul(out,r,base[j],pr);
        return pos(out);
    }
public:
    PNOrd(arb_srcptr aa,arb_srcptr dd,arb_srcptr alpha,arb_srcptr pp,slong bits):
        pr(std::max<slong>(bits,384)){
        arb_set(a,aa);arb_set(del,dd);arb_set(al,alpha);arb_set(p,pp);
        Real t,v;arb_one(t);
        if(!pos(a)||!pos(p)||!pos(del)||!pos(al)||!arb_lt(al,t))throw std::range_error("ordinary domain");
        arb_add(k,a,p,pr);arb_mul(b,al,a,pr);arb_add(b,b,del,pr);
        arb_gamma(t,b,pr);arb_add(v,b,al,pr);arb_gamma(v,v,pr);
        arb_mul(t,a,t,pr);arb_div(m,t,v,pr);
        if(!pos(m))throw std::range_error("ordinary normalization");
        arb_set_ui(tau,2*terms-1);arb_mul_2exp_si(tau,tau,-1);
        arb_set_ui(cut,40);build(0);build(1);
    }
    bool weight(arb_ptr out,arb_srcptr u){
        Real v,w;if(!eval(v,u,0)||!eval(w,u,1))return false;
        arb_div(out,w,v,pr);return pos(out);
    }
    bool h(arb_ptr out,arb_srcptr u){
        Real v;if(!eval(v,u,0))return false;
        arb_log(out,v,pr);arb_neg(out,out);return arb_is_finite(out);
    }
    bool tail(arb_ptr thresh,arb_srcptr target){
        if(!pos(target)||!arb_gt(k,target))return false;
        Real x,d,e,f,y,t,err,T;
        arb_set(T,cut);
        for(int j=0;j<8;j++){
            arb_div(x,m,T,pr);
            arb_mul(d,k,bound[0],pr);arb_add(d,d,bound[1],pr);
            arb_pow(f,x,tau,pr);arb_mul(err,d,f,pr);
            arb_zero(e);
            for(int i=terms-1;i>=0;i--){
                arb_mul(e,e,x,pr);
                arb_mul(t,target,coef[0][i],pr);arb_sub(d,coef[1][i],t,pr);
                if(i)arb_abs(d,d);
                if(i)arb_add(e,e,d,pr);
                else arb_sub(e,d,e,pr);
            }
            arb_sub(y,e,err,pr);
            if(pos(y)){arb_set(thresh,T);return true;}
            arb_mul_2exp_si(T,T,1);
        }
        return false;
    }
};
#endif
