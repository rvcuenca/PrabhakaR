// Standalone independent evaluation: analytic identities or defining
// alternating series with a proved tail bound. FLINT 3.1+ (Arb).
#include <flint/arb.h>
#include <flint/arb_hypgeom.h>
#include <iostream>
#include <string>

struct Ball {
    arb_t v;
    Ball() { arb_init(v); }
    ~Ball() { arb_clear(v); }
    Ball(const Ball&) = delete;
};
static void endpoint(const arf_t a) {
    fmpz_t m,e; fmpz_init(m); fmpz_init(e);
    arf_get_fmpz_2exp(m,e,a);
    char *ms=fmpz_get_str(nullptr,10,m), *es=fmpz_get_str(nullptr,10,e);
    std::cout << ',' << ms << ',' << es;
    flint_free(ms); flint_free(es); fmpz_clear(m); fmpz_clear(e);
}
static void interval(const arb_t a) {
    arf_t l,u; arf_init(l); arf_init(u);
    arb_get_interval_arf(l,u,a,256);
    endpoint(l); endpoint(u); arf_clear(l); arf_clear(u);
}
static bool evaluate(Ball &out, double alpha,double beta,double gamma,
                     double x, slong p, std::string &method, slong &terms) {
    Ball a,b,g,z,t,y,w,fac,s,q,qbase,lim,tail;
    arb_set_d(a.v,alpha); arb_set_d(b.v,beta); arb_set_d(g.v,gamma);
    arb_set_d(z.v,x); arb_neg(z.v,z.v);
    terms=0;
    if (x==0) {
        method="zero"; arb_hypgeom_rgamma(out.v,b.v,p);
    } else if (alpha==1 && beta==gamma) {
        method="exponential";
        arb_exp(out.v,z.v,p); arb_hypgeom_rgamma(t.v,b.v,p);
        arb_mul(out.v,out.v,t.v,p);
    } else if (alpha==1) {
        method="regularized_1F1"; arb_hypgeom_1f1(out.v,g.v,b.v,z.v,1,p);
    } else if (alpha==0.5 && gamma==1 && (beta==1 || beta==0.5)) {
        method=beta==1?"erfcx":"erfcx_recurrence";
        arb_neg(z.v,z.v); arb_mul(t.v,z.v,z.v,p);
        arb_exp(t.v,t.v,p); arb_hypgeom_erfc(y.v,z.v,p);
        arb_mul(out.v,t.v,y.v,p);
        if (beta==0.5) {
            arb_mul(out.v,out.v,z.v,p);
            arb_const_pi(t.v,p); arb_sqrt(t.v,t.v,p); arb_inv(t.v,t.v,p);
            arb_sub(out.v,t.v,out.v,p);
        }
    } else {
        method="alternating_series";
        // t_k = (gamma)_k x^k / k! / Gamma(alpha*k+beta).
        // Maintain signed numerator separately from the reciprocal gamma.
        // For y>1, log-convexity gives psi(y)>=log(y-1), hence
        // Gamma(y+alpha)/Gamma(y)>=(y-1)^alpha.
        // For k>=K, |t_(k+1)/t_k| <=
        // x * max(1,(gamma+K)/(K+1)) / (alpha*K+beta-1)^alpha.
        // When this is <1, the alternating-series remainder after t_K
        // is <= |t_K|. Enclose it explicitly.
        arb_one(fac.v); arb_zero(s.v);
        arb_set_ui(lim.v,1); arb_mul_2exp_si(lim.v,lim.v,-220);
        for (slong k=0;k<12000;++k) {
            arb_mul_ui(y.v,a.v,k,p); arb_add(y.v,y.v,b.v,p);
            arb_hypgeom_rgamma(t.v,y.v,p); arb_mul(t.v,t.v,fac.v,p);
            arb_add(s.v,s.v,t.v,p);
            arb_abs(tail.v,t.v);
            if (k>1 && arb_lt(tail.v,lim.v)) {
                arb_sub_ui(qbase.v,y.v,1,p);
                if (arb_is_positive(qbase.v)) {
                    arb_pow(qbase.v,qbase.v,a.v,p);
                    if (gamma>1) {
                        arb_add_ui(q.v,g.v,k,p); arb_div_ui(q.v,q.v,k+1,p);
                    } else arb_one(q.v);
                    arb_neg(w.v,z.v); arb_mul(q.v,q.v,w.v,p);
                    if (arb_lt(q.v,qbase.v)) {
                        arb_set(out.v,s.v); arb_add_error(out.v,tail.v);
                        terms=k+1; break;
                    }
                }
            }
            arb_add_ui(w.v,g.v,k,p); arb_mul(fac.v,fac.v,w.v,p);
            arb_mul(fac.v,fac.v,z.v,p); arb_div_ui(fac.v,fac.v,k+1,p);
        }
        if (!terms) return false;
    }
    return arb_is_finite(out.v) && arb_is_positive(out.v) &&
           arb_rel_accuracy_bits(out.v)>=110;
}
int main() {
    std::cout<<"id,reference_method,reference_bits,terms,lo_m,lo_e,hi_m,hi_e,loglo_m,loglo_e,loghi_m,loghi_e\n";
    std::string id;
    double a,b,g,x;
    while(std::cin>>id>>a>>b>>g>>x) {
        Ball f,l; std::string method; slong terms=0,p=0;
        bool ok=false;
        for(slong bits:{256L,1024L,4096L}) {
            if(evaluate(f,a,b,g,x,bits,method,terms)) {p=bits; ok=true;break;}
        }
        if(!ok) {std::cerr<<"Reference not resolved: "<<id<<"\n"; return 2;}
        // For Gamma(1)=Gamma(2)=1, analytic log is exactly -x.
        if (a==1 && b==g && (b==1 || b==2)) {
            arb_set_d(l.v,x); arb_neg(l.v,l.v);
        } else arb_log(l.v,f.v,p);
        if (!arb_is_finite(l.v)) return 3;
        std::cout<<id<<','<<method<<','<<p<<','<<terms;
        interval(f.v); interval(l.v); std::cout<<"\n";
    }
}
