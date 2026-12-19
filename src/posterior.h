// Conditional precision moments. All observation and domain arithmetic
// uses exact rationals. Only the final requested quantity is exported.
namespace prabhakar { namespace { namespace posterior {
using moments::Law;
using moments::Output;
using moments::required;
using Rcpp::Named;
using Kernel=rad_density::Panel;
using Time=Clock::time_point;

// log Gamma(y) - log Gamma(x), for positive rational x,y. The short
// shift bound in rad_density is valid only on [0,32].
void difference(A& out,const Q& x,const Q& y,int p) {
    Q s;
    fmpq_sub(s,y,x);
    if(fmpq_is_zero(s)) { arb_zero(out); return; }
    if(fmpq_cmp_si(s,-32)>=0 && fmpq_cmp_si(s,32)<=0) {
        if(fmpq_sgn(s)>0) rad_density::log_shift(out,x,s,p);
        else {
            fmpq_neg(s,s);
            rad_density::log_shift(out,y,s,p); arb_neg(out,out);
        }
    } else {
        A t;
        moments::lg(t,x,p); moments::lg(out,y,p); arb_sub(out,out,t,p);
    }
}

struct Tilt {
    const Law& law;
    const Q& s;
    Q g,gs,b,bs,mean,lower,upper,upper_s;
    bool finite=true, identity=false, small_integer=false;
    slong k=0;
    Tilt(const Law& m,const Q& power):law(m),s(power) {
        identity=m.gauss || fmpq_is_zero(s);
        if(identity) return;
        fmpq_add(g,m.a,m.h); fmpq_add(gs,g,s);
        finite=fmpq_sgn(gs)>0;
        if(!finite) return;
        small_integer=fmpz_is_one(fmpq_denref(&s.value)) &&
                      fmpq_cmp_si(s,-32)>=0 && fmpq_cmp_si(s,32)<=0;
        if(small_integer) k=fmpz_get_si(fmpq_numref(&s.value));
        moments::rational_mean(mean,m); // a for the ordinary law
        if(m.linked) {
            fmpq_mul(lower,m.a,m.c); fmpq_neg(lower,lower); fmpq_add_ui(lower,lower,1);
            Q cm;
            fmpq_mul(cm,m.c,mean);
            fmpq_mul(upper,cm,g); fmpq_mul(upper_s,cm,gs);
        }
        if(m.ordinary || m.beta) {
            fmpq_mul(b,m.alpha,m.h); fmpq_add(b,b,m.b);
            fmpq_mul(bs,m.alpha,s); fmpq_add(bs,bs,b);
        }
    }
    // Conditional gamma rates in T units. Multiplication by the rate
    // keeps both mixture terms positive even when ac is almost one.
    void rate_and_mix(Q& rate,Q& mix,const Q& u) const {
        fmpq_add(rate,mean,u);
        if(!law.linked) fmpq_one(mix);
        else {
            Q den;
            fmpq_mul(den,lower,rate);
            fmpq_add(mix,den,upper_s); fmpq_add(den,den,upper);
            fmpq_div(mix,mix,den);
        }
        if(law.raw) fmpq_div(rate,rate,mean);
    }
    bool rational(Q& value,const Q& u) const {
        if(!small_integer || law.ordinary) return false;
        Q r,t;
        if(law.beta) {
            if(!fmpq_is_zero(u)) return false;
            moments::rising(t,b,k);
            if(!law.raw) { fmpq_pow_si(r,mean,k); fmpq_mul(t,t,r); }
            moments::rising(value,g,k); fmpq_div(value,value,t);
        } else {
            rate_and_mix(r,t,u);
            fmpq_pow_si(r,r,k);
            moments::rising(value,g,k);
            fmpq_mul(value,value,t); fmpq_div(value,value,r);
        }
        return true;
    }
};

// For a beta tilt with shape A>0, gap D>0 and B=A+D, Kummer's
// transformation gives M(A,B,-x)=exp(-x) M(D,B,x). The exponential
// is common to both tilts. For t_n=(D)_n x^n/((B)_n n!) and n>=k,
//   t_{n+1}/t_n <= x max(1,(D+k)/(k+1))/(B+k) = r_k.
// The bound decreases with k. If r_k<1, the entire omitted sum
// starting at t_k is at most t_k/(1-r_k).
bool beta_sum(A& sum,const A& D,const Q& shape,const A& x,int p,Time stop) {
    constexpr int limit=131072;
    A B,term,one,top,bottom,r,tail,goal;
    arb_set_fmpq(B,shape,p);
    arb_one(one); arb_one(term); arb_zero(sum);
    auto bounded=[&](int k) {
        arb_add_ui(top,D,k,p); arb_add_ui(bottom,B,k,p);
        arb_div_ui(r,top,k+1,p); arb_max(r,one,r,p);
        arb_mul(r,r,x,p); arb_div(r,r,bottom,p);
        return arb_lt(r,one);
    };
    if(!arb_is_positive(B) || !arb_is_positive(D) || !arb_is_positive(x)
       || !bounded(limit)) return false;
    for(int k=0;k<=limit;++k) {
        if(!(k%64)) {
            Rcpp::checkUserInterrupt();
            if(Clock::now()>=stop || !arb_is_positive(term)) return false;
            if(k && bounded(k)) {
                arb_sub(r,one,r,p); arb_div(tail,term,r,p);
                arb_mul_2exp_si(goal,sum,8-p);
                if(arb_lt(tail,goal) || k==limit) {
                    arb_add_error(sum,tail);
                    return arb_is_finite(sum) && arb_is_positive(sum) &&
                           arb_rel_accuracy_bits(sum)>=p/2;
                }
            }
        }
        arb_add(sum,sum,term,p);
        arb_add_ui(top,D,k,p); arb_add_ui(bottom,B,k,p);
        arb_mul(term,term,top,p); arb_mul(term,term,x,p);
        arb_div(term,term,bottom,p); arb_div_ui(term,term,k+1,p);
    }
    return false;
}

// J(A)=E[(1-Y/x)_+^(D-1)], Y~Gamma(A,1). For even k<=D-1,
// f(t)=(1-t)_+^(D-1) has an absolutely continuous (k-1)st
// derivative on every compact positive interval. Almost everywhere
// 0<=f^(k)(t)<=f^(k)(0), including beyond t=1 and when D=k+1.
// Thus the integral Taylor remainder brackets f between P_{k-1}
// and P_k for ALL t>=0. Average these polynomials at t=Y/x.
bool beta_tail(A& out,const Q& shape,const Q& gap,const A& x,int p,Time stop) {
    constexpr int limit=4096;
    A a,d,term,sum,prev,t,g,goal;
    arb_set_fmpq(a,shape,p); arb_set_fmpq(d,gap,p);
    arb_one(term); arb_one(sum);
    const bool integer=fmpz_is_one(fmpq_denref(&gap.value));
    if(!arb_is_positive(x) || (!integer && fmpq_cmp_ui(gap,3)<0)) return false;
    for(int k=0;k<=limit;++k) {
        if(!(k%32)) {
            Rcpp::checkUserInterrupt();
            if(Clock::now()>=stop) return false;
        }
        if(k) {
            arb_add_ui(t,a,k-1,p); arb_sub_ui(g,d,k,p);
            arb_mul(term,term,t,p); arb_mul(term,term,g,p);
            arb_div(term,term,x,p); arb_div_ui(term,term,k,p);
            if(k%2) arb_sub(sum,sum,term,p);
            else { arb_set(prev,sum); arb_add(sum,sum,term,p); }
        }
        arb_mul_2exp_si(goal,sum,8-p);
        if(integer && fmpq_cmp_ui(gap,k+1)==0) {
            // D=k+1: the full polynomial differs from the truncated
            // factor only for Y/x>=1. There |1-Y/x|^k <= (Y/x)^(k+j)
            // for every integer j>=0. At j=0 its expected majorant
            // is exactly the last unsigned term, including k=0.
            for(int j=0;j<limit && !arb_lt(term,goal);++j) {
                if(!(j%32)) {
                    Rcpp::checkUserInterrupt();
                    if(Clock::now()>=stop) return false;
                }
                arb_add_ui(t,a,k+j,p);
                if(!arb_lt(t,x)) break;
                arb_mul(term,term,t,p); arb_div(term,term,x,p);
            }
            arb_set(out,sum); arb_add_error(out,term);
            return arb_is_finite(out) && arb_is_positive(out);
        }
        if(!k || k%2) continue;
        if(arb_lt(term,goal) || k==limit || (!integer && fmpq_cmp_ui(gap,k+3)<0)) {
            arb_union(out,prev,sum,p);
            return arb_is_finite(out) && arb_is_positive(out);
        }
    }
    return false;
}

struct Pair {
    const Tilt& z;
    int bits;
    A base,power;
    std::unique_ptr<Kernel> den,num;
    Pair(const Tilt& tilt,int p,Time stop):z(tilt),bits(p) {
        const Law& m=z.law;
        arb_set_fmpq(power,z.s,p);
        difference(base,z.g,z.gs,p);
        if(!m.ordinary && !m.beta) return;
        A lm,mean,t;
        arb_set_fmpq(mean,z.mean,p); arb_log(lm,mean,p);
        if(m.ordinary) {
            rad_density::log_shift(t,m.b,m.alpha,p);
            arb_sub(lm,lm,t,p);
            if(arb_is_finite(lm) && arf_cmpabs_2exp_si(arb_midref(&lm.value),19)<0)
                arb_exp(mean,lm,p);
            else arb_indeterminate(mean);
        }
        difference(t,z.b,z.bs,p); arb_sub(base,base,t,p);
        if(!m.raw) arb_submul(base,power,lm,p);
        den=std::make_unique<Kernel>(m,z.g,z.b,mean,p,stop);
        num=std::make_unique<Kernel>(m,z.gs,z.bs,mean,p,stop);
    }
    bool log_moment(A& out,const Q& u) {
        const int p=bits;
        A t,v,arg;
        arb_set(out,base);
        if(den) {
            if(fmpq_is_zero(u)) return arb_is_finite(out);
            arb_set_fmpq(arg,u,p);
            if(den->kernel(t,arg) && num->kernel(v,arg)) {
                arb_sub(v,v,t,p);
            } else {
                if(!z.law.beta) return false;
                Q gap,scaled;
                fmpq_sub(gap,z.law.b,z.law.a);
                fmpq_div(scaled,u,z.mean);
                A delta;
                arb_set_fmpq(delta,gap,p); arb_set_fmpq(arg,scaled,p);
                if(!beta_sum(t,delta,z.b,arg,p,den->deadline) ||
                   !beta_sum(v,delta,z.bs,arg,p,num->deadline)) {
                    // The gamma substitution leaves just Gamma(A+s) /
                    // Gamma(A), the rate to power -s and J(A+s)/J(A).
                    if((fmpq_cmp_ui(z.b,4096)<=0 && fmpq_cmp_ui(z.bs,4096)<=0) ||
                       !beta_tail(t,z.g,gap,arg,p,den->deadline) ||
                       !beta_tail(v,z.gs,gap,arg,p,num->deadline)) return false;
                    difference(out,z.g,z.gs,p);
                    if(!z.law.raw) arb_set_fmpq(arg,u,p);
                    arb_log(arg,arg,p); arb_submul(out,power,arg,p);
                }
                arb_div(v,v,t,p); arb_log(v,v,p);
            }
            arb_add(out,out,v,p);
        } else {
            Q rate,mix;
            z.rate_and_mix(rate,mix,u);
            arb_set_fmpq(t,rate,p); arb_log(t,t,p);
            arb_submul(out,power,t,p);
            if(z.law.linked) {
                arb_set_fmpq(v,mix,p); arb_log(v,v,p); arb_add(out,out,v,p);
            }
        }
        return arb_is_finite(out);
    }
};

Rcpp::List evaluate(const Rcpp::List& spec) {
    SEXP mu=spec["mu"],omega=spec["Omega"],x=spec["x"],tol=spec["tol"],order=spec["order"];
    const int d=model_dimension(mu,omega,0);
    required(d>=1 && mu!=R_NilValue && omega!=R_NilValue,"Missing geometry");
    const Geometry geom(d,mu,omega,true);
    const Rcpp::List law=spec["law"];
    const std::string target=Rcpp::as<std::string>(spec["target"]);
    required(target=="T" || target=="S","Bad precision target");
    const Law m(law,Rcpp::as<std::string>(law["family"]),target,d);
    const int first=Rcpp::as<int>(spec["start"]),step=Rcpp::as<int>(spec["step"]),
              cap=Rcpp::as<int>(spec["cap"]),mode=Rcpp::as<int>(spec["mode"]);
    const double seconds=Rcpp::as<double>(spec["seconds"]);
    const bool logarithm=Rcpp::as<bool>(spec["log"]);
    check_batch_limits(first,step,cap,mode,seconds);
    Q s,eps;
    required(XLENGTH(order)==1 && read_batch_q(order,0,s),"Expected one real moment order");
    required(XLENGTH(tol)==1 && read_batch_q(tol,0,eps) && fmpq_sgn(eps)>0,"Expected a positive tolerance");
    required((XLENGTH(x)==0 || plain_vector(x)) && XLENGTH(x)<=4000000 &&
             XLENGTH(x)%d==0 && XLENGTH(x)/d<=1000000,"Invalid observations");
    const int n=static_cast<int>(XLENGTH(x)/d);
    Rcpp::NumericVector val(n),bound(n);
    Rcpp::IntegerVector state(n),bits(n),why(n);
    Rcpp::CharacterVector vm(n,NA_STRING),em(n,NA_STRING);
    const Tilt tilt(m,s);
    auto residual=std::make_unique<Q[]>(d);
    std::map<int,std::unique_ptr<Pair>> panels;
    std::size_t total=0;
    Q u,ratio;
    const auto deadline=Clock::now()+std::chrono::duration_cast<Clock::duration>(
                         std::chrono::duration<double>(seconds));
    for(int i=0;i<n;++i) {
        if(!(i%64)) Rcpp::checkUserInterrupt();
        // Validate even divergent, trivial and expired rows.
        for(int j=0;j<d;++j) {
            if(!read_batch_q(x,i+j*n,residual[j]))
                Rcpp::stop("INVALID_INPUT: invalid observation at row %d, column %d",i+1,j+1);
            fmpq_sub(residual[j],residual[j],geom.location[j]);
        }
        Output v;
        if(!tilt.finite) { v.state=1; v.reason=2; v.y=R_PosInf; }
        else if(tilt.identity) {v.state=v.reason=0; v.y=logarithm?0:1; v.e=0;}
        else if(Clock::now()>=deadline) v.reason=3;
        else {
            geom.half_radius(u,residual.get());
            if(fmpq_sgn(u)<0) Rcpp::stop("INTERNAL_ERROR: negative quadratic form");
            // At h=1 and u=0 the size-biased inverse moment of T
            // is exactly E[1]/E[T]. Never subtract two log-gammas
            // to rediscover the mean-one normalization.
            const bool normalized=d==2 && !m.raw && fmpq_is_zero(u) &&
                                  fmpq_cmp_si(s,-1)==0;
            if(normalized) fmpq_one(ratio);
            const bool exact=normalized || tilt.rational(ratio,u);
            for(int p=first;;p=std::min(p+step,cap)) {
                if(Clock::now()>=deadline) {v.reason=3;break;}
                v.bits=p;
                A y;
                bool valid=true;
                if(exact) {
                    moments::ratio_ball(y,ratio,p,logarithm);
                } else {
                    if(!panels.count(p) && panels.size()>=4) panels.clear();
                    auto& pair=panels[p];
                    if(!pair) pair=std::make_unique<Pair>(tilt,p,deadline);
                    valid=pair->log_moment(y,u);
                    if(valid && !logarithm) {
                        valid=arf_cmpabs_2exp_si(arb_midref(&y.value),19)<0;
                        if(valid) arb_exp(y,y,p);
                    }
                }
                if(valid && logarithm) valid=moments::refine_log(y,p,cap);
                if(valid) {
                    if(mode!=1 && moments::enclose(v,y,eps,p,false,logarithm)) break;
                    if(mode!=0 && moments::enclose(v,y,eps,p,true,logarithm)) break;
                    v.ym.clear(); v.em.clear();
                }
                if(p>=cap) break;
                if((p-first)/step%4==3) Rcpp::checkUserInterrupt();
            }
        }
        if(!v.ym.empty()) {
            account_batch_text(total,v.ym,v.em);
            vm[i]=v.ym; em[i]=v.em;
        }
        val[i]=v.y; bound[i]=v.e;
        state[i]=v.state; why[i]=v.reason; bits[i]=v.bits;
    }
    return Rcpp::List::create(Named("value")=val,Named("error")=bound,
        Named("mp_value")=vm,Named("mp_error")=em,Named("state")=state,
        Named("why")=why,Named("bits")=bits);
}
}}}
