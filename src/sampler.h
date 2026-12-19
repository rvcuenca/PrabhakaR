// Native Prabhakar-normal sampling, using the shared exact shape and geometry.
// Based on the PrabhakarCM random generator by Rey R. Cuenca.
constexpr slong max_draw_bits=4096;

void pnd_interrupt(void*) { R_CheckUserInterrupt(); }

struct DrawBudget {
    const Clock::time_point deadline=Clock::now()+std::chrono::seconds(60);
    std::uint64_t chunks=0;

    void check() {
        if(Clock::now()>=deadline) throw UnresolvedPN("simulation elapsed budget exhausted");
    }

    ulong bits() {
        if((chunks++ & 4095)==0) {
            check();
            if(!R_ToplevelExec(pnd_interrupt,nullptr)) throw UnresolvedPN("simulation interrupted");
        }
        return static_cast<ulong>(R_unif_index(16777216.0));
    }
};

struct RngScope {
    RngScope() { GetRNGstate(); }
    ~RngScope() { PutRNGstate(); }
    RngScope(const RngScope&)=delete;
    RngScope& operator=(const RngScope&)=delete;
};

// Refine one ideal uniform by appending base-2^24 digits. R supplies a finite
// pseudorandom stream. The exact-law argument uses ideal independent digits.
struct UniformDraw {
    Z numerator;
    slong bits=0;

    void reset() { fmpz_zero(numerator); bits=0; }

    void enclosure(A& out, slong p, DrawBudget& budget) {
#if FLINT_BITS == 64
        // The first 96-bit pass consumes five base-2^24 digits. Pack the
        // same 120 bits in order, without intermediate multiprecision shifts.
        if (bits==0 && p==96) {
            const std::uint64_t a=budget.bits();
            const std::uint64_t b=budget.bits();
            const std::uint64_t c=budget.bits();
            const std::uint64_t d=budget.bits();
            const std::uint64_t e=budget.bits();
            if ((a|b|c|d|e)<16777216) {
                fmpz_set_uiui(numerator, (a<<32) | (b<<8) | (c>>16),
                             (c<<48) | (d<<24) | e);
            } else {
                // A nonstandard generator may supply an out-of-range digit.
                for (ulong digit : {a,b,c,d,e}) {
                    fmpz_mul_2exp(numerator,numerator,24);
                    fmpz_add_ui(numerator,numerator,digit);
                }
            }
            bits=120;
        }
#endif
        while(bits<p+16) {
            fmpz_mul_2exp(numerator,numerator,24);
            fmpz_add_ui(numerator,numerator,budget.bits());
            bits+=24;
        }
        Z exponent, upper;
        fmpz_set_si(exponent,-bits);
        fmpz_add_ui(upper,numerator,1);
        D lo,hi;
        arf_set_fmpz_2exp(lo,numerator,exponent);
        arf_set_fmpz_2exp(hi,upper,exponent);
        arb_set_interval_arf(out,lo,hi,p);
    }

    void log(A& out, slong p, DrawBudget& budget) {
        enclosure(out,p,budget);
        arb_log(out,out,p);
    }
};

struct NormalDraw {
    UniformDraw u,v;
    void reset() { u.reset(); v.reset(); }

    // The sine and cosine coordinates of one Box--Muller pair are independent.
    // A higher precision repeats the map on the same underlying uniform digits.
    void enclosure(A& first, slong p, DrawBudget& budget, A* second=nullptr) {
        A radius, angle;
        u.log(radius,p,budget);
        arb_mul_2exp_si(radius,radius,1);
        arb_neg(radius,radius);
        arb_sqrt(radius,radius,p);
        v.enclosure(angle,p,budget);
        arb_mul_2exp_si(angle,angle,1);
        if (second) {
            arb_sin_cos_pi(*second,first,angle,p);
            arb_mul(*second,*second,radius,p);
        } else {
            arb_cos_pi(first,angle,p);
        }
        arb_mul(first,first,radius,p);
    }
};

// One immutable plan per active Gamma component, scoped to this call.
// Only the initial working precision is shared. Refinements recompute
// the enclosures from exact rationals with the same accepted digits.
struct GammaPlan {
    Q shape,d;
    bool boost=false;
    A d96,c96,log_d96;

    void prepare(const Q& s) {
        fmpq_set(shape,s);
        if (fmpq_is_one(shape)) return;
        Q third;
        fmpq_set_si(third,1,3);
        boost=fmpq_cmp_ui(shape,1)<0;
        if(boost) fmpq_add_ui(d,shape,1);
        else fmpq_set(d,shape);
        fmpq_sub(d,d,third);
        arb_set_fmpq(d96,d,96);
        arb_mul_ui(c96,d96,9,96);
        arb_rsqrt(c96,c96,96);
        arb_log(log_d96,d96,96);
    }
};

struct GammaDraw {
    const GammaPlan* plan=nullptr;
    slong accepted_bits=0;
    A accepted_log_gamma;
    NormalDraw normal;
    UniformDraw decision, extra;

    bool log_proposal(A& value, A& z, A& d_ball, slong p, DrawBudget& budget) {
        A c, base, one;
        if (p==96) {
            arb_set(d_ball,plan->d96);
            arb_set(c,plan->c96);
        } else {
            arb_set_fmpq(d_ball,plan->d,p);
            arb_mul_ui(c,d_ball,9,p);
            arb_rsqrt(c,c,p);
        }
        normal.enclosure(z,p,budget);
        arb_mul(base,c,z,p);
        arb_one(one);
        arb_neg(one,one);
        if(arb_le(base,one)) return false;
        arb_log1p(value,base,p);
        arb_mul_ui(value,value,3,p);
        return true;
    }

    void sample(const GammaPlan& prepared, DrawBudget& budget) {
        plan=&prepared;
        extra.reset();
        accepted_bits=0;
        if (fmpq_is_one(plan->shape)) return; // -log(U) is a rate-one exponential.
        for(;;) {
            budget.check();
            normal.reset(); decision.reset();
            for(slong p=96;p<=max_draw_bits;p*=2) {
                A logv,z,d_ball,threshold,term,logu;
                if(!log_proposal(logv,z,d_ball,p,budget)) break;
                if(arb_is_finite(logv)) {
                    // Marsaglia--Tsang log test, with no floating squeeze.
                    arb_expm1(term,logv,p);
                    arb_sub(term,logv,term,p);
                    arb_mul(term,term,d_ball,p);
                    arb_sqr(threshold,z,p);
                    arb_mul_2exp_si(threshold,threshold,-1);
                    arb_add(threshold,threshold,term,p);
                    decision.log(logu,p,budget);
                    if(arb_le(logu,threshold)) {
                        if (p==96) arb_set(accepted_log_gamma,plan->log_d96);
                        else arb_log(accepted_log_gamma,d_ball,p);
                        arb_add(accepted_log_gamma,accepted_log_gamma,logv,p);
                        accepted_bits=p;
                        return;
                    }
                    if(arb_gt(logu,threshold)) break;
                }
                if(p*2>max_draw_bits)
                    throw UnresolvedPN("gamma rejection decision exceeded the bit budget");
            }
        }
    }

    void log_value(A& out, slong p, DrawBudget& budget) {
        if (fmpq_is_one(plan->shape)) {
            extra.log(out,p,budget);
            arb_neg(out,out);
            arb_log(out,out,p);
            return;
        }
        if (p<=accepted_bits) {
            arb_set(out,accepted_log_gamma);
        } else {
            A z,d_ball;
            if (!log_proposal(out,z,d_ball,p,budget)) {
                arb_indeterminate(out);
                return;
            }
            arb_log(d_ball,d_ball,p);
            arb_add(out,out,d_ball,p);
        }
        if(plan->boost) {
            A u,s;
            extra.log(u,p,budget);
            arb_set_fmpq(s,plan->shape,p);
            arb_div(u,u,s,p);
            arb_add(out,out,u,p);
        }
    }
};

struct StableShape {
    Q alpha,rho,a,tau;
    GammaPlan gamma;
    bool half_normal=false;
    A h0_96;

    void entropy_term(A& out,const A& a0,const A& r0,slong p) const {
        A t;
        arb_log(t,a0,p);
        arb_mul(out,t,a0,p);
        arb_log(t,r0,p);
        arb_mul(t,t,r0,p);
        arb_add(out,out,t,p);
    }

    explicit StableShape(const MixShape& mix) {
        fmpq_set(alpha,mix.alpha);
        fmpq_set(a,mix.a);
        fmpq_one(rho);
        fmpq_sub(rho,rho,alpha);
        fmpq_mul(tau,alpha,rho);
        fmpq_mul(tau,tau,a);

        // Both envelopes are valid. Choose the efficient one if resolved.
        A pi,t,one;
        arb_const_pi(pi,96);
        arb_set_fmpq(t,tau,96);
        arb_mul(t,t,pi,96);
        arb_mul_2exp_si(t,t,1);
        arb_one(one);
        half_normal=arb_gt(t,one);
        // All rows start at 96 bits. Precompute only a shape constant,
        // and only where the inverse-power transform is used.
        if(!mix.gaussian && !fmpq_is_one(alpha) && !fmpq_equal(alpha,rho)) {
            A a0,r0;
            arb_set_fmpq(a0,alpha,96);
            arb_set_fmpq(r0,rho,96);
            entropy_term(h0_96,a0,r0,96);
            Q gamma_shape;
            fmpq_mul(gamma_shape,a,rho);
            fmpq_add_ui(gamma_shape,gamma_shape,1);
            gamma.prepare(gamma_shape);
        }
    }
};

struct StableDraw {
    const StableShape& shape;
    UniformDraw angle,decision;
    NormalDraw normal;
    GammaDraw gamma;

    // For a fixed accepted angle and working precision the same
    // enclosure is used by the rejection test and the inverse power.
    slong accepted_bits=0;
    A accepted_k;

    explicit StableDraw(const StableShape& s) : shape(s) {}

    void angle_ball(A& v, A& pi, slong p, DrawBudget& budget) {
        arb_const_pi(pi,p);
        if(shape.half_normal) {
            A tau;
            normal.enclosure(v,p,budget);
            arb_abs(v,v);
            arb_set_fmpq(tau,shape.tau,p);
            arb_sqrt(tau,tau,p);
            arb_div(v,v,tau,p);
        } else {
            angle.enclosure(v,p,budget);
            arb_mul(v,v,pi,p);
        }
    }

    void k_ball(A& out, const A& v, const A& alpha, const A& rho, slong p) {
        // K = alpha*log(sinc(alpha*v)) + rho*log(sinc(rho*v)) - log(sinc(v)).
        A t,u;
        arb_mul(t,alpha,v,p);
        arb_sinc(t,t,p); arb_log(t,t,p); arb_mul(t,t,alpha,p);
        arb_mul(u,rho,v,p);
        arb_sinc(u,u,p); arb_log(u,u,p); arb_mul(u,u,rho,p);
        arb_add(t,t,u,p);
        arb_sinc(u,v,p); arb_log(u,u,p);
        arb_sub(out,t,u,p);
    }

    void sample(DrawBudget& budget) {
        for(;;) {
            budget.check();
            normal.reset(); angle.reset(); decision.reset();
            bool accepted=false;
            for(slong p=96;p<=max_draw_bits;p*=2) {
                A v,pi,alpha,rho,k,theta,t,e;
                angle_ball(v,pi,p,budget);
                if(arb_ge(v,pi)) break;
                if(arb_is_positive(v) && arb_lt(v,pi)) {
                    arb_set_fmpq(alpha,shape.alpha,p);
                    arb_set_fmpq(rho,shape.rho,p);
                    k_ball(k,v,alpha,rho,p);
                    arb_set_fmpq(t,shape.a,p);
                    arb_mul(theta,t,k,p);
                    if(shape.half_normal) {
                        arb_sqr(t,v,p);
                        arb_set_fmpq(e,shape.tau,p);
                        arb_mul(t,t,e,p);
                        arb_mul_2exp_si(t,t,-1);
                        arb_sub(theta,theta,t,p);
                    }
                    decision.log(e,p,budget);
                    arb_neg(e,e);
                    if(arb_ge(e,theta)) {
                        arb_swap(accepted_k,k);
                        accepted_bits=p;
                        accepted=true;
                        break;
                    }
                    if(arb_lt(e,theta)) break;
                }
                if(p*2>max_draw_bits)
                    throw UnresolvedPN("stable rejection decision exceeded the bit budget");
            }
            if(accepted) break;
        }
        gamma.sample(shape.gamma,budget);
    }

    void log_inverse_power(A& out, slong p, DrawBudget& budget) {
        A alpha,rho,v,pi,k,h0;
        arb_set_fmpq(alpha,shape.alpha,p);
        arb_set_fmpq(rho,shape.rho,p);
        if (accepted_bits==p) arb_set(k,accepted_k);
        else {
            angle_ball(v,pi,p,budget);
            k_ball(k,v,alpha,rho,p);
        }
        if(p==96) arb_set(h0,shape.h0_96);
        else shape.entropy_term(h0,alpha,rho,p);
        gamma.log_value(out,p,budget);
        arb_mul(out,out,rho,p);
        arb_sub(out,out,h0,p);
        arb_sub(out,out,k,p);
    }
};

// q and all branch comparisons are exact rationals.  All Gamma laws use rate 1.
struct PrecisionLaw {
    const MixShape& mix;
    StableShape stable;
    GammaPlan first,second,half_gamma;
    bool half_alpha=false, collapsed=false, unit_beta_tail=false;

    explicit PrecisionLaw(const MixShape& parameters) : mix(parameters), stable(mix) {
        if (mix.gaussian) return;
        Q half;
        fmpq_set_si(half,1,2);
        half_alpha=fmpq_equal(mix.alpha,half);
        collapsed=half_alpha && fmpq_equal(mix.nu,half);
        unit_beta_tail=fmpq_is_one(mix.nu);
        if (!collapsed && !unit_beta_tail) {
            Q beta_first;
            fmpq_mul(beta_first,mix.alpha,mix.a);
            first.prepare(beta_first);
            second.prepare(mix.nu);
        }
        if (half_alpha) {
            Q half_gamma_shape;
            fmpq_set(half_gamma_shape,mix.a);
            if (!collapsed) fmpq_add_ui(half_gamma_shape,half_gamma_shape,1);
            fmpq_div_2exp(half_gamma_shape,half_gamma_shape,1);
            half_gamma.prepare(half_gamma_shape);
        }
    }
};

struct PrecisionDraw {
    const PrecisionLaw& law;
    StableDraw stable;
    GammaDraw first,second;
    UniformDraw uniform;

    explicit PrecisionDraw(const PrecisionLaw& law) : law(law), stable(law.stable) {}

    void sample(DrawBudget& budget) {
        if (law.mix.gaussian) return;
        if (law.half_alpha) {
            stable.gamma.sample(law.half_gamma,budget);
        } else if (!fmpq_is_one(law.mix.alpha)) {
            stable.sample(budget);
        }
        if (law.collapsed || law.unit_beta_tail) return;
        first.sample(law.first,budget);
        second.sample(law.second,budget);
    }

    void log_beta_power(A& out, slong p, DrawBudget& budget) {
        if (law.collapsed) {
            arb_zero(out);
            return;
        }
        if (law.unit_beta_tail) {
            // If B ~ Beta(alpha*a, 1), then B^alpha = U^(1/a).
            A a;
            arb_set_fmpq(a,law.mix.a,p);
            uniform.log(out,p,budget);
            arb_div(out,out,a,p);
            return;
        }
        // log(B) = -max(r,0) - log1p(exp(-abs(r))), r = log(G2/G1).
        A alpha, first_log, ratio, correction, zero;
        arb_set_fmpq(alpha,law.mix.alpha,p);
        first.log_value(first_log,p,budget);
        second.log_value(ratio,p,budget);
        arb_sub(ratio,ratio,first_log,p);
        arb_abs(correction,ratio);
        arb_neg(correction,correction);
        arb_exp(correction,correction,p);
        arb_log1p(correction,correction,p);
        arb_zero(zero);
        arb_max(out,ratio,zero,p);
        arb_add(out,out,correction,p);
        arb_mul(out,out,alpha,p);
        arb_neg(out,out);
    }

    void log_value(A& out, slong p, DrawBudget& budget) {
        if (law.mix.gaussian) { arb_zero(out); return; }
        log_beta_power(out,p,budget);
        A term;
        if (law.half_alpha) {
            // The Gamma duplication identity removes the tilted stable draw.
            stable.gamma.log_value(term,p,budget);
            arb_mul_2exp_si(term,term,-1);
            A log_two;
            arb_const_log2(log_two,p);
            arb_add(term,term,log_two,p);
            arb_add(out,out,term,p);
        } else if (!fmpq_is_one(law.mix.alpha)) {
            stable.log_inverse_power(term,p,budget);
            arb_add(out,out,term,p);
        }
    }
};

// On the Student and linked faces, raw S is Gamma(a + J, rate=1),
// where J is Bernoulli(weight). Standardization uses E[S] = a + weight.
struct LinkedPrecisionLaw {
    Q a, weight;
    GammaPlan lower,upper;
};

struct LinkedPrecisionDraw {
    const LinkedPrecisionLaw& law;
    GammaDraw gamma;

    explicit LinkedPrecisionDraw(const LinkedPrecisionLaw& parameters) : law(parameters) {}

    bool higher_component(DrawBudget& budget) {
        if (fmpq_is_zero(law.weight)) return false;
        if (fmpq_is_one(law.weight)) return true;
        UniformDraw uniform;
        for (slong p=96; p<=max_draw_bits; p*=2) {
            A u, weight;
            uniform.enclosure(u,p,budget);
            arb_set_fmpq(weight,law.weight,p);
            if (arb_le(u,weight)) return true;
            if (arb_ge(u,weight)) return false;
        }
        throw UnresolvedPN("linked component selection exceeded the bit budget");
    }

    void sample(DrawBudget& budget) {
        gamma.sample(higher_component(budget) ? law.upper : law.lower,budget);
    }

    void log_value(A& out, slong p, DrawBudget& budget) {
        gamma.log_value(out,p,budget);
    }
};

// Keep E[S] inside the certified calculation. Rounding m*Omega or rescaling
// an already-rounded row would change the target rounding cells.
struct PrecisionMean {
    Q rational;
    const MixShape* ordinary=nullptr;
    slong bits=0;
    A log_mean;

    void standardize(A& log_s, slong p) {
        if (bits<p) {
            if (ordinary) {
                A a, b, b_alpha, den;
                Q exact_sum;
                fmpq_add(exact_sum,ordinary->b,ordinary->alpha);
                arb_set_fmpq(a,ordinary->a,p);
                arb_set_fmpq(b,ordinary->b,p);
                arb_set_fmpq(b_alpha,exact_sum,p);
                arb_lgamma(log_mean,b,p);
                arb_lgamma(den,b_alpha,p);
                arb_sub(log_mean,log_mean,den,p);
                arb_log(a,a,p);
                arb_add(log_mean,log_mean,a,p);
            } else {
                arb_set_fmpq(log_mean,rational,p);
                arb_log(log_mean,log_mean,p);
            }
            bits=p;
        }
        arb_sub(log_s,log_s,log_mean,p);
    }
};

bool rounded_endpoint(double& result, const D& endpoint) {
    const double left=arf_get_d(endpoint,ARF_RND_FLOOR);
    const double right=arf_get_d(endpoint,ARF_RND_CEIL);
    if(!std::isfinite(left) || !std::isfinite(right)) return false;
    D l,r;
    arf_set_d(l,left); arf_set_d(r,right);
    arf_sub(l,endpoint,l,ARF_PREC_EXACT,ARF_RND_NEAR);
    arf_sub(r,r,endpoint,ARF_PREC_EXACT,ARF_RND_NEAR);
    const int cmp=arf_cmp(l,r);
    result=cmp<0 || (cmp==0 && even_double(left)) ? left : right;
    if(result==0) result=std::copysign(0.0,arf_sgn(endpoint)<0 ? -1.0 : 1.0);
    return true;
}

bool unique_rounding(double& out, const A& value, slong p) {
    if(!arb_is_finite(value)) return false;
    D lo,hi;
    double left,right;
    arb_get_interval_arf(lo,hi,value,p+8);
    if(!small_exp(lo) || !small_exp(hi)) return false;
    if(!rounded_endpoint(left,lo) || !rounded_endpoint(right,hi) ||
       left!=right || std::signbit(left)!=std::signbit(right)) return false;
    out=left;
    return true;
}

struct SampleLayout {
    int n,d;

    SampleLayout(SEXP size, SEXP dim, SEXP mu, SEXP sigma)
        : n(pnd_integer(size,0,max_pnd_rows,"n")),
          d(model_dimension(mu,sigma,dim==R_NilValue ? 0 : pnd_integer(dim,1,max_pnd_dim,"d"))) {
        if (d==0) d=1;
        if (static_cast<R_xlen_t>(n)*d>10000000)
            throw InvalidPN("sample matrix exceeds the native size limit");
    }
};

template<class Draw, class Law>
SEXP pnd_random_rows(const SampleLayout& layout, SEXP mu, SEXP sigma, const Law& law,
                     PrecisionMean* mean=nullptr) {
    const int size=layout.n, d=layout.d;
    const Geometry geometry(d,mu,sigma);
    Protect guard;
    SEXP result=guard.add(Rf_allocMatrix(REALSXP,size,d));
    if(size==0) return result;
    double* const output=REAL(result);
    const int pairs=(d+1)/2;
    auto normals=std::make_unique<NormalDraw[]>(pairs);
    auto z=std::make_unique<A[]>(d);
    auto pivots=std::make_unique<A[]>(d);
    auto values=std::make_unique<double[]>(d);
    DrawBudget budget;
    RngScope rng;
    slong pivot_bits=0;
    for(int i=0;i<size;++i) {
        budget.check();
        Draw precision(law);
        precision.sample(budget);
        for(int k=0;k<pairs;++k) normals[k].reset();
        bool done=false;
        for(slong p=96;p<=max_draw_bits;p*=2) {
            A scale,t,v,entry;
            precision.log_value(scale,p,budget);
            if (mean) mean->standardize(scale,p);
            arb_mul_2exp_si(scale,scale,-1);
            arb_neg(scale,scale);
            // A certified range failure. Further computation could require an
            // unbounded exponent. Never replace the affected sample.
            D lower;
            arb_get_lbound_arf(lower,scale,p);
            if(arf_cmp_si(lower,100000)>0)
                throw UnresolvedPN("simulation scale exceeded the native exponent budget");
            arb_exp(scale,scale,p);
            if(pivot_bits!=p) {
                for(int j=0;j<d;++j) {
                    arb_set_fmpq(pivots[j],geometry.lower[j*d+j],p);
                    arb_sqrt(pivots[j],pivots[j],p);
                }
                pivot_bits=p;
            }
            for (int k=0;k<pairs;++k) {
                const int j=2*k;
                normals[k].enclosure(z[j],p,budget,j+1<d ? &z[j+1] : nullptr);
            }
            for (int j=0;j<d;++j) arb_mul(z[j],z[j],pivots[j],p);
            done=true;
            for(int j=0;j<d;++j) {
                arb_set(v,z[j]);
                for(int k=0;k<j;++k) {
                    if(fmpq_is_zero(geometry.lower[j*d+k])) continue;
                    arb_set_fmpq(entry,geometry.lower[j*d+k],p);
                    arb_mul(t,entry,z[k],p);
                    arb_add(v,v,t,p);
                }
                arb_mul(v,v,scale,p);
                arb_set_fmpq(t,geometry.location[j],p);
                arb_add(v,v,t,p);
                if(!unique_rounding(values[j],v,p)) { done=false; break; }
            }
            if(done) break;
        }
        if(!done)
            throw UnresolvedPN("simulation row "+std::to_string(i+1)+
                               " exceeded the finite binary64 or precision budget");
        for(int j=0;j<d;++j) output[i+static_cast<R_xlen_t>(j)*size]=values[j];
    }
    return result;
}

SEXP pnd_random(SEXP n, SEXP dim, SEXP mu, SEXP sigma, SEXP alpha, SEXP beta, SEXP gamma) {
    const SampleLayout layout(n,dim,mu,sigma);
    Input in;
    MixShape mix;
    pnd_shape(in,mix,layout.d,alpha,beta,gamma);
    const PrecisionLaw law(mix);
    return pnd_random_rows<PrecisionDraw>(layout,mu,sigma,law);
}

SEXP pnd_unified_random(SEXP n, SEXP dim, SEXP mu, SEXP sigma, SEXP family, SEXP a,
                        SEXP alpha, SEXP delta, SEXP weight) {
    const SampleLayout layout(n,dim,mu,sigma);
    if (TYPEOF(family)!=STRSXP || XLENGTH(family)!=1 || STRING_ELT(family,0)==NA_STRING)
        throw InvalidPN("expected one unified family name");
    const std::string name=CHAR(STRING_ELT(family,0));
    PrecisionMean mean;
    if (name=="student" || name=="linked") {
        LinkedPrecisionLaw law;
        unified_scalar_shape(a,law.a,"a");
        if (name=="linked") unified_scalar_shape(weight,law.weight,"weight");
        if (fmpq_sgn(law.a)<=0 || fmpq_sgn(law.weight)<0 || fmpq_cmp_ui(law.weight,1)>0)
            throw InvalidPN("expected a > 0 and linked weight in [0,1]");
        fmpq_add(mean.rational,law.a,law.weight);
        law.lower.prepare(law.a);
        if (!fmpq_is_zero(law.weight)) {
            Q higher;
            fmpq_add_ui(higher,law.a,1);
            law.upper.prepare(higher);
        }
        return pnd_random_rows<LinkedPrecisionDraw>(layout,mu,sigma,law,&mean);
    }
    MixShape mix;
    if (name=="gaussian") {
        mix.gaussian=true;
        fmpq_one(mix.alpha);
        const PrecisionLaw law(mix);
        return pnd_random_rows<PrecisionDraw>(layout,mu,sigma,law);
    }
    if (name!="ordinary" && name!="beta") throw InvalidPN("unknown unified family");
    unified_scalar_shape(a,mix.a,"a");
    unified_scalar_shape(alpha,mix.alpha,"alpha");
    unified_scalar_shape(delta,mix.nu,"delta");
    if (fmpq_sgn(mix.a)<=0 || fmpq_sgn(mix.nu)<=0 || fmpq_sgn(mix.alpha)<=0 ||
        fmpq_cmp_ui(mix.alpha,1)>0 || (name=="beta")!=static_cast<bool>(fmpq_is_one(mix.alpha)))
        throw InvalidPN("expected reduced a,delta > 0 and an admissible alpha on this stratum");
    fmpq_mul(mix.b,mix.a,mix.alpha);
    fmpq_add(mix.b,mix.b,mix.nu);
    if (name=="beta") fmpq_div(mean.rational,mix.a,mix.b);
    else mean.ordinary=&mix;
    const PrecisionLaw law(mix);
    return pnd_random_rows<PrecisionDraw>(layout,mu,sigma,law,&mean);
}
