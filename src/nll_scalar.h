// Private to one point, precision pass and data batch. See scalar-series.md.
// Only log L_h(q) is needed by the order-zero likelihood. No derivative,
// regional or posterior calculation consumes these scalar enclosures.
struct ScalarSeries {
    const Inputs& s;
    const slong p;
    const int cap;
    Real a,b,alpha,h,inv_m,y0,top,log_init,log_cap;
    int stride=0,rise=0;
    bool usable=false, have_cap=false;
    Vec coef;
    std::array<Real,16> reciprocal;
    ScalarSeries(const Inputs& spec,slong bits)
        : s(spec),p(bits),cap(std::min(2048,s.max_terms-1)),h(p,s.d) {
        if(cap<1) return;
        const Rationals& t=s.shape->lo;
        Q w,f;
        fmpq_add(w,t[1],t[2]);
        if(fmpq_sgn(w)<=0 || fmpq_sgn(t[0])<=0) return;
        fmpq_div(f,t[1],w);
        if(fmpq_sgn(f)<=0 || fmpq_cmp_si(f,1)>=0) return;
        if(fmpz_cmp_ui(fmpq_denref(&f.value),16)<=0) {
            stride=static_cast<int>(fmpz_get_ui(fmpq_denref(&f.value)));
            rise=static_cast<int>(fmpz_get_ui(fmpq_numref(&f.value)));
        }
        a=Real(p,1)/Real(p,t[0]);
        alpha=Real(p,f);
        b=alpha/Real(p,w);
        arb_mul_2exp_si(h,h,-1);
        if(!arb_is_positive(a) || !arb_is_positive(b) || !arb_is_positive(alpha))
            return;
        const Real lb=sj::log_gamma(b);
        const Real log_inv=sj::log_gamma(b+alpha)-lb-sj::logarithm(a);
        inv_m=sj::exponential(log_inv);
        log_init=lb-sj::log_gamma(a)+h*log_inv;
        top=sj::exponential(log_init+sj::log_gamma(a+h));
        y0=b+alpha*h;
        usable=arb_is_finite(inv_m) && arb_is_positive(inv_m) &&
               arb_is_finite(top) && arb_is_positive(top);
    }
    bool extend(int n) {
        for(int k=static_cast<int>(coef.size());k<=n;++k) {
            if((k&63)==0) { Rcpp::checkUserInterrupt(); s.check_budget(); }
            const int j=stride ? k%stride:0;
            Real& g=reciprocal[j];
            if(!stride || k<stride) {
                g=Real(p);
                arb_rgamma(g,y0+alpha*Real(p,k),p);
            } else {
                // alpha*stride = rise exactly, proved in rational arithmetic.
                Real start=y0+alpha*Real(p,k-stride), product(p);
                arb_rising_ui(product,start,rise,p);
                g=g/product;
            }
            Real c=top*g;
            if(!arb_is_finite(c) || !arb_is_positive(c)) { usable=false; return false; }
            coef.emplace_back(std::move(c));
            top=top*(a+h+Real(p,k))*inv_m/Real(p,k+1);
        }
        return true;
    }
    bool log_factor(arb_ptr out,const Real& q,slong outer,int& work) {
        if(!usable || !arb_is_nonnegative(q) || !arb_is_finite(q)) return false;
        // h=1 gives L_1(0)=E[T]=1 independently of the shape.
        if(s.d==2 && arb_is_zero(q)) { arb_zero(out); work=1; return true; }
        D l,u;
        arb_get_interval_arf(l,u,q,p);
        Real lo(p),hi(p);
        arb_set_arf(lo,l); arb_set_arf(hi,u);
        if(!arb_is_nonnegative(lo) || !arb_is_finite(hi)) return false;
        // Length selection is heuristic. Only the first omitted moment
        // and the final log radius decide whether the result is usable.
        int n=0;
        Real tail(p);
        if(!arb_is_zero(hi)) {
            if(arb_gt(hi,Real(p,3))) {
                const Real N(p,cap);
                if(!have_cap) {
                    log_cap=log_init+sj::log_gamma(a+h+N)-sj::log_gamma(N+Real(p,1))+
                            N*sj::logarithm(inv_m)-sj::log_gamma(y0+alpha*N);
                    have_cap=true;
                }
                const Real test=log_cap+N*sj::logarithm(hi);
                if(!arb_is_negative(test)) return false;
            }
            Real target(p,1);
            arb_mul_2exp_si(target,target,-outer/2-32);
            n=std::min(16,cap);
            for(;;) {
                if(!extend(n)) return false;
                tail=coef[n]*sj::pow_ui(hi,n);
                if(arb_lt(tail,target)) break;
                if(n==cap) return false;
                n=std::min(cap,n+std::min(64,n));
            }
        } else if(!extend(0)) return false;
        // For nonnegative t, |R_n(exp(-t))| <= t^n/n!.
        // Monotonicity of the true transform brackets every q in [lo,hi].
        auto at=[&](const Real& x) {
            Real v=coef[n ? n-1:0];
            for(int j=n-2;j>=0;--j) {
                arb_mul(v,v,x,p);
                arb_sub(v,coef[j],v,p);
            }
            arb_add_error(v,tail);
            return v;
        };
        Real value=at(hi);
        if(!arf_equal(l,u)) {
            const Real lower_arg=at(lo);
            arb_union(value,value,lower_arg,p);
        }
        if(!arb_is_positive(value) || !arb_is_finite(value)) return false;
        Real ans(outer);
        arb_log(ans,value,outer);
        if(!arb_is_finite(ans) || mag_cmp_2exp_si(arb_radref(&ans.value),-outer/2-4)>0)
            return false;
        arb_set(out,ans);
        work=n+1;
        return true;
    }
};
