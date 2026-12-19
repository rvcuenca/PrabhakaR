// A local table per radius band. No derivative enclosure survives this
// Evaluation. The original radial engine remains the fallback for every row.
struct DerivativeBatch {
    using Series=fused9013::Series;
    const Inputs& s;
    slong outer;
    Vec q;
    bool recovered=false;
    bool permit_recovery;
    std::vector<int> band;
    std::array<std::unique_ptr<Series>,2> plans;
    Real argument(int i,const Vec& L,const Vec& loc,slong p) {
        Vec y=zero(s.d,p);
        for(int j=0;j<s.d;++j) {
            s.data.set(y[j],i+j*s.n);
            arb_sub(y[j],y[j],loc[j],p);
        }
        solve(L,y,s.d,p,false);
        Real z(p);
        for(const Real& a:y) {
            // Inexact cancellation in the original triangular solve can
            // dominate tiny mixed partials. Preserve the old routing then.
            if(p==outer && permit_recovery && !arb_is_zero(a) && arb_contains_zero(a))
                permit_recovery=false;
            z=z+square(a);
        }
        arb_mul_2exp_si(z,z,-1);
        return z;
    }
    DerivativeBatch(const Inputs& spec,const Vec& L,const Vec& loc,slong p)
        : s(spec),outer(p),q(zero(s.n,p)),permit_recovery(p>=128),band(s.n,-1) {
        const auto& t=s.shape->lo;
        Q w,f;
        fmpq_add(w,t[1],t[2]);
        fmpq_div(f,t[1],w);
        int stride=0,rise=0;
        if(fmpz_cmp_ui(fmpq_denref(&f.value),16)<=0 &&
           fmpz_cmp_ui(fmpq_numref(&f.value),4)<=0) {
            stride=static_cast<int>(fmpz_get_ui(fmpq_denref(&f.value)));
            rise=static_cast<int>(fmpz_get_ui(fmpq_numref(&f.value)));
        }
        Real end[2]={Real(p),Real(p)};
        bool used[2]={false,false};
        for(int i=0;i<s.n;++i) {
            if((i&63)==0) { Rcpp::checkUserInterrupt(); s.check_budget(); }
            q[i]=argument(i,L,loc,p);
            if(!arb_is_finite(q[i]) || !arb_is_nonnegative(q[i]) ||
               !arb_le(q[i],Real(p,16))) continue;
            const int g=arb_le(q[i],Real(p,3)) ? 0:1;
            band[i]=g; used[g]=true;
            D hi; arb_get_ubound_arf(hi,q[i],p);
            if(arf_cmp(hi,arb_midref(&end[g].value))>0) arb_set_arf(end[g],hi);
        }
        D eps;
        arf_set_fmpq(eps,s.eps,64,ARF_RND_FLOOR);
        const slong goal=std::min<slong>(p-12,std::max<slong>(p/2+8,
            32+static_cast<slong>(FLINT_BIT_COUNT(static_cast<ulong>(s.n)))-arf_abs_bound_lt_2exp_si(eps)));
        for(int g=0;g<2;++g) if(used[g]) {
            s.check_budget();
            // Use a tail estimate at a fixed degree to decide whether
            // large cancellation is likely. It never certifies a row.
            slong extra=0;
            if(g && p<s.max_bits) {
                sj::Shape sh(t[0],t[1],t[2],s.d,p);
                Real est(p),threshold(p,1);
                arb_mul_2exp_si(threshold,threshold,-goal);
                const int probe=std::min(256,s.max_terms);
                bool modest=arb_is_positive(sh.a.val) && arb_is_positive(sh.b.val) &&
                    arb_is_positive(sh.alpha.val) &&
                    sh.tail_bound(est,sh.half,probe,end[g],s.order) &&
                    arb_lt(est,threshold);
                extra=modest ? 16:256;
            }
            slong bits=std::min<slong>(s.max_bits,p+extra);
            Real radius(end[g],bits);
            auto plan=std::make_unique<Series>(Real(bits,t[0]),Real(bits,t[1]),
                Real(bits,t[2]),radius,s.d,s.order);
            Real target(bits,1);
            arb_mul_2exp_si(target,target,-goal);
            const int cap=std::min(s.max_terms,g?1024:384);
            if(!plan->build(target,cap,true,stride,rise,s.deadline)) {
                s.check_budget();
                if(!g || !permit_recovery || p>=s.max_bits) continue;
                // A difficult companion must not force *every* member
                // onto a contour. Reduce the rank of the upper endpoint
                // until a fully certified prefix fits. No row is reordered.
                Vec ends;
                for(int i=0;i<s.n;++i) if(band[i]==g) {
                    D hi; arb_get_ubound_arf(hi,q[i],p);
                    if(arf_cmp(hi,arb_midref(&end[g].value))<0) {
                        ends.emplace_back(p);
                        arb_set_arf(ends.back(),hi);
                    }
                }
                if(ends.empty()) continue;
                std::sort(ends.begin(),ends.end(),
                    [](const Real& x,const Real& y){ return arb_lt(x,y)!=0; });
                ends.erase(std::unique(ends.begin(),ends.end(),
                    [](const Real& x,const Real& y){ return arb_equal(x,y)!=0; }),ends.end());
                bits=std::min<slong>(s.max_bits,p+256);
                Real strict(bits,1);
                arb_mul_2exp_si(strict,strict,-std::max<slong>(goal,p/2+32));
                for(size_t n=ends.size();n;n/=2) {
                    s.check_budget();
                    plan=std::make_unique<Series>(Real(bits,t[0]),Real(bits,t[1]),
                        Real(bits,t[2]),Real(ends[n-1],bits),s.d,s.order);
                    if(plan->build(strict,cap,true,stride,rise,s.deadline)) {
                        recovered=true;
                        break;
                    }
                }
                s.check_budget();
                if(!recovered) continue;
            }
            if(bits>p) {
                // Rebuild Cholesky factors from the exact LDL decomposition.
                Vec highL=zero(s.d*s.d,bits),highLoc=zero(s.d,bits);
                for(int j=0;j<s.d;++j) {
                    highLoc[j]=s.mu->ball(j,bits);
                    for(int h=0;h<=j;++h) {
                        const Real a(bits,s.exact_factor->lower[j*s.d+h]);
                        if(h==j) arb_sqrt(highL[j*s.d+h],a,bits);
                        else highL[j*s.d+h]=a*highL[h*s.d+h];
                    }
                }
                for(int i=0;i<s.n;++i) if(band[i]==g) {
                    if((i&63)==0) { Rcpp::checkUserInterrupt(); s.check_budget(); }
                    if(!recovered || arb_le(q[i],plan->radius))
                        q[i]=argument(i,highL,highLoc,bits);
                }
            }
            plans[g]=std::move(plan);
        }
    }
    bool row(int i,arb_ptr out,int& work,const char*& method) {
        const int g=band[i];
        if(g<0 || !plans[g]) return false;
        Series& t=*plans[g];
        if(q[i].bits!=t.bits || !arb_is_finite(q[i]) || !arb_is_nonnegative(q[i]) || !arb_le(q[i],t.radius))
            return false;
        // Leave the origin identity and special handling in the original engine.
        if(s.d==2 && arb_is_zero(q[i])) return false;
        fused9013::Full r;
        t.eval(r,q[i],false);
        if(!fused9013::normalized(r,4,s.order) || arb_is_negative(r[17])) return false;
        arb_nonnegative_part(r[17],r[17]);
        const bool rescue=g==1 && recovered;
        const slong limit=rescue ? -outer/2-4:-outer/3;
        for(int j=15;j<30;++j) if(fused9013::wanted(4,s.order,j)) {
            if(!arb_is_finite(r[j]) ||
               mag_cmp_2exp_si(arb_radref(&r[j].value),limit)>0) return false;
        }
        for(int j=15;j<30;++j) arb_set(out+j,r[j]);
        work=arb_is_zero(q[i]) ? 1 : t.degree;
        method=rescue ? "recovered_derivative_series" :
               t.bits>outer ? "guarded_derivative_series":"derivative_series";
        return true;
    }
};
