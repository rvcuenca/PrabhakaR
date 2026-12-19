// Student and linked Student share a rate and differ by one gamma shape.
// Their mean-one mixing law has rate a+w and mass w on the upper shape.
SEXP unified_gamma_density(SEXP x, SEXP mu, SEXP scatter, const Q& a, const Q& weight,
                           const Q& tolerance, bool log_scale, bool diagnostics) {
    const Layout layout(x,mu,scatter);
    const Geometry geometry(layout.d,mu,scatter);
    Q half, order, rate, odds;
    fmpq_set_si(half,layout.d,2);
    fmpq_add(order,a,half);
    fmpq_add(rate,a,weight);
    fmpq_div(odds,order,a);
    fmpq_mul(odds,odds,weight);
    Protect protect;
    Output out(protect,layout.n,output_mode(log_scale,diagnostics),layout.labels);
    GaussianOutput store(tolerance,log_scale);
    auto residual=std::make_unique<Q[]>(layout.d);
    const auto deadline=Clock::now()+std::chrono::seconds(30);
    // Retry higher precision only when the lgamma difference or a row's
    // enclosure requires it. The same constant is used throughout a batch.
    for (slong bits : {160,384,1024,3072}) {
        A hp, ap, rp, one_minus_w, op, t, base;
        arb_set_fmpq(hp,half,bits); arb_set_fmpq(ap,a,bits);
        arb_set_fmpq(rp,rate,bits); arb_set_fmpq(op,order,bits);
        arb_set_fmpq(t,weight,bits); arb_neg(t,t); arb_add_ui(one_minus_w,t,1,bits);
        arb_lgamma(base,op,bits); arb_lgamma(t,ap,bits); arb_sub(base,base,t,bits);
        arb_const_pi(t,bits); arb_mul_2exp_si(t,t,1); arb_mul(t,t,rp,bits);
        arb_log(t,t,bits); arb_submul(base,t,hp,bits);
        arb_set_fmpq(t,geometry.determinant,bits); arb_log(t,t,bits);
        arb_mul_2exp_si(t,t,-1); arb_sub(base,base,t,bits);
        bool ok=true;
        for (int i=0;i<layout.n;++i) {
            if (Clock::now()>=deadline) return R_NilValue;
            bool infinite=false;
            for (int j=0;j<layout.d;++j) {
                const double coordinate_value=coordinate(x,i+static_cast<R_xlen_t>(j)*layout.n);
                if (std::isnan(coordinate_value)) throw InvalidPN("x must not contain NA or NaN");
                if (!std::isfinite(coordinate_value)) infinite=true;
                else {
                    exact_double(residual[j],coordinate_value);
                    fmpq_sub(residual[j],residual[j],geometry.location[j]);
                }
            }
            Result result;
            if (infinite) result.log_value=R_NegInf;
            else {
                Q q;
                geometry.half_radius(q,residual.get());
                fmpq_div(q,q,rate);
                A arg, log_density;
                arb_set_fmpq(arg,q,bits);
                arb_log1p(t,arg,bits);
                arb_set(log_density,base); arb_submul(log_density,op,t,bits);
                if (!fmpq_is_zero(weight)) {
                    fmpq_add_ui(q,q,1);
                    fmpq_div(q,odds,q);
                    arb_set_fmpq(t,q,bits);
                    arb_add(t,t,one_minus_w,bits); arb_log(t,t,bits);
                    arb_add(log_density,log_density,t,bits);
                }
                if (!store.store(result,log_density)) { ok=false; break; }
            }
            out.put(i,result);
        }
        if (ok) return out.object;
    }
    return R_NilValue;
}

SEXP unified_density_impl(SEXP x, SEXP mu, SEXP scatter, SEXP a_arg,
                          SEXP alpha, SEXP b, SEXP weight, SEXP tol,
                          bool log_scale, bool diagnostics) {
    Q tolerance;
    scalar_shape(tol,tolerance,"tol");
    if (fmpq_sgn(tolerance)<=0) throw InvalidPN("tol must be positive");
    MixShape mix;
    unified_scalar_shape(a_arg,mix.a,"a");
    if (fmpq_sgn(mix.a)<=0) throw InvalidPN("a must be positive");
    if (weight!=R_NilValue) {
        Q w;
        unified_scalar_shape(weight,w,"weight");
        if (fmpq_sgn(w)<0 || fmpq_cmp_ui(w,1)>=0) throw InvalidPN("invalid linked weight");
        return unified_gamma_density(x,mu,scatter,mix.a,w,tolerance,log_scale,diagnostics);
    }
    unified_scalar_shape(alpha,mix.alpha,"alpha");
    unified_scalar_shape(b,mix.b,"b");
    fmpq_mul(mix.nu,mix.a,mix.alpha); fmpq_sub(mix.nu,mix.b,mix.nu);
    if (fmpq_sgn(mix.alpha)<=0 || fmpq_cmp_ui(mix.alpha,1)>0 || fmpq_sgn(mix.nu)<=0)
        throw InvalidPN("invalid reduced PN shape");
    const SEXP leps=log_scale ? tol : R_NilValue;
    auto endpoint=[&](const Q& radius, const Q& volume, bool bounds) {
        return density_impl(x,R_NilValue,R_NilValue,R_NilValue,mu,scatter,tol,leps,
                            output_mode(log_scale,bounds),nullptr,&mix,&radius,&volume);
    };
    if (fmpq_is_one(mix.alpha)) {
        Q mean;
        fmpq_div(mean,mix.a,mix.b);
        return endpoint(mean,mean,diagnostics);
    }
    // m = a Gamma(b)/Gamma(b+alpha). Combining the endpoints in *opposite*
    // order encloses m^(-d/2) K(q/m) by complete monotonicity of K.
    Q balpha;
    fmpq_add(balpha,mix.b,mix.alpha);
    for (slong bits : {192,512,1536}) {
        A t, lm;
        arb_set_fmpq(t,mix.b,bits); arb_lgamma(lm,t,bits);
        arb_set_fmpq(t,balpha,bits); arb_lgamma(t,t,bits); arb_sub(lm,lm,t,bits);
        arb_set_fmpq(t,mix.a,bits); arb_log(t,t,bits); arb_add(lm,lm,t,bits);
        arb_exp(t,lm,bits);
        if (!arb_is_positive(t) || arb_rel_accuracy_bits(t)<80) continue;
        I enclosure;
        if (!enclosure.set(t,bits) || arf_sgn(enclosure.lo)<=0) continue;
        Q lo,hi;
        arf_get_fmpq(lo,enclosure.lo); arf_get_fmpq(hi,enclosure.hi);
        Protect protect;
        SEXP lower=protect.add(endpoint(lo,hi,true));
        if (lower==R_NilValue) return R_NilValue;
        SEXP upper=protect.add(endpoint(hi,lo,true));
        if (upper==R_NilValue) return R_NilValue;
        SEXP lv=VECTOR_ELT(lower,0), le=VECTOR_ELT(lower,1);
        SEXP hv=VECTOR_ELT(upper,0), he=VECTOR_ELT(upper,1);
        Output out(protect,XLENGTH(lv),output_mode(log_scale,diagnostics),Rf_getAttrib(lv,R_NamesSymbol));
        bool ok=true;
        for (R_xlen_t i=0;i<XLENGTH(lv);++i) {
            Result r;
            if (REAL(lv)[i]==R_NegInf && REAL(hv)[i]==R_NegInf) r.log_value=R_NegInf;
            else {
                I range;
                D err;
                arf_set_d(range.lo,REAL(lv)[i]); arf_set_d(err,REAL(le)[i]);
                arf_sub(range.lo,range.lo,err,ARF_PREC_EXACT,ARF_RND_FLOOR);
                arf_set_d(range.hi,REAL(hv)[i]); arf_set_d(err,REAL(he)[i]);
                arf_add(range.hi,range.hi,err,ARF_PREC_EXACT,ARF_RND_CEIL);
                if (!log_scale && arf_sgn(range.lo)<0) arf_zero(range.lo);
                if (!stored_pair(log_scale?r.log_value:r.value, log_scale?r.log_bound:r.bound,
                                 range,tolerance,bits)) { ok=false; break; }
            }
            out.put(i,r);
        }
        if (ok) return out.object;
    }
    return R_NilValue;
}
