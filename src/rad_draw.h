// Direct standardized radial draws. Included after sampler.h in core.cpp.
namespace prabhakar { namespace { namespace rad_draw {

void fields(const Rcpp::List& x, std::initializer_list<const char*> keys) {
    if (Rf_isObject(x) || Rf_getAttrib(x,R_DimSymbol)!=R_NilValue ||
        XLENGTH(x)!=static_cast<R_xlen_t>(keys.size()))
        throw InvalidPN("invalid radial draw specification");
    for (const char* key : keys)
        if (!x.containsElementNamed(key))
            throw InvalidPN(std::string("missing radial draw field ")+key);
}

void coordinate(const Rcpp::List& law,const char* key,Q& q) {
    SEXP x=law[key];
    if (TYPEOF(x)==STRSXP && XLENGTH(x)==1) {
        // The resolver sends unsigned rational text. GMP alone would also
        // accept whitespace between digits and silently concatenate them.
        SEXP s=STRING_ELT(x,0);
        if (s==NA_STRING || LENGTH(s)>65536 ||
            std::strspn(CHAR(s),"0123456789/")!=static_cast<std::size_t>(LENGTH(s)))
            throw InvalidPN(std::string("invalid reduced coordinate ")+key);
    }
    unified_scalar_shape(x,q,key);
}

// Precompute log(2 E[S]) and the normal binary64 range on the log scale.
// A refinement in one row must not change any later row's digit consumption.
// Rebuild constants at the same precision for each visit to a given pass.
struct Scale {
    A offset,low,high;
    slong initial=96, bits=0;

    void prepare(PrecisionMean& mean,slong p) {
        p=std::max(initial,p);
        if (bits==p) return;
        if (mean.bits>p) mean.bits=0;
        A log_two;
        arb_const_log2(log_two,p);
        arb_mul_si(low,log_two,-1022,p);
        arb_set_d(high,std::numeric_limits<double>::max());
        arb_log(high,high,p);
        arb_zero(offset);
        mean.standardize(offset,p); // log(1 / E[S])
        arb_sub(offset,log_two,offset,p);
        bits=p;
    }

    explicit Scale(PrecisionMean& mean) {
        // Resolve deterministic cancellation before opening the RNG scope.
        for (slong p=96;p<=max_draw_bits;p*=2) {
            prepare(mean,p);
            if (arb_is_finite(offset) && mag_cmp_2exp_si(arb_radref(&offset.value),-64)<=0) {
                initial=p;
                return;
            }
        }
        throw UnresolvedPN("radial precision normalization exceeded the bit budget");
    }
};

template<class Draw, class Law>
SEXP sample(int n,int d,bool squared,const Law& law,PrecisionMean& mean) {
    Protect guard;
    SEXP result=guard.add(Rf_allocVector(REALSXP,n));
    if (!n) return result;
    double* const out=REAL(result);
    Q h;
    fmpq_set_si(h,d,2);
    GammaPlan radial;
    radial.prepare(h);
    Scale scale(mean);
    DrawBudget budget;
    RngScope rng;
    for (int i=0;i<n;++i) {
        try {
            budget.check();
            Draw precision(law);
            precision.sample(budget);
            GammaDraw gamma;
            bool done=false;
            for (slong p=96;p<=max_draw_bits;p*=2) {
                A log_s,value;
                precision.log_value(log_s,p,budget);
                // S first, then independent G ~ Gamma(d/2, rate=1).
                // Refinements append digits to the original uniforms only.
                if (p==96) gamma.sample(radial,budget);
                gamma.log_value(value,p,budget);
                scale.prepare(mean,p);
                arb_add(value,value,scale.offset,p);
                arb_sub(value,value,log_s,p);
                if (!squared) arb_mul_2exp_si(value,value,-1);
                if (!arb_is_finite(value)) continue;
                if (arb_gt(value,scale.high))
                    throw UnresolvedPN("radial result exceeds the binary64 range");
                if (arb_lt(value,scale.low))
                    throw UnresolvedPN("radial result falls below the normal binary64 range");
                if (!arb_ge(value,scale.low) || !arb_le(value,scale.high)) continue;
                arb_exp(value,value,p);
                if (unique_rounding(out[i],value,p) && out[i]>0 && std::isnormal(out[i])) {
                    done=true;
                    break;
                }
            }
            if (!done) throw UnresolvedPN("radial rounding exceeded the bit budget");
        } catch (const UnresolvedPN& e) {
            // Preserve the condition prefix for native_failure(). No redraw.
            throw std::runtime_error(std::string(e.what())+" at row "+std::to_string(i+1));
        }
    }
    return result;
}

SEXP evaluate(const Rcpp::List& spec) {
    fields(spec,{"law","n","d","squared"});
    const int n=pnd_integer(spec["n"],0,max_pnd_rows,"n");
    const int d=pnd_integer(spec["d"],1,max_pnd_dim,"d");
    SEXP flag=spec["squared"], raw=spec["law"];
    if (TYPEOF(flag)!=LGLSXP || XLENGTH(flag)!=1 || Rf_isObject(flag) ||
        Rf_getAttrib(flag,R_DimSymbol)!=R_NilValue || LOGICAL_ELT(flag,0)==NA_LOGICAL)
        throw InvalidPN("squared must be TRUE or FALSE");
    const bool squared=LOGICAL_ELT(flag,0);
    if (TYPEOF(raw)!=VECSXP) throw InvalidPN("expected a reduced radial law");
    const Rcpp::List law(raw);
    if (!law.containsElementNamed("family")) throw InvalidPN("missing radial family");
    SEXP name=law["family"];
    if (TYPEOF(name)!=STRSXP || !plain_vector(name) || XLENGTH(name)!=1 ||
        STRING_ELT(name,0)==NA_STRING)
        throw InvalidPN("expected one radial family");
    const std::string family=CHAR(STRING_ELT(name,0));
    PrecisionMean mean;
    if (family=="student" || family=="linked") {
        fields(law,{"family","a","weight"});
        LinkedPrecisionLaw linked;
        coordinate(law,"a",linked.a);
        coordinate(law,"weight",linked.weight);
        if (fmpq_sgn(linked.a)<=0 || fmpq_sgn(linked.weight)<0 ||
            fmpq_cmp_ui(linked.weight,1)>=0 ||
            (family=="student")!=static_cast<bool>(fmpq_is_zero(linked.weight)))
            throw InvalidPN("invalid Student or linked precision shape");
        fmpq_add(mean.rational,linked.a,linked.weight);
        linked.lower.prepare(linked.a);
        if (family=="linked") {
            Q higher;
            fmpq_add_ui(higher,linked.a,1);
            linked.upper.prepare(higher);
        }
        return sample<LinkedPrecisionDraw>(n,d,squared,linked,mean);
    }
    MixShape mix;
    if (family=="gaussian") {
        fields(law,{"family"});
        mix.gaussian=true;
        fmpq_one(mix.alpha);
        fmpq_one(mean.rational);
    } else if (family=="beta" || family=="ordinary") {
        fields(law,{"family","a","alpha","b","delta"});
        coordinate(law,"a",mix.a);
        coordinate(law,"alpha",mix.alpha);
        coordinate(law,"b",mix.b);
        coordinate(law,"delta",mix.nu);
        Q b;
        fmpq_mul(b,mix.a,mix.alpha);
        fmpq_add(b,b,mix.nu);
        if (fmpq_sgn(mix.a)<=0 || fmpq_sgn(mix.nu)<=0 || fmpq_sgn(mix.alpha)<=0 ||
            fmpq_cmp_ui(mix.alpha,1)>0 || !fmpq_equal(b,mix.b) ||
            (family=="beta")!=static_cast<bool>(fmpq_is_one(mix.alpha)))
            throw InvalidPN("invalid beta or ordinary precision shape");
        if (family=="beta") fmpq_div(mean.rational,mix.a,mix.b);
        else mean.ordinary=&mix;
    } else throw InvalidPN("unknown radial family");
    const PrecisionLaw precision(mix);
    return sample<PrecisionDraw>(n,d,squared,precision,mean);
}

}}}
