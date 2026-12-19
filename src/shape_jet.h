// Included by core.cpp, after model.h. All elementary operations on Real use Arb.
namespace sj {

struct Real : A {
    slong bits;
    Real() : bits(64) {}
    explicit Real(slong p, slong value=0) : bits(p) { arb_set_si(*this,value); }
    Real(slong p,const Q& value) : bits(p) { arb_set_fmpq(*this,value,p); }
    Real(arb_srcptr value,slong p) : bits(p) { arb_set(*this,value); }
    Real(const Real& other) : A(),bits(other.bits) { arb_set(*this,other); }
    Real(Real&& other) noexcept : bits(other.bits) { arb_swap(*this,other); }
    Real& operator=(const Real& other) { bits=other.bits; arb_set(*this,other); return *this; }
    Real& operator=(Real&& other) noexcept { bits=other.bits; arb_swap(*this,other); return *this; }
};

#define SJ_BINARY_OPERATOR(symbol,func) \
inline Real operator symbol(const Real& a,const Real& b) { \
    Real z(std::max(a.bits,b.bits)); func(z,a,b,z.bits); return z; }
SJ_BINARY_OPERATOR(+,arb_add)
SJ_BINARY_OPERATOR(-,arb_sub)
SJ_BINARY_OPERATOR(*,arb_mul)
SJ_BINARY_OPERATOR(/,arb_div)
#undef SJ_BINARY_OPERATOR

inline Real operator-(const Real& a) { Real z(a.bits); arb_neg(z,a); return z; }
inline Real absolute(const Real& a) { Real z(a.bits); arb_abs(z,a); return z; }
inline Real largest(const Real& a,const Real& b) {
    Real z(std::max(a.bits,b.bits)); arb_max(z,a,b,z.bits); return z;
}
inline Real logarithm(const Real& a) { Real z(a.bits); arb_log(z,a,z.bits); return z; }
inline Real exponential(const Real& a) { Real z(a.bits); arb_exp(z,a,z.bits); return z; }
inline Real pow_ui(const Real& a,ulong k) { Real z(a.bits); arb_pow_ui(z,a,k,z.bits); return z; }
inline Real power(const Real& a,const Real& b) {
    Real z(std::max(a.bits,b.bits)); arb_pow(z,a,b,z.bits); return z;
}
inline bool broad_gamma_arg(const Real& a) {
    return arb_is_positive(a) && !arb_is_exact(a) && arb_rel_accuracy_bits(a)<24;
}
// Monotonicity of psi and psi_1 on the positive axis gives ranges from
// point evaluations. The monotonicities have opposite signs; taking a hull
// of each pair avoids relying on the ordering of rounded endpoints.
inline void broad_log_gamma(const Real& a,Real& value,Real& slope,Real* curvature) {
    const slong p=a.bits;
    D l,h; arb_get_interval_arf(l,h,a,p);
    Real lo(p),hi(p),ml(p),ll(p),lh(p);
    arb_set_arf(lo,l); arb_set_arf(hi,h); arb_get_mid_arb(ml,a);
    arb_digamma(ll,lo,p); arb_digamma(lh,hi,p); arb_union(slope,ll,lh,p);
    arb_lgamma(value,ml,p);
    value=value+(a-ml)*slope;
    if(curvature) {
        Real tlo(p),thi(p);
        P arg,result;
        arb_poly_set_coeff_si(arg,1,1);
        arb_poly_set_coeff_arb(arg,0,lo); arb_poly_digamma_series(result,arg,2,p);
        arb_poly_get_coeff_arb(tlo,result,1);
        arb_poly_set_coeff_arb(arg,0,hi); arb_poly_digamma_series(result,arg,2,p);
        arb_poly_get_coeff_arb(thi,result,1);
        arb_union(*curvature,tlo,thi,p);
    }
}
inline Real log_gamma(const Real& a) {
    Real z(a.bits);
    if(broad_gamma_arg(a)) { Real s(a.bits); broad_log_gamma(a,z,s,nullptr); }
    else arb_lgamma(z,a,z.bits);
    return z;
}

constexpr int left[6]={0,0,0,1,1,2};
constexpr int right[6]={0,1,2,1,2,2};
struct Jet {
    Real val;
    std::array<Real,3> g;
    std::array<Real,6> h;
    Jet() = default;
    explicit Jet(const Real& x,int coordinate=-1) : val(x) {
        if(coordinate>=0) arb_one(g[coordinate]);
    }
};
inline Jet operator+(const Jet& a,const Jet& b) {
    Jet z(a.val+b.val);
    for(int i=0;i<3;++i) z.g[i]=a.g[i]+b.g[i];
    for(int i=0;i<6;++i) z.h[i]=a.h[i]+b.h[i];
    return z;
}
inline Jet operator-(const Jet& a,const Jet& b) {
    Jet z(a.val-b.val);
    for(int i=0;i<3;++i) z.g[i]=a.g[i]-b.g[i];
    for(int i=0;i<6;++i) z.h[i]=a.h[i]-b.h[i];
    return z;
}
inline Jet operator*(const Jet& a,const Jet& b) {
    Jet z(a.val*b.val);
    for(int i=0;i<3;++i) z.g[i]=a.g[i]*b.val+a.val*b.g[i];
    for(int t=0;t<6;++t) {
        const int i=left[t], j=right[t];
        z.h[t]=a.h[t]*b.val+a.val*b.h[t]+a.g[i]*b.g[j]+a.g[j]*b.g[i];
    }
    return z;
}
inline Jet scale(const Jet& a,const Real& c) {
    Jet z(a.val*c);
    for(int i=0;i<3;++i) z.g[i]=a.g[i]*c;
    for(int t=0;t<6;++t) z.h[t]=a.h[t]*c;
    return z;
}
inline Jet compose(const Jet& a,const Real& f,const Real& df,const Real& ddf) {
    Jet z(f);
    for(int i=0;i<3;++i) z.g[i]=df*a.g[i];
    for(int t=0;t<6;++t) z.h[t]=df*a.h[t]+ddf*a.g[left[t]]*a.g[right[t]];
    return z;
}
inline Jet inverse(const Jet& a) {
    const Real inv=Real(a.val.bits,1)/a.val, square=inv*inv;
    return compose(a,inv,-square,Real(a.val.bits,2)*square*inv);
}
inline Jet log_jet(const Jet& a) {
    const Real inv=Real(a.val.bits,1)/a.val;
    return compose(a,logarithm(a.val),inv,-(inv*inv));
}
inline Jet exp_jet(const Jet& a) {
    const Real e=exponential(a.val);
    return compose(a,e,e,e);
}
inline Jet lgamma_jet(const Jet& a) {
    const slong bits=a.val.bits;
    if(broad_gamma_arg(a.val)) {
        Real f(bits),df(bits),ddf(bits);
        broad_log_gamma(a.val,f,df,&ddf);
        return compose(a,f,df,ddf);
    }
    P input,output;
    arb_poly_set_coeff_arb(input,0,a.val);
    arb_poly_set_coeff_si(input,1,1);
    arb_poly_lgamma_series(output,input,3,bits);
    Real f(bits),df(bits),ddf(bits);
    arb_poly_get_coeff_arb(f,output,0); arb_poly_get_coeff_arb(df,output,1);
    arb_poly_get_coeff_arb(ddf,output,2); arb_mul_2exp_si(ddf,ddf,1);
    return compose(a,f,df,ddf);
}

template<std::size_t N>
Real max_abs(const std::array<Real,N>& v) {
    Real result;
    for(const auto& x:v) result=largest(result,absolute(x));
    return result;
}

// Upper bounds on first and second log-coefficient derivatives, after
// division by (l+1)^2 at indices k=N+l.
struct Envelope {
    Real gradient,hessian;
    void gamma_factor(const Jet& at_n,const Jet& slope) {
        const Real x=at_n.val, one(x.bits,1), inv=one/x;
        const Real psi_bound=one+inv+x+absolute(slope.val);
        const Real tri_bound=inv+inv*inv;
        const Real v=largest(max_abs(at_n.g),max_abs(slope.g));
        const Real w=largest(max_abs(at_n.h),max_abs(slope.h));
        gradient=gradient+psi_bound*v;
        hessian=hessian+tri_bound*v*v+psi_bound*w;
    }
};

struct Shape {
    slong bits;
    Real half, one;
    Jet a,b,alpha,log_m,constant;
    Shape(const Q& rho,const Q& u,const Q& v,int d,slong p)
        : Shape(Real(p,rho),Real(p,u),Real(p,v),d,p) {}
    Shape(const Real& rho,const Real& u,const Real& v,int d,slong p)
        : bits(p),half(p,d),one(p,1) {
        arb_mul_2exp_si(half,half,-1);
        const Jet r(rho,0), x(u,1), y(v,2);
        const Jet iw=inverse(x+y);
        a=inverse(r);
        alpha=x*iw;
        b=alpha*iw;
        if(arb_is_zero(v)) { alpha.val=one; b.val=one/u; }
        const Jet lb=lgamma_jet(b);
        constant=lb-lgamma_jet(a);
        log_m=log_jet(a)+lb-lgamma_jet(b+alpha);
        if(broad_gamma_arg(b.val)) {
            // Wendel: b^alpha(1+alpha/b)^(alpha-1)
            // <= Gamma(b+alpha)/Gamma(b) <= b^alpha.
            const Real center=logarithm(a.val)-alpha.val*logarithm(b.val);
            const Real upper=center+(one-alpha.val)*logarithm(one+alpha.val/b.val);
            Real available(p);
            arb_union(available,center,upper,p);
            if(arb_is_finite(available)) {
                if(!arb_is_finite(log_m.val)) log_m.val=available;
                else if(!arb_intersection(log_m.val,log_m.val,available,p))
                    arb_indeterminate(log_m.val);
            }
        }
    }

    Real ratio_bound(const Real& c,ulong n,const Real& radius) const {
        const Real k(bits,n), x=b.val+alpha.val*(c+k);
        const Real rise=largest(one,(a.val+c+k)/(k+one));
        return radius*exponential(-log_m.val)*rise*power(x,-alpha.val)*
               power(one+alpha.val/x,one-alpha.val);
    }

    // Returns false unless the geometric majorant is contractive.
    bool tail_bound(Real& bound,const Real& c,ulong n,const Real& radius, int order=2) const {
        const Real k(bits,n), r=c+k, ratio=ratio_bound(c,n,radius);
        if(!arb_lt(ratio,one)) return false;
        const Jet top=a+Jet(r), bot=b+scale(alpha,r), zero(Real(bits,0));
        const Real log_t=constant.val+log_gamma(top.val)-log_gamma(bot.val)-
            r*log_m.val-log_gamma(k+one)+k*logarithm(radius);
        if(order==0) {
            bound=exponential(log_t)/(one-ratio);
            return arb_is_finite(bound);
        }
        Envelope e;
        e.gamma_factor(a,zero); e.gamma_factor(b,zero);
        e.gamma_factor(top,Jet(one)); e.gamma_factor(bot,alpha);
        const Real rscale=largest(one,r);
        e.gradient=e.gradient+rscale*max_abs(log_m.g);
        e.hessian=e.hessian+rscale*max_abs(log_m.h);
        const Real majorant=order==1 ? e.gradient : e.gradient+e.gradient*e.gradient+e.hessian;
        bound=exponential(log_t)*majorant*
              Real(bits,24)/pow_ui(one-ratio,5);
        return arb_is_finite(bound);
    }
};

#include "shape_jet_fast.h"
using Columns=std::array<Real,12>;
struct Plan {
    Q rho,u,v,radius,eps;
    int dimension=0,degree_count=0;
    slong bits=0;
    std::vector<Columns> coef;
    std::array<Real,2> tail;
    FastHorner fast;
    const Real& remainder(unsigned j) const { return tail[j>=3 && j<6 ? 1:0]; }
    bool fast_attempted=false;
    bool matches(const Q& r,const Q& x,const Q& y,const Q& q,const Q& tol,
                 int d,int max_terms,slong p) const {
        return dimension==d && bits==p && degree_count<=max_terms &&
            fmpq_equal(rho,r) && fmpq_equal(u,x) && fmpq_equal(v,y) &&
            fmpq_cmp(q,radius)<=0 && fmpq_cmp(eps,tol)<=0;
    }

    // Decide the polynomial lengths first. Misses at the work cap never
    // trigger allocation or summation of all intervening coefficients.
    bool build(const Q& r,const Q& x,const Q& y,const Q& q,const Q& tol,
               int d,slong p,int max_terms,bool& tail_limit) {
        dimension=d; bits=p;
        fmpq_set(rho,r); fmpq_set(u,x); fmpq_set(v,y);
        fmpq_set(radius,q); fmpq_set(eps,tol);
        Shape shape(r,x,y,d,p);
        const Real rad(p,q),target=Real(p,tol)/Real(p,8);
        int n=1;
        if(!fmpq_is_zero(q)) {
            auto fits=[&](int count) {
                return shape.tail_bound(tail[0],shape.half,count,rad) &&
                    arb_lt(tail[0],target) &&
                    shape.tail_bound(tail[1],shape.half+shape.one,count,rad) &&
                    arb_lt(tail[1],target);
            };
            // Even a noncontractive bound at the final index is not a proof
            // of failure at all precisions. Retry if ball uncertainty dominates.
            if(!fits(max_terms)) {
                Real rr=shape.ratio_bound(shape.half+shape.one,max_terms,rad);
                tail_limit=arb_ge(rr,shape.one);
                return false;
            }
            int lower=0, upper=max_terms;
            while(n<upper && !fits(n)) {
                lower=n; n=std::min(upper,n+std::max(1,n/2));
                if(n==upper) break;
            }
            upper=n;
            while(upper-lower>1) {
                int mid=lower+(upper-lower)/2;
                if(fits(mid)) upper=mid; else lower=mid;
            }
            n=upper;
            if(!fits(n)) return false;
        }
        degree_count=n;
        // Avoid unbounded persistent allocations at adversarial resource settings.
        const double estimate=double(n)*12*(sizeof(Real)+double(p)/8+48.);
        if(estimate>192.*1024*1024) return false;
        coef.resize(n);
        Jet top=shape.a+Jet(shape.half);
        Jet lg_top=lgamma_jet(top);
        Real log_factorial(p);
        for(int k=0;k<=n;++k) {
            if((k&63)==0) Rcpp::checkUserInterrupt();
            const Real s=shape.half+Real(p,k);
            Jet exponent=shape.constant+lg_top-lgamma_jet(shape.b+scale(shape.alpha,s))-
                scale(shape.log_m,s);
            exponent.val=exponent.val-log_factorial;
            const Jet term=exp_jet(exponent);
            if(k<n) {
                for(int i=0;i<3;++i) coef[k][i]=term.g[i];
                for(int i=0;i<6;++i) coef[k][6+i]=term.h[i];
            }
            if(k>0) for(int i=0;i<3;++i) coef[k-1][3+i]=term.g[i]*Real(p,k);
            if(k<n) {
                lg_top=lg_top+log_jet(top);
                top.val=top.val+shape.one;
                log_factorial=log_factorial+logarithm(Real(p,k+1));
            }
        }
        return true;
    }

    void prepare_fast() {
        if(fast_attempted) return;
        D endpoint;
        arf_set_fmpq(endpoint,radius,64,ARF_RND_CEIL);
        fast.prepare(*this,arf_get_d(endpoint,ARF_RND_CEIL));
        fast_attempted=true;
    }

    void evaluate(Columns& out,const Real& q,int first,int last) const {
        const Real arg=-q;
        for(int j=first;j<last;++j) {
            out[j]=coef.back()[j];
            for(int k=degree_count-2;k>=0;--k) {
                arb_mul(out[j],out[j],arg,bits);
                arb_add(out[j],out[j],coef[k][j],bits);
            }
            arb_add_error(out[j],tail[j>=3 && j<6 ? 1:0]);
        }
    }
};

inline std::string binary_text(arf_srcptr x) {
    if(arf_is_zero(x)) return "0";
    if(fmpz_cmp_si(ARF_EXPREF(x),mpfr_get_emin())<0 ||
       fmpz_cmp_si(ARF_EXPREF(x),mpfr_get_emax())>0)
        Rcpp::stop("REPRESENTATION_LIMIT: MPFR exponent range excludes the certified payload");
    Z m,e;
    arf_get_fmpz_2exp(m,e,x);
    // The arithmetic backend supports arbitrary exponents, while the MPFR
    // handoff must remain in the portable default MPFR exponent range.
    if(fmpz_cmp_si(e,-100000000)>0 && fmpz_cmp_si(e,100000000)<0) {
        char* digits=fmpz_get_str(nullptr,2,m);
        std::string result(digits);
        flint_free(digits);
        return result+"@"+std::to_string(fmpz_get_si(e));
    }
    Rcpp::stop("RESOURCE_EXHAUSTED: MPFR receipt exponent beyond serialization limit");
}

struct Receipt {
    bool binary64;
    Rcpp::NumericMatrix numbers,bounds;
    Rcpp::CharacterMatrix strings,radii;
    Rcpp::CharacterVector methods;
    Receipt(int n,bool dbl,int columns=12) : binary64(dbl),numbers(dbl?n:0,columns),bounds(dbl?n:0,columns),
        strings(dbl?0:n,columns),radii(dbl?0:n,columns),methods(n) {}

    bool store_arb(int row,int col,arb_srcptr ball,const Q& eps,slong bits) {
        if(!arb_is_finite(ball)) return false;
        if(binary64) {
            I iv;
            arb_get_interval_arf(iv.lo,iv.hi,ball,bits+8);
            double y,b;
            if(!stored_pair(y,b,iv,eps,bits)) {
                // Extreme exponents may exceed the regular midpoint-pair
                // format. Certify zero directly whenever the entire ball
                // fits the requested absolute tolerance after serialization.
                D magnitude,rounded,lower_tol;
                arb_get_abs_ubound_arf(magnitude,ball,bits+8);
                const double radius=arf_get_d(magnitude,ARF_RND_CEIL);
                if(std::isfinite(radius) && radius>=0) {
                    arf_set_d(rounded,radius);
                    arf_set_fmpq(lower_tol,eps,bits+8,ARF_RND_FLOOR);
                    if(arf_cmp(rounded,magnitude)>=0 && arf_cmp(rounded,lower_tol)<=0) {
                        numbers(row,col)=0; bounds(row,col)=radius;
                        return true;
                    }
                }
                // If the entire enclosure lies in a binary64 gap, the two
                // adjacent representable numbers are the best possible payloads.
                const double next=arf_get_d(iv.lo,ARF_RND_CEIL);
                D nearest,gap,upper;
                arf_set_d(nearest,next);
                if(arf_cmp(nearest,iv.hi)>0) {
                    arf_set_fmpq(upper,eps,bits+8,ARF_RND_CEIL);
                    arf_sub(gap,nearest,iv.hi,bits,ARF_RND_FLOOR);
                    bool excluded=arf_cmp(gap,upper)>0;
                    arf_set_d(nearest,arf_get_d(iv.lo,ARF_RND_FLOOR));
                    arf_sub(gap,iv.lo,nearest,bits,ARF_RND_FLOOR);
                    if(excluded && arf_cmp(gap,upper)>0)
                        Rcpp::stop("REPRESENTATION_LIMIT: binary64 rounding alone exceeds eps");
                }
                return false;
            }
            numbers(row,col)=y; bounds(row,col)=b;
        } else {
            A rounded;
            arb_set_round(rounded,ball,bits);
            ball=rounded;
            D rad,tol;
            arf_set_mag(rad,arb_radref(ball));
            arf_set_fmpq(tol,eps,bits+8,ARF_RND_FLOOR);
            if(arf_cmp(rad,tol)>0) return false;
            if(arf_bits(arb_midref(ball))>bits+8 || arf_bits(rad)>bits+8)
                Rcpp::stop("REPRESENTATION_LIMIT: dyadic receipt exceeds output mantissa precision");
            strings(row,col)=binary_text(arb_midref(ball));
            radii(row,col)=binary_text(rad);
        }
        return true;
    }
    bool store(int row,int col,const Real& ball,const Q& eps) {
        return store_arb(row,col,ball,eps,ball.bits);
    }
    Rcpp::List finish(int bits,int terms) const {
        return Rcpp::List::create(Rcpp::_["value"]=binary64 ? SEXP(numbers):SEXP(strings),
            Rcpp::_["abs_error"]=binary64 ? SEXP(bounds):SEXP(radii),
            Rcpp::_["bits"]=bits,Rcpp::_["terms"]=terms,Rcpp::_["method"]=methods);
    }
};

// Accept the package's exact-number grammar and larger pure decimal powers,
// up to the exposed working-precision budget. Exponents smaller than the
// possible work budget produce a resource status before forming a big integer.
inline void tolerance(SEXP value,Q& out,int max_bits) {
    if(plain_vector(value) && XLENGTH(value)==1 && readq(value,0,out)) return;
    if(TYPEOF(value)==STRSXP && XLENGTH(value)==1 && !Rf_isObject(value) &&
       Rf_getAttrib(value,R_DimSymbol)==R_NilValue && STRING_ELT(value,0)!=NA_STRING) {
        std::string s=CHAR(STRING_ELT(value,0));
        if(s.size()>3 && (s.substr(0,3)=="1e-" || s.substr(0,3)=="1E-")) {
            int exponent=0;
            for(std::size_t i=3;i<s.size();++i) {
                if(s[i]<'0' || s[i]>'9') throw InvalidPN("malformed decimal tolerance");
                if(exponent>1000000) Rcpp::stop("RESOURCE_EXHAUSTED: decimal tolerance exponent");
                exponent=10*exponent+s[i]-'0';
            }
            if(exponent>std::max(4096,max_bits))
                Rcpp::stop("RESOURCE_EXHAUSTED: decimal tolerance exponent exceeds work controls");
            Z ten;
            fmpz_set_ui(ten,10); fmpz_one(fmpq_numref(static_cast<fmpq*>(out)));
            fmpz_pow_ui(fmpq_denref(static_cast<fmpq*>(out)),ten,exponent);
            return;
        }
    }
    throw InvalidPN("eps must be a positive exact scalar");
}

inline bool prepare(std::unique_ptr<Plan>& cache,const Q& r,const Q& x,const Q& y,
                    const Q& radius,const Q& tol,int d,slong bits,int max_terms) {
    if(cache && cache->matches(r,x,y,radius,tol,d,max_terms,bits)) return true;
    Q bucket;
    if(!fmpq_is_zero(radius)) {
        D upper;
        arf_set_fmpq(upper,radius,4,ARF_RND_CEIL);
        arf_get_fmpq(bucket,upper);
    }
    for(int pass=0;pass<2;++pass) {
        const Q& end=(pass==0 ? bucket:radius);
        auto plan=std::make_unique<Plan>();
        bool tail_limit=false;
        if(plan->build(r,x,y,end,tol,d,bits,max_terms,tail_limit)) {
            cache=std::move(plan);
            return true;
        }
        if(fmpq_equal(bucket,radius)) break;
    }
    return false;
}

inline bool series_row(Receipt& receipt,int i,Plan& plan,const Q& q,
                       double q_as_double,bool exact_double,const Q& tol,double eps_lower,
                       int first,int last,bool constant_moment) {
    if(receipt.binary64 && exact_double) {
        plan.prepare_fast();
        double value[12],error[12];
        if(plan.fast.eval(q_as_double,eps_lower,value,error,first,last)) {
            for(int j=first;j<last;++j) {
                if(constant_moment && (j<3 || j>=6)) value[j]=error[j]=0;
                receipt.numbers(i,j)=value[j]; receipt.bounds(i,j)=error[j];
            }
            receipt.methods[i]="fast_power_series";
            return true;
        }
    }
    Columns row;
    plan.evaluate(row,Real(plan.bits,q),first,last);
    for(int j=first;j<last;++j) {
        if(constant_moment && (j<3 || j>=6)) arb_zero(row[j]);
        if(!receipt.store(i,j,row[j],tol)) return false;
    }
    receipt.methods[i]="power_series";
    return true;
}

} // namespace sj

#include "mellin_jet.h"

[[maybe_unused]]
SEXP shape_jet_impl(SEXP q,SEXP rho,SEXP u,SEXP v,int d,SEXP eps,
                    bool binary64,int max_bits,int max_terms,int block) {
    if(block<0 || block>3) throw InvalidPN("unknown derivative block");
    if(max_bits<64 || max_bits>1048576 || max_terms<1 || max_terms>1000000)
        throw InvalidPN("max_bits must be in [64,1048576] and max_terms in [1,1000000]");
    Q r,x,y,tol,w,qmax,argument;
    scalar_shape(rho,r,"rho"); scalar_shape(u,x,"u"); scalar_shape(v,y,"v");
    sj::tolerance(eps,tol,max_bits); fmpq_add(w,x,y);
    const bool axis=fmpq_is_zero(w) && fmpq_is_zero(x) && fmpq_is_zero(y);
    if(d<1 || d>max_pnd_dim || fmpq_sgn(r)<0 || fmpq_sgn(x)<0 ||
       fmpq_sgn(y)<0 || (!axis && fmpq_cmp(w,r)>=0) || fmpq_sgn(tol)<=0)
        throw InvalidPN("require 1 <= d <= 64, eps > 0 and admissible (rho,u,v)");
    if((TYPEOF(q)!=REALSXP && TYPEOF(q)!=INTSXP && TYPEOF(q)!=STRSXP) ||
       Rf_isObject(q) || Rf_getAttrib(q,R_DimSymbol)!=R_NilValue || XLENGTH(q)>max_pnd_rows)
        throw InvalidPN("invalid radius vector");
    const int n=static_cast<int>(XLENGTH(q));
    for(int i=0;i<n;++i) {
        if(!readq(q,i,argument) || fmpq_sgn(argument)<0)
            throw InvalidPN("q must consist of finite nonnegative exact numbers");
        if(fmpq_cmp(argument,qmax)>0) fmpq_set(qmax,argument);
    }
    if(axis && (block==0 || block==3) && n && (d!=2 || !fmpq_is_zero(qmax))) {
        if(d==4) {
            for(int i=0;i<n;++i) {
                readq(q,i,argument);
                if(fmpq_is_zero(argument))
                    Rcpp::stop("DERIVATIVE_UNDEFINED: no joint xi Hessian exists on this axis at d=4, q=0; use one of the two gradient functions");
            }
        }
        Rcpp::stop("HESSIAN_UNAVAILABLE: axis Hessian is available at d=2, q=0; use an individual gradient function for this request");
    }
    const int first=block<=1 ? 0:(block==2 ? 3:6);
    const int last=block==0 || block==3 ? 12:(block==1 ? 3:6);
    sj::Receipt receipt(n,binary64);
    if(n==0) return receipt.finish(0,0);
    const bool mean_block=d==2 && (block==1 || block==3);
    auto exact_mean=[&](int i) {
        for(int j=first;j<last;++j) {
            if(binary64) receipt.numbers(i,j)=receipt.bounds(i,j)=0;
            else { receipt.strings(i,j)="0"; receipt.radii(i,j)="0"; }
        }
        receipt.methods[i]="exact_mean";
    };
    if(mean_block && fmpq_is_zero(qmax)) {
        for(int i=0;i<n;++i) exact_mean(i);
        return receipt.finish(64,0);
    }
    D et;
    arf_set_fmpq(et,tol,64,ARF_RND_FLOOR);
    const double eps_lower=arf_get_d(et,ARF_RND_FLOOR);
    const slong initial=std::min<slong>(max_bits,
        std::max<slong>(96,32-arf_abs_bound_lt_2exp_si(et)));
    static thread_local std::unique_ptr<sj::Plan> cached;
    int bad_row=0;
    for(slong bits=initial;;bits=std::min<slong>(2*bits,max_bits)) {
        Rcpp::checkUserInterrupt();
        const bool linked=fmpq_is_zero(x);
        bool full=false;
        if(!linked) {
            if(cached && cached->bits>=bits && cached->bits<=max_bits &&
               cached->matches(r,x,y,qmax,tol,d,max_terms,cached->bits)) bits=cached->bits;
            full=sj::prepare(cached,r,x,y,qmax,tol,d,bits,max_terms);
        }
        int used=0;
        bool ok=true;
        for(int i=0;i<n && ok;++i) {
            if((i&63)==0) Rcpp::checkUserInterrupt();
            readq(q,i,argument);
            bad_row=i+1;
            if(mean_block && fmpq_is_zero(argument)) { exact_mean(i); continue; }
            if(!linked) {
                bool prepared=full || (cached && cached->matches(r,x,y,argument,tol,d,max_terms,bits));
                if(!prepared && !fmpq_equal(argument,qmax))
                    prepared=sj::prepare(cached,r,x,y,argument,tol,d,bits,max_terms);
                if(prepared) {
                    bool exact=TYPEOF(q)!=STRSXP;
                    double dq=0;
                    if(TYPEOF(q)==REALSXP) dq=REAL_ELT(q,i);
                    else if(TYPEOF(q)==INTSXP) dq=INTEGER_ELT(q,i);
                    else {
                        D approx;
                        arf_set_fmpq(approx,argument,64,ARF_RND_NEAR);
                        dq=arf_get_d(approx,ARF_RND_NEAR);
                        if(std::isfinite(dq)) {
                            Q roundtrip;
                            arf_set_d(approx,dq); arf_get_fmpq(roundtrip,approx);
                            exact=fmpq_equal(argument,roundtrip);
                        }
                    }
                    if(sj::series_row(receipt,i,*cached,argument,dq,exact,tol,eps_lower,first,last,
                                      d==2 && fmpq_is_zero(argument))) {
                        used=std::max(used,cached->degree_count);
                        continue;
                    }
                    // A long alternating polynomial may lose hundreds of bits.
                    // Try the independent contour at this precision before
                    // rebuilding that polynomial with a larger mantissa.
                    if(cached->degree_count<128 || fmpq_is_zero(argument)) {
                        ok=false;
                        break;
                    }
                }
            }
            std::array<A,12> row;
            if(axis) {
                axis_gradient_row(row,r,argument,d,bits);
                receipt.methods[i]="axis_gradient";
            } else if(linked) {
                linked_shape_row(row,r,y,argument,d,bits);
                receipt.methods[i]="linked";
            } else {
                int nodes=0;
                ok=!fmpq_is_zero(argument) &&
                    mellin_shape_row(row,r,x,y,argument,d,tol,bits,max_terms,nodes);
                used=std::max(used,nodes);
                receipt.methods[i]="mellin";
            }
            for(int j=first;j<last && ok;++j) {
                if(d==2 && fmpq_is_zero(argument) && (j<3 || j>=6)) arb_zero(row[j]);
                ok=receipt.store_arb(i,j,row[j],tol,bits);
            }
        }
        if(ok) return receipt.finish(bits,used);
        if(bits==max_bits) break;
    }
    Rcpp::stop("RESOURCE_EXHAUSTED: no certified derivative result within work limits at row %d",bad_row);
}
