// Numerical branches adapted from the audited PCM035 v0.1.19-rc.1 seed.
#include <Rcpp.h>
#include <unordered_map>
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Random.h>
#include <R_ext/Utils.h>
// FLINT 3.3 declares GMP adapters only when GMP was included first.
#include <gmp.h>
#include <mpfr.h>
#include <flint/fmpq.h>
#include <flint/arb.h>
#include "radial_bridge.h"
#include <flint/acb.h>
#include <flint/acb_calc.h>
#include <flint/arb_hypgeom.h>
#include <flint/arb_poly.h>
#include <flint/acb_poly.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <condition_variable>
#include <mutex>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <memory>
#include <map>
#include <string>
#include <vector>
#include <stdexcept>
#include <thread>
#include <atomic>

#if defined(__FAST_MATH__) || defined(__ASSOCIATIVE_MATH__) || defined(__RECIPROCAL_MATH__) || defined(__NO_SIGNED_ZEROS__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ != 0)
#error PCM035 requires standard finite and nonfinite floating point semantics
#endif
static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559,
              "IEEE binary64 required");
static_assert(sizeof(int) == 4, "R integer words must be 32 bits");

namespace prabhakar { namespace {
template<class T, void (*Init)(T*), void (*Clear)(T*)>
struct Box {
    T value;
    Box() { Init(&value); }
    ~Box() { Clear(&value); }
    Box(const Box&) = delete;
    Box& operator=(const Box&) = delete;
    T* operator->() { return &value; }
    const T* operator->() const { return &value; }
    operator T*() { return &value; }
    operator const T*() const { return &value; }
};
using A = Box<arb_struct, arb_init, arb_clear>;
using C = Box<acb_struct, acb_init, acb_clear>;
using D = Box<arf_struct, arf_init, arf_clear>;
using Q = Box<fmpq, fmpq_init, fmpq_clear>;
using Z = Box<fmpz, fmpz_init, fmpz_clear>;
using P = Box<arb_poly_struct, arb_poly_init, arb_poly_clear>;
using Clock = std::chrono::steady_clock;
bool small_exp(const D& x) {
    if (!arf_is_finite(x)) return false;
    if (arf_is_zero(x)) return true;
    // For a finite nonzero dyadic, arf_bot is the exponent in the
    // odd-mantissa decomposition. Do not materialize the unused mantissa.
    Z e;
    arf_bot(e, x);
    return fmpz_cmp_si(e, -24000) >= 0 && fmpz_cmp_si(e, 24000) <= 0;
}
bool digits(const std::string& s, std::size_t pos, std::size_t& end) {
    end = pos;
    while (end < s.size() && s[end] >= '0' && s[end] <= '9') ++end;
    return end > pos;
}
bool integer_name(std::string s, Z& z) {
    if (s.empty() || s.size() > 180) return false;
    // A rational component admits exactly one optional sign.
    if (s[0] == '+') {
        s.erase(0,1);
        if (s.empty() || s[0] == '-') return false;
    }
    std::size_t end;
    return digits(s, s[0] == '-' ? 1 : 0, end) && end == s.size() &&
           fmpz_set_str(z, s.c_str(), 10) == 0;
}
bool decimal_name(std::string s, Q& out, bool public_batch=false) {
    const char* space = " \t\r\n";
    const auto first = s.find_first_not_of(space);
    if (first == std::string::npos || s.size() > 392) return false;
    s = s.substr(first, s.find_last_not_of(space) - first + 1);
    const auto slash = s.find('/');
    if (slash != std::string::npos) {
        if (public_batch && (slash>180 || s.size()-slash-1>180))
            Rcpp::stop("RESOURCE_EXHAUSTED: exact rational exceeds component limit");
        Z num, den;
        if (!integer_name(s.substr(0, slash), num) ||
            !integer_name(s.substr(slash+1), den) || fmpz_is_zero(den)) return false;
        fmpq_set_fmpz_frac(out, num, den);
        return true;
    }
    const bool neg = s[0] == '-';
    std::size_t start = (neg || s[0] == '+') ? 1 : 0, end;
    digits(s,start,end);
    std::string whole = s.substr(start,end-start);
    std::string frac;
    if (end < s.size() && s[end] == '.') {
        start = end+1;
        digits(s,start,end);
        frac = s.substr(start,end-start);
    }
    if (whole.empty() && frac.empty()) return false;
    int exponent = 0;
    if (end < s.size() && (s[end]=='e' || s[end]=='E')) {
        start = end+1;
        bool negative_exp = start < s.size() && s[start]=='-';
        if (start < s.size() && (s[start]=='+' || s[start]=='-')) ++start;
        if (!digits(s,start,end)) return false;
        for (auto i=start; i<end; ++i) {
            exponent = 10*exponent + s[i]-'0';
            if (exponent>4096) {
                if (public_batch && end==s.size())
                    Rcpp::stop("RESOURCE_EXHAUSTED: exact decimal exponent exceeds limit");
                return false;
            }
        }
        if (negative_exp) exponent = -exponent;
    }
    if (end != s.size()) return false;
    std::string mantissa = whole+frac;
    start = mantissa.find_first_not_of('0');
    if (start == std::string::npos) { fmpq_zero(out); return true; }
    mantissa.erase(0,start);
    if (mantissa.size()>180) {
        if (public_batch) Rcpp::stop("RESOURCE_EXHAUSTED: exact decimal exceeds digit limit");
        return false;
    }
    if (neg) mantissa.insert(0, "-");
    Z num, den, power;
    if (fmpz_set_str(num,mantissa.c_str(),10)) return false;
    fmpz_one(den);
    fmpz_set_ui(power,10);
    const int shift = exponent - static_cast<int>(frac.size());
    if (shift>0) {
        fmpz_pow_ui(power,power,shift);
        fmpz_mul(num,num,power);
    } else if (shift<0) {
        fmpz_pow_ui(den,power,-shift);
    }
    fmpq_set_fmpz_frac(out,num,den);
    return true;
}
bool readq(SEXP x, R_xlen_t i, Q& q, bool public_batch=false) {
    if (Rf_isObject(x) || Rf_getAttrib(x, R_DimSymbol) != R_NilValue) return false;
    if (XLENGTH(x)==1) i=0;
    switch (TYPEOF(x)) {
    case INTSXP: {
        int v=INTEGER_ELT(x,i);
        if(v==NA_INTEGER) return false;
        fmpq_set_si(q,v,1);
        return true;
    }
    case REALSXP: {
        double v=REAL_ELT(x,i);
        if(!std::isfinite(v)) return false;
        D d;
        arf_set_d(d,v);
        arf_get_fmpq(q,d);
        return true;
    }
    case STRSXP: {
        SEXP v=STRING_ELT(x,i);
        return v!=NA_STRING && LENGTH(v)<=392 && decimal_name(std::string(CHAR(v), LENGTH(v)),q,public_batch);
    }
    default: return false;
    }
}

struct I {
    D lo, hi;
    bool set(const A& x, slong p, bool positive=false) {
        if (!arb_is_finite(x)) return false;
        arb_get_interval_arf(lo,hi,x,p);
        if (positive && arf_sgn(lo)<0) arf_zero(lo);
        return arf_cmp(lo,hi)<=0 && small_exp(lo) && small_exp(hi);
    }
};

struct Pair { D y, b; };
bool even_double(double v) {
    uint64_t bits;
    std::memcpy(&bits,&v,sizeof(bits));
    return !(bits & 1);
}
bool make_pair(Pair& result, const I& iv, const Q& eps, slong p) {
    // Bounds have bounded dyadic exponents. Exact midpoint and errors.
    D mid, dl, du, e1, e2, tol;
    arf_add(mid,iv.lo,iv.hi,ARF_PREC_EXACT,ARF_RND_NEAR);
    arf_mul_2exp_si(mid,mid,-1);
    // Strictly within the normal range, a binary64 candidate is obtained
    // by one 53-bit nearest-even rounding. Retain explicit adjacent doubles
    // near underflow and overflow. The exact errors and readback are checked
    // independently for either candidate.
    if (arf_cmpabs_2exp_si(mid,-1022) >= 0 && arf_cmpabs_2exp_si(mid,1023) < 0) {
        arf_set_round(result.y, mid, 53, ARF_RND_NEAR);
    } else {
        double left=arf_get_d(mid,ARF_RND_FLOOR);
        double right=arf_get_d(mid,ARF_RND_CEIL);
        if(!std::isfinite(left)) left=-std::numeric_limits<double>::max();
        if(!std::isfinite(right)) right=std::numeric_limits<double>::max();
        arf_set_d(dl,left);
        arf_set_d(du,right);
        arf_sub(e1,mid,dl,ARF_PREC_EXACT,ARF_RND_NEAR);
        arf_sub(e2,du,mid,ARF_PREC_EXACT,ARF_RND_NEAR);
        arf_abs(e1,e1);
        arf_abs(e2,e2);
        const int cmp=arf_cmp(e1,e2);
        arf_set(result.y,(cmp<0 || (cmp==0 && even_double(left))) ? dl : du);
    }
    arf_sub(e1,iv.lo,result.y,ARF_PREC_EXACT,ARF_RND_NEAR);
    arf_sub(e2,iv.hi,result.y,ARF_PREC_EXACT,ARF_RND_NEAR);
    arf_abs(e1,e1);
    arf_abs(e2,e2);
    const D& err=arf_cmp(e1,e2)>0 ? e1 : e2;
    const double b=arf_get_d(err,ARF_RND_CEIL);
    if(!std::isfinite(b)) return false;
    arf_set_d(result.b,b);
    arf_set_fmpq(tol,eps,p+8,ARF_RND_FLOOR);
    return small_exp(result.y) && small_exp(result.b) &&
           arf_cmp(err,result.b)<=0 && arf_cmp(result.b,tol)<=0;
}




struct Result {
    double value=0, bound=0, log_value=0, log_bound=0;
};

struct DensityNorm {
    I log_scale, scale;
    Q eps;
};

// Only the fit-private batch creates these slots. Shape, precision and
// rounding-mode are fixed on each slot; x-dependent products are never cached.
struct Fit2RayTerm {
    A reciprocal_gamma, gammak, remainder_factor, broad_factor;
};
struct Fit2RayCache {
    std::array<std::array<std::unique_ptr<Fit2RayTerm>,8>,3> term;
};

struct Input {
    Q a,b,g,x,eps,leps,delta;
    A aa,bb,gg,xx,dd,negg,negd,pi;
    Result result;
    const DensityNorm* density=nullptr;
    bool log=false;
    bool value_required=true;
    Fit2RayCache* fit_ray_cache=nullptr;
    slong shape_bits=0;

    bool prepare_shape() {
        if(fmpq_sgn(a)<=0 || fmpq_cmp_ui(a,1)>0 || fmpq_sgn(g)<=0) return false;
        fmpq_mul(delta,a,g);
        fmpq_sub(delta,b,delta);
        shape_bits=0;
        return fmpq_sgn(delta)>=0;
    }

    void balls(slong p) {
        if(shape_bits!=p) {
            arb_set_fmpq(aa,a,p); arb_set_fmpq(bb,b,p); arb_set_fmpq(gg,g,p);
            arb_set_fmpq(dd,delta,p);
            arb_neg(negg,gg); arb_neg(negd,dd); arb_const_pi(pi,p);
            shape_bits=p;
        }
        arb_set_fmpq(xx,x,p);
    }
};

bool log_interval(I& out, const I& value, slong p) {
    if(arf_sgn(value.lo)<=0) return false;
    A side;
    arb_set_arf(side,value.lo); arb_log(side,side,p);
    if(!arb_is_finite(side)) return false;
    arb_get_lbound_arf(out.lo,side,p+8);
    arb_set_arf(side,value.hi); arb_log(side,side,p);
    if(!arb_is_finite(side)) return false;
    arb_get_ubound_arf(out.hi,side,p+8);
    return small_exp(out.lo) && small_exp(out.hi);
}

bool stored_pair(double& y, double& b, const I& src, const Q& eps, slong p) {
    if(!small_exp(src.lo) || !small_exp(src.hi) || arf_cmp(src.lo,src.hi)>0)
        return false;
    Pair pair;
    if(!make_pair(pair,src,eps,p)) return false;
    y=arf_get_d(pair.y,ARF_RND_NEAR);
    b=arf_get_d(pair.b,ARF_RND_NEAR);
    // Verify the exact binary64 payload, including subnormals.
    D readback;
    arf_set_d(readback,y);
    if(!std::isfinite(y) || !arf_equal(readback,pair.y)) return false;
    arf_set_d(readback,b);
    return std::isfinite(b) && arf_equal(readback,pair.b);
}

bool certify(Input& in, const I& value, const I* log_direct, slong p) {
    I log_from, density_value, density_log;
    const I* log=log_direct;
    if(in.log && !log) {
        if(!log_interval(log_from,value,p)) return false;
        log=&log_from;
    }
    const I* actual=&value;
    const Q* eps=&in.eps;
    if(in.density) {
        const auto& norm=*in.density;
        if(in.value_required) {
            arf_mul(density_value.lo,value.lo,norm.scale.lo,p+8,ARF_RND_FLOOR);
            arf_mul(density_value.hi,value.hi,norm.scale.hi,p+8,ARF_RND_CEIL);
            actual=&density_value;
            eps=&norm.eps;
        }
        if(in.log) {
            arf_add(density_log.lo,log->lo,norm.log_scale.lo,p+8,ARF_RND_FLOOR);
            arf_add(density_log.hi,log->hi,norm.log_scale.hi,p+8,ARF_RND_CEIL);
            log=&density_log;
        }
    }
    return (!in.value_required || stored_pair(in.result.value,in.result.bound,*actual,*eps,p)) &&
           (!in.log || stored_pair(in.result.log_value,in.result.log_bound,*log,in.leps,p));
}

bool from_ball(Input& in, const A& value, slong p) {
    I iv;
    return iv.set(value,p+8,true) && arf_sgn(iv.hi)>0 && certify(in,iv,nullptr,p);
}

bool exp_interval(I& iv, const A& log_value, const I& log_bounds, slong p) {
    // exp(-800) < 2^-1075 from log(2) < 0.7.
    if(arf_cmp_si(log_bounds.hi,-800)<=0) {
        arf_zero(iv.lo);
        arf_one(iv.hi);
        arf_mul_2exp_si(iv.hi,iv.hi,-1075);
        return true;
    }
    A val;
    arb_exp(val,log_value,p);
    return iv.set(val,p+8,true) && arf_sgn(iv.hi)>0;
}

bool near_origin(Input& in, slong p) {
    // Bernstein/Jensen: F >= F(0) exp(-x*D/F(0)) >= F(0)-x*D,
    // D = -F'(0) = gamma / Gamma(beta+alpha), and F <= F(0).
    A mass, arg, slope, lower;
    arb_rgamma(mass,in.bb,p);
    arb_add(arg,in.bb,in.aa,p); arb_rgamma(slope,arg,p);
    arb_mul(slope,slope,in.gg,p); arb_mul(slope,slope,in.xx,p);
    arb_sub(lower,mass,slope,p);
    if(!arb_is_finite(mass) || !arb_is_finite(lower)) return false;
    I iv;
    arb_get_lbound_arf(iv.lo,lower,p+8);
    arb_get_ubound_arf(iv.hi,mass,p+8);
    if(arf_sgn(iv.lo)<0) arf_zero(iv.lo);
    return arf_sgn(iv.hi)>0 && certify(in,iv,nullptr,p);
}

unsigned int short_integer(const Q& x, unsigned int maximum) {
    const auto* raw=static_cast<const fmpq*>(x);
    if(!fmpz_is_one(fmpq_denref(raw)) || fmpq_sgn(x)<=0 || fmpq_cmp_ui(x,maximum)>0)
        return 0;
    return static_cast<unsigned int>(fmpz_get_ui(fmpq_numref(raw)));
}

bool half_moments(Input& in, int p, int w, unsigned int g,
                  bool canceled, bool integrate) {
    A previous,current,next,r,xx,scale,answer;
    arb_mul(xx,in.xx,in.xx,w);
    arb_hypgeom_erfc(r,in.xx,w);
    arb_exp(previous,xx,w);
    arb_mul(previous,previous,r,w);
    arb_sqrt(scale,in.pi,w);
    arb_mul(previous,previous,scale,w);  // I_1
    arb_mul_2exp_si(xx,in.xx,1);
    arb_mul(current,xx,previous,w);
    arb_neg(current,current); arb_add_ui(current,current,2,w);  // I_2
    arb_set(answer,previous);
    if(integrate) {
        arb_div(answer,previous,scale,w); arb_neg(answer,answer);
        arb_add_ui(answer,answer,1,w); arb_div(answer,answer,in.xx,w);
    }
    ulong factorial=1;
    const auto m=canceled ? g+1 : g;
    for(unsigned int k=2;k<=m;++k) {
        factorial*=k-1;
        if(integrate) {
            arb_mul_ui(r,scale,factorial,w); arb_div(r,current,r,w);
            arb_sub(answer,answer,r,w); arb_div(answer,answer,in.xx,w);
        } else {
            arb_set(answer,current);
        }
        if(k<m) {
            arb_mul_ui(next,previous,2*(k-1),w);
            arb_mul(r,xx,current,w); arb_sub(next,next,r,w);
            arb_swap(previous,current); arb_swap(current,next);
        }
    }
    if(!integrate) {
        // On the canceled seam m=g+1 but the denominator uses Gamma(g).
        if(canceled) factorial=2*factorial/g;
        arb_mul_ui(scale,scale,factorial,w); arb_div(answer,answer,scale,w);
    }
    return from_ball(in,answer,p);
}

bool beta_transition_shape(const Input& in) {
    return fmpq_is_one(in.a) && fmpq_cmp_ui(in.g,4)>=0 && fmpq_cmp_ui(in.g,16)<=0 &&
           fmpq_cmp_ui(in.b,160)>=0 && fmpq_cmp_ui(in.b,384)<=0;
}

bool special(Input& in, int p, int w) {
    A val, logval, tmp;
    if(fmpq_is_zero(in.x)) {
        if(!in.value_required) {
            arb_lgamma(logval,in.bb,w);
            arb_neg(logval,logval);
            I li, unused;
            return li.set(logval,p+8) && certify(in,unused,&li,p);
        }
        arb_rgamma(val,in.bb,w);
        return from_ball(in,val,p);
    }
    if(fmpq_is_one(in.a)) {
        if(fmpq_is_zero(in.delta)) {
            if(fmpq_is_one(in.g)) {
                arb_neg(logval,in.xx);
            } else {
                arb_lgamma(logval,in.gg,p);
                arb_neg(logval,logval);
                arb_sub(logval,logval,in.xx,p);
            }
            I iv, li;
            return li.set(logval,p+8) && (!in.value_required || exp_interval(iv,logval,li,p)) &&
                   certify(in,iv,in.log ? &li : nullptr,p);
        }
        if(fmpq_is_one(in.delta) && fmpq_is_one(in.g)) {
            arb_neg(tmp,in.xx); arb_expm1(val,tmp,w); arb_neg(val,val);
            arb_div(val,val,in.xx,w);
            return from_ball(in,val,p);
        }
        if(fmpq_is_one(in.delta) && fmpq_cmp_ui(in.x,16384)<=0) {
            arb_hypgeom_gamma_lower(val,in.gg,in.xx,2,w);
            return from_ball(in,val,p);
        }
        // Avoid expensive generic special-function proposals for huge inputs.
        const bool beta_transition = beta_transition_shape(in) && fmpq_cmp_ui(in.x,4096)<=0;
        if ((fmpq_cmp_ui(in.x,1024)<=0 && fmpq_cmp_ui(in.b,512)<=0) || beta_transition) {
            arb_neg(tmp,in.xx);
            arb_hypgeom_1f1(val,in.gg,in.bb,tmp,1,w);
            return from_ball(in,val,p);
        }
    }
    Q half;
    fmpq_set_si(half,1,2);
    if(fmpq_equal(in.a,half) && fmpq_cmp_ui(in.x,12)<=0 &&
       (fmpq_is_zero(in.delta) || fmpq_equal(in.delta,half) || fmpq_is_one(in.delta))) {
        const auto g=short_integer(in.g,8);
        if(g) {
            if (half_moments(in,p,w,g,
                              fmpq_is_zero(in.delta),fmpq_is_one(in.delta))) return true;
        }
    }
    if(fmpq_equal(in.a,half) &&
       (fmpq_is_zero(in.delta) || fmpq_equal(in.delta,half)) &&
       fmpq_cmp_ui(in.g,128)<=0 && fmpq_cmp_ui(in.x,1024)<=0) {
        A a,b,xx,scale;
        arb_set_ui(b,1); arb_mul_2exp_si(b,b,-1);
        arb_set(a,in.gg);
        const bool canceled=fmpq_is_zero(in.delta);
        if(canceled) arb_add_ui(a,a,1,w);
        arb_mul_2exp_si(a,a,-1);
        arb_mul(xx,in.xx,in.xx,w);
        arb_hypgeom_u(val,a,b,xx,w);
        arb_sqrt(scale,in.pi,w);
        arb_div(val,val,scale,w);
        if(canceled) {
            arb_mul(val,val,in.gg,w);
            arb_mul_2exp_si(val,val,-1);
        }
        return from_ball(in,val,p);
    }
    return false;
}

bool small_alpha(Input& in, int p, int w) {
    // Cauchy disks in alpha, with principal transform factors on Re(1+v)>0.
    // This is the integrated Taylor remainder, not a fitted error bound.
    A budget, bnd, z, c, term, power, factorial, rj, xj, ans;
    arb_set_fmpq(budget,in.eps,w); arb_mul_2exp_si(budget,budget,-4);
    arb_mul_2exp_si(z,in.aa,2); arb_div_ui(z,z,3,w);
    int n=4;
    for(;n<=16;n+=2) {
        arb_pow_ui(bnd,z,n,w);
        arb_fac_ui(c,n/2,w); arb_mul(bnd,bnd,c,w); arb_mul_ui(bnd,bnd,3,w);
        if(arb_le(bnd,budget)) break;
    }
    if(n>16) return false;
    P basis, transformed, beta, rg;
    arb_add_ui(c,in.xx,1,w); arb_poly_set_coeff_arb(basis,0,c);
    arb_set(c,in.xx);
    for(int j=1;j<n;++j) {
        arb_div_ui(c,c,j,w); arb_poly_set_coeff_arb(basis,j,c);
    }
    arb_poly_pow_arb_series(transformed,basis,in.negg,n,w);
    arb_poly_set_coeff_arb(beta,0,in.bb);
    arb_one(c); arb_poly_set_coeff_arb(beta,1,c);
    arb_poly_rgamma_series(rg,beta,n,w);
    arb_zero(ans); arb_one(power); arb_one(factorial);
    for(int j=0;j<n;++j) {
        arb_poly_get_coeff_arb(rj,rg,j); arb_poly_get_coeff_arb(xj,transformed,j);
        arb_mul(term,rj,xj,w); arb_mul(term,term,power,w);
        arb_mul(term,term,factorial,w); arb_add(ans,ans,term,w);
        arb_mul(power,power,in.aa,w); arb_mul_ui(factorial,factorial,j+1,w);
    }
    if(!arb_is_finite(ans)) return false;
    arb_add_error(ans,bnd);
    return from_ball(in,ans,p);
}

bool coarse_mass(Input& in, int p) {
    // For beta>=1, integrate Gamma on [2,3]: F<=Gamma(beta)^-1<2^(6-beta).
    if(in.log || fmpq_cmp_ui(in.b,32)<0) return false;
    Q target; fmpq_set_si(target,1,1); fmpq_div_2exp(target,target,54);
    if(fmpq_cmp(in.eps,target)<0) fmpq_set(target,in.eps);
    I iv;
    arf_zero(iv.lo); arf_set_fmpq(iv.hi,target,p,ARF_RND_FLOOR);
    if(arf_sgn(iv.hi)<=0 || !small_exp(iv.hi)) return false;
    Z m,e;
    arf_get_fmpz_2exp(m,e,iv.hi);
    const auto need=7-fmpz_get_si(e)-static_cast<slong>(fmpz_bits(m));
    if(need>0 && fmpq_cmp_ui(in.b,static_cast<ulong>(need))<0) return false;
    return certify(in,iv,nullptr,p);
}

// Signed Taylor at zero. Any neighboring odd/even partial sums enclose F.
bool taylor(Input& in, int p, int w, int cap) {
    A sum, weight, term, q, g, tol;
    arb_one(weight);
    arb_rgamma(sum,in.bb,w);
    I iv;
    if(!iv.set(sum,p+8,true)) return false;
    arb_set_fmpq(tol,in.eps,w);
    arb_mul_2exp_si(tol,tol,-1);
    // Short exact rational-step recurrence for small denominators.
    unsigned int den=0, num=0;
    if(fmpz_cmp_ui(fmpq_denref(static_cast<fmpq*>(in.a)),4)<=0) {
        den=static_cast<unsigned int>(fmpz_get_ui(fmpq_denref(static_cast<fmpq*>(in.a))));
        num=static_cast<unsigned int>(fmpz_get_ui(fmpq_numref(static_cast<fmpq*>(in.a))));
    }
    std::array<A,4> previous;
    A xq, denom;
    if(den) {arb_pow_ui(xq,in.xx,den,w); arb_set(previous[0],sum);}
    for(int k=1;k<=cap;++k) {
        if(den && static_cast<unsigned int>(k)>=den) {
            const unsigned int j=static_cast<unsigned int>(k)-den;
            arb_add_ui(g,in.gg,j,w); arb_rising_ui(g,g,den,w);
            arb_mul_ui(q,in.aa,j,w); arb_add(q,q,in.bb,w); arb_rising_ui(q,q,num,w);
            ulong fact=1;
            for(unsigned int t=1;t<=den;++t) fact*=j+t;
            arb_mul_ui(denom,q,fact,w);
            arb_mul(term,previous[j%den],xq,w);
            arb_mul(term,term,g,w); arb_div(term,term,denom,w);
        } else {
            arb_add_ui(g,in.gg,k-1,w);
            arb_mul(weight,weight,g,w); arb_mul(weight,weight,in.xx,w);
            arb_div_ui(weight,weight,k,w);
            arb_mul_ui(q,in.aa,k,w); arb_add(q,q,in.bb,w);
            arb_rgamma(term,q,w); arb_mul(term,term,weight,w);
        }
        if(den) arb_set(previous[static_cast<unsigned int>(k)%den],term);
        if(k%2) {
            arb_sub(sum,sum,term,w);
            if(!arb_is_finite(sum)) return false;
            arb_get_lbound_arf(iv.lo,sum,p+8);
            if(arf_sgn(iv.lo)<0) arf_zero(iv.lo);
            if(arb_lt(term,tol) && arf_cmp(iv.lo,iv.hi)<=0 &&
               arf_sgn(iv.hi)>0 && small_exp(iv.lo) && small_exp(iv.hi)) {
                if (certify(in,iv,nullptr,p)) return true;
            }
        } else {
            arb_add(sum,sum,term,w);
            if(!arb_is_finite(sum)) return false;
            arb_get_ubound_arf(iv.hi,sum,p+8);
        }
    }
    return false;
}

// Principal rays +/-2pi/3, radius one, proved finite-x normalized remainder.
bool ray_tail(Input& in, int p, int w) {
    A a,b,coef,h,term,rem,shape,scale,fac,one;
    arb_one(coef); arb_zero(h); arb_one(one);
    arb_pow(scale,in.xx,in.negg,w);
    Q kq, guard;
    fmpq_set_si(guard,3,4);
    const bool broad=fmpq_cmp(in.a,guard)>0;
    for(unsigned int m=1;m<=8;++m) {
        const int level=(w==64 ? 0 : (w==128 ? 1 : 2));
        Fit2RayTerm* reused=nullptr;
        if(in.fit_ray_cache && in.fit_ray_cache->term[level][m-1]) {
            reused=in.fit_ray_cache->term[level][m-1].get();
        }
        // If this is the first radius for this shape and precision, fill
        // each term in exactly the same Arb operation order as the scalar.
        std::unique_ptr<Fit2RayTerm> generated;
        if(in.fit_ray_cache && !reused) generated=std::make_unique<Fit2RayTerm>();
        if(reused) arb_set(term,reused->reciprocal_gamma);
        else {
            arb_mul_ui(a,in.aa,m-1,w);
            arb_sub(a,in.dd,a,w);
            arb_rgamma(term,a,w);
            if(generated) arb_set(generated->reciprocal_gamma,term);
        }
        arb_mul(term,term,coef,w);
        if(m%2) arb_add(h,h,term,w); else arb_sub(h,h,term,w);
        if(reused) arb_set(a,reused->gammak);
        else {
            arb_add_ui(a,in.gg,m-1,w);
            if(generated) arb_set(generated->gammak,a);
        }
        arb_mul(coef,coef,a,w); arb_div_ui(coef,coef,m,w);
        arb_div(coef,coef,in.xx,w);
        // r^(alpha*m-delta) <= r^j, r>=1. Smallest allowed j <= m.
        if(reused) arb_set(rem,reused->remainder_factor);
        else {
            fmpq_mul_ui(kq,in.a,m); fmpq_sub(kq,kq,in.delta);
            unsigned int j=0;
            for(;j<m && fmpq_cmp_ui(kq,j)>0;++j) {}
            ulong jf=1;
            for(unsigned int k=1;k<=j;++k) jf*=k;
            // 2e/3 < 2, 1/pi < 1/3.
            arb_set_ui(rem,(static_cast<ulong>(1)<<(j+1))*jf);
            arb_div_ui(rem,rem,3,w); arb_add_ui(rem,rem,2,w);
            if(generated) arb_set(generated->remainder_factor,rem);
        }
        arb_mul(rem,rem,coef,w);
        if(broad) {
            // 1/c = 2/sqrt(3) < 7/6.
            if(reused) arb_set(a,reused->broad_factor);
            else {
                arb_set_ui(a,7); arb_div_ui(a,a,6,w);
                // Euler transformation of the normalized binomial remainder:
                // (1+z)^(-g) m integral_0^1 t^(m-1) (1+t*z)^(g-1) dt.
                // Here sqrt(3)/2 <= |1+t*z| <= max(1,|1+z|), so the
                // modulus is at most (2/sqrt(3))^max(g,1).
                arb_max(b,in.gg,one,w); arb_pow(a,a,b,w);
                if(generated) arb_set(generated->broad_factor,a);
            }
            arb_mul(rem,rem,a,w);
        }
        if(generated) in.fit_ray_cache->term[level][m-1]=std::move(generated);
        if(!arb_is_finite(rem) || !arb_is_finite(h)) return false;
        arb_set(shape,h); arb_add_error(shape,rem);
        arb_mul(fac,shape,scale,w);
        if (from_ball(in,fac,p)) return true;
    }
    return false;
}

void exp_factor(A& out, const A& a, const A& b, slong w) {
    arb_log(out,a,w); arb_mul(out,out,b,w); arb_exp(out,out,w);
}
void line(A& out, const Input& in, const Q& mu, const Q& a, const Q& q, slong w) {
    Q s0,c2,y;
    fmpq_mul(s0,a,a); fmpq_mul(s0,s0,mu);
    Z ten; fmpz_set_ui(ten,10);
    fmpq_div_fmpz(c2,s0,ten);
    fmpq_div(y,q,c2); fmpq_sub_ui(y,y,1);
    A ss,r,head,term,sl;
    arb_set_fmpq(ss,s0,w);
    arb_pow(r,ss,in.aa,w); arb_add(r,r,in.xx,w);
    exp_factor(head,r,in.negg,w);
    exp_factor(term,ss,in.negd,w); arb_mul(head,head,term,w);
    arb_exp(term,ss,w); arb_mul(head,head,term,w);
    fmpq_mul(s0,mu,a); arb_set_fmpq(term,s0,w);
    arb_mul(head,head,term,w); arb_div(head,head,in.pi,w);
    if(fmpq_sgn(y)>0) {
        arb_set_fmpq(sl,y,w); arb_log1p(term,sl,w);
        arb_set_fmpq(r,q,w); arb_mul(term,term,r,w);
        arb_set_fmpq(r,c2,w); arb_mul(r,r,sl,w);
        arb_sub(term,term,r,w); arb_exp(term,term,w);
        arb_mul(head,head,term,w);
    }
    arb_set(out,head);
}
struct Mesh {
    Q mu,h,dp,dm;
    int n=0, N=0;
    bool fixed=false;
};
struct Node { C power, weight; };
struct PreparedMesh {
    int n, w, count;
    bool fixed;
    std::unique_ptr<Node[]> nodes;
    A scale;
    PreparedMesh(const Mesh& m, int w0) : n(m.n), w(w0), count(m.N+1),
        fixed(m.fixed), nodes(std::make_unique<Node[]>(m.N+1)) {}
};
struct ContourCache {
    Q a,delta;
    std::vector<std::unique_ptr<PreparedMesh>> meshes;
    std::uint64_t hits=0, builds=0;
    void reset_if_shape_changed(const Input& in) {
        if(!fmpq_equal(a,in.a) || !fmpq_equal(delta,in.delta)) {
            meshes.clear();
            fmpq_set(a,in.a); fmpq_set(delta,in.delta);
        }
    }
};

// Per compiled source environment, accessed only on R's main thread.
// At most six immutable mesh enclosures and one exact (alpha, delta) key.
// No F(x), interval for F(x), or x-dependent analytic bound is cached.
ContourCache& mesh_cache() {
    static ContourCache cache;
    return cache;
}

int half_power(const Q& q) {
    const auto* raw=static_cast<const fmpq*>(q);
    if(fmpq_cmp_ui(q,16)>0 || fmpq_sgn(q)<=0) return 0;
    if(fmpz_is_one(fmpq_denref(raw)))
        return 2*static_cast<int>(fmpz_get_ui(fmpq_numref(raw)));
    if(fmpz_equal_ui(fmpq_denref(raw),2))
        return static_cast<int>(fmpz_get_ui(fmpq_numref(raw)));
    return 0;
}

void inverse_half_power(C& out, const C& z, int twice, int w) {
    if(twice%2) {
        acb_rsqrt(out,z,w);
        if(twice>1) acb_pow_ui(out,out,twice,w);
    } else {
        acb_inv(out,z,w);
        if(twice>2) acb_pow_ui(out,out,twice/2,w);
    }
}

bool prepare_mesh(PreparedMesh& plan, const Input& in, const Mesh& m, int w,
                  Clock::time_point deadline) {
    A mu,h,u,re,im,q,qr,ratio,amp,root_mu;
    arb_set_fmpq(mu,m.mu,w); arb_set_fmpq(h,m.h,w); arb_sqrt(root_mu,mu,w);
    arb_mul(plan.scale,h,mu,w); arb_div(plan.scale,plan.scale,in.pi,w);
    // e^{s_j}=e^mu*q^{j^2}*z^j, q=e^{-mu*h^2}, z=e^{2i*mu*h}.
    arb_mul(q,h,h,w); arb_mul(q,q,mu,w); arb_neg(q,q); arb_exp(q,q,w);
    arb_mul(qr,q,q,w); arb_set(ratio,q); arb_exp(amp,mu,w);
    C phase,z,s,jac,factor,root_factor;
    acb_one(phase);
    arb_mul(im,mu,h,w); arb_mul_2exp_si(im,im,1);
    arb_zero(re); acb_set_arb_arb(z,re,im);
    acb_exp(z,z,w);
    const auto* exact=static_cast<const fmpq*>(in.a);
    const auto root=fmpz_is_one(fmpq_numref(exact)) ?
        (fmpz_equal_ui(fmpq_denref(exact),2) ? 1 :
         (fmpz_equal_ui(fmpq_denref(exact),4) ? 2 : 0)) : 0;
    const int twice_delta=half_power(in.delta);
    const bool canceled=fmpq_is_zero(in.delta);
    const auto* dq=static_cast<const fmpq*>(in.delta);
    const int dden=fmpz_equal_ui(fmpq_denref(dq),4) ? 4 :
                  (fmpz_equal_ui(fmpq_denref(dq),8) ? 8 : 0);
    const bool dyadic_delta=root==2 && dden && fmpq_cmp_ui(in.delta,8)<=0;
    const int dnum=dyadic_delta ? static_cast<int>(fmpz_get_ui(fmpq_numref(dq))) : 0;
    const int dwhole=dyadic_delta ? (dnum+dden-1)/dden : 0;
    for(int j=0;j<=m.N;++j) {
        if(j%8==0 && Clock::now()>=deadline) return false;
        Node& node=plan.nodes[j];
        arb_mul_ui(u,h,j,w);
        arb_mul(re,u,u,w); arb_neg(re,re); arb_add_ui(re,re,1,w);
        arb_mul(re,re,mu,w); arb_mul(im,mu,u,w); arb_mul_2exp_si(im,im,1);
        acb_set_arb_arb(s,re,im);
        if(j==0) {
            arb_pow(re,mu,in.aa,w);
            acb_set_arb(node.power,re);
        } else {
            if(!arb_is_positive(im)) return false;
            if(root) {
                arb_mul(im,root_mu,u,w);
                acb_set_arb_arb(node.power,root_mu,im);
                if(root==2) acb_sqrt(node.power,node.power,w);
            } else {
                acb_pow_arb(node.power,s,in.aa,w);
            }
            if(!arb_is_positive(acb_imagref(static_cast<acb_struct*>(node.power)))) return false;
        }
        arb_one(re); acb_set_arb_arb(jac,re,u);
        acb_mul(node.weight,phase,jac,w);
        acb_mul_arb(node.weight,node.weight,amp,w);
        if(!canceled) {
            if(j==0) {
                arb_pow(re,mu,in.negd,w);
                acb_mul_arb(node.weight,node.weight,re,w);
            } else {
                if(twice_delta) {
                    inverse_half_power(factor,s,twice_delta,w);
                } else if(dyadic_delta) {
                    // s^(-delta) = s^(-ceil(delta)) (s^(1/dden))^k.
                    inverse_half_power(factor,s,2*dwhole,w);
                    if(dden==4) acb_set(root_factor,node.power);
                    else acb_sqrt(root_factor,node.power,w);
                    const int k=dwhole*dden-dnum;
                    if(k>1) acb_pow_ui(root_factor,root_factor,k,w);
                    acb_mul(factor,factor,root_factor,w);
                } else {
                    acb_pow_arb(factor,s,in.negd,w);
                }
                acb_mul(node.weight,node.weight,factor,w);
            }
        }
        if(j<m.N) {
            arb_mul(amp,amp,ratio,w); arb_mul(ratio,ratio,qr,w);
            acb_mul(phase,phase,z,w);
        }
    }
    return true;
}
bool contour_error(A& error, const Input& in, const Mesh& m, slong w) {
    if(m.fixed) {
        Q bound,t;
        Z power;
        fmpz_set_ui(power,20);
        fmpz_pow_ui(power,power,(4*m.n)/3);
        fmpq_set_si(bound,1024*m.n,1);
        fmpq_div_fmpz(bound,bound,power);
        fmpz_set_ui(power,20); fmpz_pow_ui(power,power,m.n);
        fmpq_set_si(t,8*m.n,3); fmpq_div_fmpz(t,t,power); fmpq_add(bound,bound,t);
        fmpq_set_si(t,1000,57); fmpq_div_fmpz(t,t,power); fmpq_add(bound,bound,t);
        arb_set_fmpq(error,bound,w);
        return true;
    }
    Q q, ag, a, lambda, edge;
    fmpq_mul(ag,in.a,in.g);
    fmpq_mul_ui(q,in.delta,2); fmpq_sub(q,ag,q);
    fmpq_add_ui(q,q,1); fmpq_div_2exp(q,q,1);
    if(fmpq_sgn(q)<0) fmpq_zero(q);
    Z ten; fmpz_set_ui(ten,10);
    fmpq_mul_ui(lambda,m.mu,9); fmpq_div_fmpz(lambda,lambda,ten);
    A s,k,t,tmp,al,lam;
    arb_set_fmpq(lam,lambda,w);
    arb_div(k,in.pi,lam,w); arb_sqrt(k,k,w);
    fmpq_set_si(a,1,1); fmpq_sub(a,a,m.dp);
    line(al,in,m.mu,a,q,w);
    fmpq_mul_ui(edge,m.dp,2); fmpq_div(edge,edge,m.h);
    arb_set_fmpq(t,edge,w); arb_mul(t,t,in.pi,w); arb_expm1(t,t,w);
    if(!arb_is_positive(t)) return false;
    arb_div(al,al,t,w);
    fmpq_set_si(a,1,1); fmpq_add(a,a,m.dm);
    line(s,in,m.mu,a,q,w);
    fmpq_mul_ui(edge,m.dm,2); fmpq_div(edge,edge,m.h);
    arb_set_fmpq(t,edge,w); arb_mul(t,t,in.pi,w); arb_expm1(t,t,w);
    if(!arb_is_positive(t)) return false;
    arb_div(s,s,t,w); arb_add(al,al,s,w); arb_mul(al,al,k,w);
    fmpq_one(a);
    line(s,in,m.mu,a,q,w);
    fmpq_mul_ui(edge,m.h,m.N);
    arb_set_fmpq(t,edge,w);
    arb_mul(tmp,lam,t,w);
    arb_mul(k,tmp,t,w); arb_neg(k,k); arb_exp(k,k,w);
    if(!arb_is_positive(tmp)) return false;
    arb_div(k,k,tmp,w); arb_mul(k,k,s,w);
    arb_add(error,al,k,w);
    return arb_is_finite(error) && !arb_contains_negative(error);
}

bool contour_sum(A& out, const Input& in, const PreparedMesh& m, int w,
                 Clock::time_point deadline) {
    A term;
    C den,kernel;
    arb_zero(out);
    const int twice_gamma=half_power(in.g);
    for(int j=0;j<m.count;++j) {
        if(j%8==0 && Clock::now()>=deadline) return false;
        const Node& node=m.nodes[j];
        acb_add_arb(den,node.power,in.xx,w);
        if(j==0) {
            auto* d=acb_realref(static_cast<acb_struct*>(den));
            if(!arb_is_positive(d)) return false;
            arb_pow(term,d,in.negg,w);
            arb_mul(out,term,acb_realref(static_cast<const acb_struct*>(node.weight)),w);
        } else {
            if(!arb_is_positive(acb_imagref(static_cast<acb_struct*>(den)))) return false;
            if(twice_gamma) inverse_half_power(kernel,den,twice_gamma,w);
            else acb_pow_arb(kernel,den,in.negg,w);
            acb_mul(kernel,kernel,node.weight,w);
            arb_mul_2exp_si(term,acb_realref(static_cast<acb_struct*>(kernel)),1);
            arb_add(out,out,term,w);
        }
    }
    arb_mul(out,out,m.scale,w);
    return arb_is_finite(out);
}

bool try_mesh(Input& in, int p, int w, const Mesh& m,
              const A& budget, Clock::time_point deadline, ContourCache* cache) {
    A err, result;
    if(!contour_error(err,in,m,w) || !arb_le(err,budget)) return false;
    const PreparedMesh* prepared=nullptr;
    std::unique_ptr<PreparedMesh> local;
    if(cache) {
        for(const auto& saved : cache->meshes) {
            if(saved->w==w && saved->n==m.n && saved->fixed==m.fixed) {
                prepared=saved.get(); break;
            }
        }
    }
    if(prepared) ++cache->hits;
    if(!prepared) {
        local=std::make_unique<PreparedMesh>(m,w);
        if(!prepare_mesh(*local,in,m,w,deadline)) return false;
        if(cache) ++cache->builds;
        prepared=local.get();
        if(cache && cache->meshes.size()<6) cache->meshes.push_back(std::move(local));
    }
    if(!contour_sum(result,in,*prepared,w,deadline)) return false;
    D rad;
    arb_get_ubound_arf(rad,err,p+8);
    if(arf_sgn(rad)<0 || !small_exp(rad)) return false;
    I finite, wide;
    if(!finite.set(result,p+8)) return false;
    arf_sub(wide.lo,finite.lo,rad,p+8,ARF_RND_FLOOR);
    arf_add(wide.hi,finite.hi,rad,p+8,ARF_RND_CEIL);
    if(arf_sgn(wide.lo)<0) arf_zero(wide.lo);
    if(arf_sgn(wide.hi)<=0 || !small_exp(wide.lo) || !small_exp(wide.hi)) return false;
    return certify(in,wide,nullptr,p);
}
bool contour(Input& in, int p, int w, Clock::time_point deadline,
             ContourCache* cache) {
    A budget; arb_set_fmpq(budget,in.eps,w); arb_mul_2exp_si(budget,budget,-2);
    Q lo,hi,cap;
    fmpq_set_si(lo,3,8); fmpq_set_si(hi,5,2);
    fmpq_mul_ui(cap,in.b,2); fmpq_add_ui(cap,cap,3);
    if(fmpq_cmp(in.b,lo)>=0 && fmpq_cmp(in.b,hi)<=0 && fmpq_cmp(in.g,cap)<=0) {
        Mesh m; m.fixed=true;
        fmpq_set_si(m.dp,3,4); fmpq_set_si(m.dm,2,1);
        for(int n : {8,12,16,22,32,48,64,96,128}) {
            if(Clock::now()>=deadline) return false;
            m.n=n; m.N=2*n-1; fmpq_set_si(m.mu,n,1); fmpq_set_si(m.h,1,n);
            if (try_mesh(in,p,w,m,budget,deadline,cache)) return true;
            if(!in.log && n>=22 && w<128) break;
        }
    }
    Mesh m;
    fmpq_set_si(m.dp,3,4); fmpq_set_si(m.dm,5,2);
    for(int n : {28,36,48,64,88,120,160,212,296,400}) {
        if(Clock::now()>=deadline) return false;
        m.n=n; m.N=(3*n+4)/5; fmpq_set_si(m.mu,n,5); fmpq_set_si(m.h,9,2*n);
        if (try_mesh(in,p,w,m,budget,deadline,cache)) return true;
    }
    return false;
}

bool cheap_taylor(const Input& in, int cap) {
    const double x=fmpq_get_d(in.x);
    if(!(x>0 && x<=8)) return false;
    const double a=fmpq_get_d(in.a), b=fmpq_get_d(in.b), g=fmpq_get_d(in.g);
    const double eps=fmpq_get_d(in.eps);
    const double term=std::lgamma(g+cap)-std::lgamma(g)-std::lgamma(cap+1)-
                      std::lgamma(b+a*cap)+cap*std::log(x);
    // Heuristic only. Every returned result still uses the exact CM sandwich.
    return std::isfinite(term) && eps>0 && term<std::log(eps)+2;
}

// For alpha=1, s=gamma, k=beta-s and G~Gamma(s,rate=1),
// E(-z) = z^(-s)/Gamma(k) * E[(1-G/z)_+^(k-1)].
// The odd and even Taylor polynomials of the truncated power give global
// lower and upper bounds when k-1 exceeds the degrees plus one. This guard
// ensures k-1 >= 143. Each partial sum below is its polynomial expectation.
bool beta_transition_tail(Input& in) {
    constexpr slong bits = 192;
    in.balls(bits);
    A base, tmp, ratio, term, sum, odd, envelope, log_value, value;
    arb_log(base,in.xx,bits);
    arb_mul(base,base,in.gg,bits);
    arb_lgamma(tmp,in.dd,bits);
    arb_add(base,base,tmp,bits);
    arb_neg(base,base);
    arb_one(term);
    arb_one(sum);
    for (unsigned int j=1; j<=64; ++j) {
        arb_add_ui(ratio,in.gg,j-1,bits);
        arb_div(ratio,ratio,in.xx,bits);
        arb_sub_ui(tmp,in.dd,j,bits);
        arb_mul(ratio,ratio,tmp,bits);
        arb_div_ui(ratio,ratio,j,bits);
        arb_mul(term,term,ratio,bits);
        if (j % 2) {
            arb_sub(sum,sum,term,bits);
            arb_set(odd,sum);
        } else {
            arb_add(sum,sum,term,bits);
            if (j!=8 && j!=16 && j!=32 && j!=64) continue;
            arb_union(envelope,odd,sum,bits);
            if (!arb_is_positive(envelope)) continue;
            arb_log(log_value,envelope,bits);
            arb_add(log_value,log_value,base,bits);
            I log_range, value_range;
            if (!log_range.set(log_value,bits)) continue;
            if (in.value_required) {
                arb_exp(value,log_value,bits);
                if (!value_range.set(value,bits,true)) continue;
            }
            if (certify(in,value_range,&log_range,bits)) return true;
        }
    }
    return false;
}

#include "large_ray.h"

bool evaluate(Input& in, Clock::time_point deadline, ContourCache* cache) {
    if(fmpq_sgn(in.x)<0 || fmpq_sgn(in.eps)<=0 || (in.log && fmpq_sgn(in.leps)<=0))
        return false;
    const bool gaussian=fmpq_is_one(in.a) && fmpq_is_zero(in.delta);
    const bool x0=fmpq_is_zero(in.x);
    if(coarse_mass(in,128)) return true;
    if (fmpq_cmp_ui(in.x,4096)>0 && beta_transition_shape(in) && beta_transition_tail(in))
        return true;
    if (!gaussian && fmpq_cmp_ui(in.x,1000000000)>0)
        return Clock::now()<deadline && large_ray(in);
    // The remaining native portfolio declines extreme shapes.
    if(fmpq_cmp_ui(in.b,512)>0 || (!x0 && fmpq_cmp_ui(in.g,512)>0)) return false;
    Q near_cut;
    fmpq_set_si(near_cut,1,1048576);
    const bool tiny=!x0 && fmpq_cmp(in.x,near_cut)<=0;
    Q alpha_cut;
    fmpq_set_si(alpha_cut,1,64);
    const bool alpha_series=!x0 && fmpq_cmp(in.a,alpha_cut)<=0;
    const bool series=!x0 && cheap_taylor(in,29);
    for(int work : {64,128,256}) {
        if(Clock::now()>=deadline) return false;
        const int p=std::max(128,work);
        in.balls(work);
        if(tiny && near_origin(in,p)) return true;
        if(x0 || fmpq_is_one(in.a) ||
           (fmpz_equal_ui(fmpq_denref(static_cast<fmpq*>(in.a)),2) &&
            fmpz_is_one(fmpq_numref(static_cast<fmpq*>(in.a))))) {
            if(special(in,p,work)) return true;
        }
        if(x0 || gaussian) continue;
        if(alpha_series && small_alpha(in,p,work)) return true;
        if(fmpq_cmp_ui(in.x,16)>=0 && ray_tail(in,p,work)) return true;
        if(series && taylor(in,p,work,29)) return true;
        if(cache) cache->reset_if_shape_changed(in);
        if(contour(in,p,work,deadline,cache)) return true;
    }
    return false;
}

// The distance is itself enclosed by Arb after re-encoding the actual
// returned double. Rounding its upper endpoint upward certifies the
// reported absolute error, even for subnormal estimates.
class GaussianOutput {
    D tolerance;
    bool log_scale;
public:
    GaussianOutput(const Q& eps, bool log) : log_scale(log) {
        arf_set_fmpq(tolerance, eps, 160, ARF_RND_FLOOR);
    }

    bool store(Result& result, const A& log_value) const {
        constexpr slong bits = 160;
        if (!arb_is_finite(log_value)) return false;
        A value, error;
        if (log_scale) arb_set(value, log_value);
        else {
            if (arf_cmp_si(arb_midref(static_cast<const arb_struct*>(log_value)), -801) < 0) {
                A cutoff;
                arb_set_si(cutoff, -800);
                if (arb_lt(log_value, cutoff)) {
                    // exp(-800) < 2^-1075. Use the least positive double for
                    // the outward error, which must also pass the exact test.
                    D bound;
                    result.value = 0;
                    result.bound = std::numeric_limits<double>::denorm_min();
                    arf_set_d(bound, result.bound);
                    return arf_cmp(bound, tolerance) <= 0;
                }
            }
            arb_exp(value, log_value, bits);
        }
        if (!arb_is_finite(value)) return false;
        const double y = arf_get_d(arb_midref(static_cast<arb_struct*>(value)), ARF_RND_NEAR);
        if (!std::isfinite(y)) return false;
        arb_set_d(error, y);
        arb_sub(error, value, error, bits);
        D upper, reported;
        arb_get_abs_ubound_arf(upper, error, bits);
        const double b = arf_get_d(upper, ARF_RND_CEIL);
        if (!std::isfinite(b)) return false;
        arf_set_d(reported, b);
        if (arf_cmp(reported, tolerance) > 0) return false;
        if (log_scale) { result.log_value = y; result.log_bound = b; }
        else { result.value = y; result.bound = b; }
        return true;
    }
};

#include "batch.h"

struct Protect {
    int n=0;
    SEXP add(SEXP x) { PROTECT(x); ++n; return x; }
    ~Protect() { UNPROTECT(n); }
};

bool plain_vector(SEXP x) {
    const int t=TYPEOF(x);
    return (t==REALSXP || t==INTSXP || t==STRSXP) && XLENGTH(x)>0 &&
           !Rf_isObject(x) && Rf_getAttrib(x,R_DimSymbol)==R_NilValue;
}

bool plain_numeric(SEXP x) {
    const int t=TYPEOF(x);
    return (t==REALSXP || t==INTSXP) && !Rf_isObject(x);
}

bool number(SEXP x, R_xlen_t index, double& out) {
    if(TYPEOF(x)==REALSXP) out=REAL_ELT(x,index);
    else if(TYPEOF(x)==INTSXP) {
        const int v=INTEGER_ELT(x,index);
        if(v==NA_INTEGER) return false;
        out=v;
    } else return false;
    return std::isfinite(out);
}

void exact_double(Q& out, double value) {
    D bits;
    arf_set_d(bits,value);
    arf_get_fmpq(out,bits);
}

enum OutputMode { value_only, value_bounds, log_only, log_bounds };

struct Output {
    SEXP object;
    double* values;
    double* errors = nullptr;
    bool log_scale;

    Output(Protect& guard, R_xlen_t n, OutputMode mode, SEXP labels)
        : log_scale(mode == log_only || mode == log_bounds) {
        SEXP estimates = guard.add(Rf_allocVector(REALSXP, n));
        if (labels != R_NilValue) Rf_setAttrib(estimates, R_NamesSymbol, labels);
        values = REAL(estimates);
        object = estimates;
        if (mode == value_bounds || mode == log_bounds) {
            SEXP bounds = guard.add(Rf_allocVector(REALSXP, n));
            if (labels != R_NilValue) Rf_setAttrib(bounds, R_NamesSymbol, labels);
            errors = REAL(bounds);
            object = guard.add(Rf_allocVector(VECSXP, 2));
            SET_VECTOR_ELT(object, 0, estimates);
            SET_VECTOR_ELT(object, 1, bounds);
            SEXP names = guard.add(Rf_allocVector(STRSXP, 2));
            SET_STRING_ELT(names, 0, Rf_mkChar("value"));
            SET_STRING_ELT(names, 1, Rf_mkChar("abs_error"));
            Rf_setAttrib(object, R_NamesSymbol, names);
        }
    }

    void put(R_xlen_t i, const Result& r) const {
        values[i] = log_scale ? r.log_value : r.value;
        if (errors) errors[i] = log_scale ? r.log_bound : r.bound;
    }
};

OutputMode output_mode(bool log_scale, bool diagnostics) {
    if (log_scale) return diagnostics ? log_bounds : log_only;
    return diagnostics ? value_bounds : value_only;
}

bool at_least(SEXP eps, double bound) {
    double x;
    if(number(eps,0,x)) return x>0 && x>=bound;
    if(TYPEOF(eps)!=STRSXP) return false;
    const SEXP text=STRING_ELT(eps,0);
    if(text==NA_STRING || LENGTH(text)!=5) return false;
    // Exact positive decimal defaults. Their bounds exceed 2^-44.
    return std::memcmp(CHAR(text),"1e-12",5)==0 || std::memcmp(CHAR(text),"1e-13",5)==0;
}

bool short_origin(Result& out, bool& exact, SEXP x, SEXP a, SEXP b, SEXP g, SEXP eps) {
    double xx,aa,bb,gg;
    if(!number(x,0,xx) || xx<0 || xx>0x1p-49 ||
       !number(a,0,aa) || aa<=0 || aa>1 ||
       !number(b,0,bb) || bb<1 || bb>5 ||
       !number(g,0,gg) || gg<=0 || gg>bb) return false;
    const int beta=static_cast<int>(bb);
    if(beta!=bb) return false;
    // gamma <= beta and alpha <= 1 prove CM without a rounded product.
    // For beta=4 or 5, the exact origin is 1/6 or 1/24.
    // The errors of the shown downward values are 2^-55/3 and 2^-57/3.
    static constexpr double values[]={1,1,0.5,0x1.5555555555555p-3,0x1.5555555555555p-5};
    static constexpr double errors[]={0,0,0,0x1p-56,0x1p-58};
    exact=xx==0;
    out.value=values[beta-1];
    // Gamma(t)>1/3 for t>0, by integrating on [0,1] if t<=1,
    // otherwise on [1,infinity). Thus -F'(0)<3*gamma<=15.
    // For 0<x<=2^-49, 15*x + the table error is below 2^-44.
    out.bound=exact ? errors[beta-1] : 0x1p-44;
    return at_least(eps,out.bound);
}

void materialize(SEXP x) {
    // Resolve ALTREP storage before allocating C++ numerical objects.
    if(ALTREP(x)) (void) DATAPTR_RO(x);
}

bool unadorned(SEXP x) {
#ifdef NO_ATTRIB
    return NO_ATTRIB(x);
#else
    return !Rf_isObject(x) && Rf_getAttrib(x,R_DimSymbol)==R_NilValue &&
           Rf_getAttrib(x,R_NamesSymbol)==R_NilValue;
#endif
}

bool fast_numeric(SEXP x) {
    return (TYPEOF(x)==REALSXP || TYPEOF(x)==INTSXP) && XLENGTH(x)==1 && unadorned(x);
}

void default_eps(Q& out);

SEXP kernel(SEXP x, SEXP alpha, SEXP beta, SEXP gamma, SEXP eps, SEXP leps,
            OutputMode mask) {
    Result short_result;
    bool exact=false;
    double coordinate;
    if(leps==R_NilValue && mask==value_only && fast_numeric(x) && number(x,0,coordinate) &&
       coordinate>=0 && coordinate<=0x1p-49 &&
       fast_numeric(alpha) && fast_numeric(beta) && fast_numeric(gamma) &&
       (TYPEOF(eps)==STRSXP || TYPEOF(eps)==REALSXP || TYPEOF(eps)==INTSXP) &&
       XLENGTH(eps)==1 && unadorned(eps) &&
       short_origin(short_result,exact,x,alpha,beta,gamma,eps)) {
        return Rf_ScalarReal(short_result.value);
    }
    const bool joint=leps!=R_NilValue;
    const std::array<SEXP,6> args{{alpha,beta,gamma,x,eps,leps}};
    const int argc=leps==R_NilValue ? 5 : 6;
    R_xlen_t n=1;
    for(int j=0;j<argc;++j) {
        if(!plain_vector(args[j])) return R_NilValue;
        n=std::max(n,XLENGTH(args[j]));
    }
    if(n>1000000) return R_NilValue;
    for(int j=0;j<argc;++j) {
        if(XLENGTH(args[j])!=1 && XLENGTH(args[j])!=n) return R_NilValue;
        materialize(args[j]);
    }
    SEXP labels=XLENGTH(x)==n ? Rf_getAttrib(x,R_NamesSymbol) : R_NilValue;
    if(n==1 && !joint && short_origin(short_result,exact,x,alpha,beta,gamma,eps)) {
        Protect guard;
        Output out(guard,1,mask,labels);
        out.put(0,short_result);
        return out.object;
    }
    Protect guard;
    Output out(guard,n,mask,labels);
    Input in;
    in.log=joint;
    in.value_required=!joint;
    if(joint && leps==R_NilValue && !decimal_name("1e-12",in.leps)) return R_NilValue;
    const std::array<Q*,6> values{{&in.a,&in.b,&in.g,&in.x,&in.eps,&in.leps}};
    for(int j=0;j<argc;++j) {
        if(XLENGTH(args[j])!=1) continue;
        if(j>=4 && TYPEOF(args[j])==STRSXP &&
           STRING_ELT(args[j],0)!=NA_STRING && LENGTH(STRING_ELT(args[j],0))==5 &&
           std::memcmp(CHAR(STRING_ELT(args[j],0)),"1e-12",5)==0) {
            default_eps(*values[j]);
        } else if(!readq(args[j],0,*values[j])) return R_NilValue;
    }
    if(mask==log_only && XLENGTH(eps)==1 && fmpq_sgn(in.eps)<=0) return R_NilValue;
    const bool fixed=XLENGTH(alpha)==1 && XLENGTH(beta)==1 && XLENGTH(gamma)==1;
    if(fixed && !in.prepare_shape()) return R_NilValue;
    const auto deadline=Clock::now()+std::chrono::seconds(2);
    auto& cache=mesh_cache();
    const bool gaussian = fixed && fmpq_is_one(in.a) && fmpq_is_zero(in.delta);
    const bool fixed_tol = XLENGTH(eps) == 1 && (!joint || XLENGTH(leps) == 1);
    if (gaussian && fixed_tol && fmpq_sgn(in.eps) > 0 &&
        (!joint || fmpq_sgn(in.leps) > 0)) {
        GaussianOutput proof(joint ? in.leps : in.eps, joint);
        A offset, argument, log_value;
        if (!fmpq_is_one(in.g)) {
            arb_set_fmpq(offset, in.g, 160);
            arb_lgamma(offset, offset, 160);
        }
        for (R_xlen_t i = 0; i < n; ++i) {
            double xx;
            if (TYPEOF(x) != STRSXP) {
                if (!number(x, XLENGTH(x) == 1 ? 0 : i, xx) || xx < 0) return R_NilValue;
                arb_set_d(argument, xx);
            } else {
                if (!readq(x, i, in.x) || fmpq_sgn(in.x) < 0) return R_NilValue;
                arb_set_fmpq(argument, in.x, 160);
            }
            arb_neg(log_value, argument);
            arb_sub(log_value, log_value, offset, 160);
            if (!proof.store(in.result, log_value)) return R_NilValue;
            out.put(i, in.result);
            if ((i & 1023) == 0 && Clock::now() >= deadline) return R_NilValue;
        }
        return out.object;
    }
    BatchTaylor* batch = fixed && !gaussian ? shape_series(in, n) : nullptr;
    RadiusCache previous;
    const bool repeated = n >= 16 && fixed && fixed_tol && !gaussian;
    for(R_xlen_t i=0;i<n;++i) {
        if(Clock::now()>=deadline) return R_NilValue;
        for(int j=0;j<argc;++j)
            if(XLENGTH(args[j])!=1 && !readq(args[j],i,*values[j])) return R_NilValue;
        if((!fixed && !in.prepare_shape()) || fmpq_sgn(in.eps)<=0) return R_NilValue;
        if(mask==log_only) {
            // Keep a benign internal scheduling target for this mode.
            default_eps(in.eps);
        }
        if (!(repeated && previous.lookup(in))) {
            if (!(batch && batch->evaluate_row(in)) &&
                !evaluate(in,deadline,&cache)) return R_NilValue;
            if (repeated) previous.remember(in);
        }
        out.put(i,in.result);
    }
    if(Clock::now()>=deadline) return R_NilValue;
    return out.object;
}

bool matrix_dims(SEXP x, int& rows, int& cols) {
    const SEXP dim=Rf_getAttrib(x,R_DimSymbol);
    if(TYPEOF(dim)!=INTSXP || XLENGTH(dim)!=2) return false;
    rows=INTEGER_ELT(dim,0);
    cols=INTEGER_ELT(dim,1);
    return rows>0 && cols>0 && static_cast<R_xlen_t>(rows)*cols==XLENGTH(x);
}

void default_eps(Q& out) {
    // Do not use a wide C long literal on 64-bit Windows (LLP64).
    static const Q* const eps=[] {
        static Q value;
        decimal_name("1e-12",value);
        return &value;
    }();
    fmpq_set(out,*eps);
}

struct DensityNormCache {
    Q a,b,g,half,det;
    I log,scale;
    A normalizer;
    slong bits=0;
    bool gaussian=false;
};

bool density_norm(DensityNorm& norm, A& log_scale, Input& in, const Q& half,
                  const Q& det, bool gaussian, slong p) {
    static DensityNormCache cache;
    const bool match=cache.bits==p && cache.gaussian==gaussian &&
                     fmpq_equal(cache.half,half) && fmpq_equal(cache.det,det) &&
                     (gaussian || (fmpq_equal(cache.a,in.a) && fmpq_equal(cache.b,in.b) &&
                                   fmpq_equal(cache.g,in.g)));
    if(match) {
        arf_set(norm.log_scale.lo,cache.log.lo);
        arf_set(norm.log_scale.hi,cache.log.hi);
        arf_set(norm.scale.lo,cache.scale.lo);
        arf_set(norm.scale.hi,cache.scale.hi);
        arb_set(log_scale,cache.normalizer);
    } else {
        A t,v,d;
        arb_const_pi(t,p); arb_mul_2exp_si(t,t,1); arb_log(t,t,p);
        arb_set_fmpq(v,half,p); arb_mul(log_scale,t,v,p); arb_neg(log_scale,log_scale);
        arb_set_fmpq(d,det,p); arb_log(d,d,p); arb_mul_2exp_si(d,d,-1);
        arb_sub(log_scale,log_scale,d,p);
        if(!gaussian) {
            Q q;
            arb_set_fmpq(t,in.g,p); arb_lgamma(t,t,p); arb_add(log_scale,log_scale,t,p);
            fmpq_mul(q,in.a,half); fmpq_sub(q,in.b,q);
            arb_set_fmpq(t,q,p); arb_lgamma(t,t,p); arb_add(log_scale,log_scale,t,p);
            fmpq_sub(q,in.g,half);
            arb_set_fmpq(t,q,p); arb_lgamma(t,t,p); arb_sub(log_scale,log_scale,t,p);
        }
        if(!norm.log_scale.set(log_scale,p+8)) return false;
        if(!gaussian) {
            arb_exp(t,log_scale,p);
            if(!norm.scale.set(t,p+8,true) || arf_sgn(norm.scale.hi)<=0) return false;
        }
        fmpq_set(cache.a,in.a); fmpq_set(cache.b,in.b); fmpq_set(cache.g,in.g);
        fmpq_set(cache.half,half); fmpq_set(cache.det,det);
        arf_set(cache.log.lo,norm.log_scale.lo); arf_set(cache.log.hi,norm.log_scale.hi);
        arf_set(cache.scale.lo,norm.scale.lo); arf_set(cache.scale.hi,norm.scale.hi);
        arb_set(cache.normalizer,log_scale);
        cache.gaussian=gaussian;
        cache.bits=p;
    }
    if(gaussian) return true;
    // This tighter request is a scheduling target for the kernel only.
    // The final product is independently tested against norm.eps.
    Q upper;
    arf_get_fmpq(upper,norm.scale.hi);
    fmpq_mul_ui(upper,upper,4);
    fmpq_div(in.eps,norm.eps,upper);
    in.density=&norm;
    return true;
}

bool stored_density_log(Input& in, const DensityNorm& norm, const A& log_f, slong p) {
    I li,iv;
    return li.set(log_f,p+8) &&
           (!in.value_required || (exp_interval(iv,log_f,li,p) &&
            stored_pair(in.result.value,in.result.bound,iv,norm.eps,p))) &&
           (!in.log || stored_pair(in.result.log_value,in.result.log_bound,li,in.leps,p));
}

bool density_direct(Input& in, const DensityNorm& norm, const A& normalizer,
                    bool gaussian, slong p) {
    A radial, log_f;
    if(gaussian) arb_set_fmpq(radial,in.x,p);
    else {
        arb_set_fmpq(radial,in.b,p);
        arb_lgamma(radial,radial,p);
    }
    arb_sub(log_f,normalizer,radial,p);
    return stored_density_log(in,norm,log_f,p);
}

#include "batch_limits.h"
#include "model.h"
#include "density_tail.h"
#include "unified_density.h"
#include "sampler.h"
#include "linked_jet.h"
#include "shape_jet.h"
#include "radial_fused.h"
#include "nll_joint.h"

}} // namespace prabhakar

// [[Rcpp::export(rng = false)]]
SEXP native_kernel(SEXP x, SEXP alpha, SEXP beta, SEXP gamma, SEXP tol,
                   bool log, bool diagnostics) {
    return prabhakar::kernel(x, alpha, beta, gamma, tol, log ? tol : R_NilValue,
                             prabhakar::output_mode(log, diagnostics));
}

// The public call object is supplied explicitly, without inspecting the R
// call stack in native code. Defer forwarding through ... to match.call()
// in R so a partial name cannot disappear during argument matching.
// [[Rcpp::export(rng = false)]]
SEXP native_cm(SEXP call, SEXP x, SEXP alpha, SEXP beta, SEXP gamma,
               SEXP tol, SEXP log, SEXP diagnostics, SEXP precision, SEXP control) {
    if (TYPEOF(call) != LANGSXP || control != R_NilValue) return R_NilValue;
    for (SEXP node = CDR(call); node != R_NilValue; node = CDR(node)) {
        if (CAR(node) == R_DotsSymbol || CAR(node) == R_MissingArg) return R_NilValue;
        SEXP tag = TAG(node);
        if (tag == R_NilValue) continue;
        // Only pre-dots formals admit partial matching. The R caller rejects
        // nonempty dots, so every remaining tag must match a documented name.
        const char* key = CHAR(PRINTNAME(tag));
        if (std::strcmp(key, "x") && std::strcmp(key, "alpha") &&
            std::strcmp(key, "beta") && std::strcmp(key, "gamma") &&
            std::strcmp(key, "tol") && std::strcmp(key, "log") &&
            std::strcmp(key, "diagnostics") && std::strcmp(key, "precision") &&
            std::strcmp(key, "control")) return R_NilValue;
    }
    auto flag = [](SEXP v) {
        return TYPEOF(v) == LGLSXP && XLENGTH(v) == 1 && !Rf_isObject(v) &&
               Rf_getAttrib(v, R_DimSymbol) == R_NilValue && LOGICAL_ELT(v, 0) != NA_LOGICAL;
    };
    if (!flag(log) || !flag(diagnostics) ||
        TYPEOF(precision) != STRSXP || XLENGTH(precision) != 1 || Rf_isObject(precision) ||
        Rf_getAttrib(precision, R_DimSymbol) != R_NilValue ||
        STRING_ELT(precision, 0) == NA_STRING ||
        std::strcmp(CHAR(STRING_ELT(precision, 0)), "double")) return R_NilValue;
    // kernel() checks each input and the exact tolerance. No estimate is
    // returned on refusal. The public R path then applies full diagnostics,
    // resource controls or portable evaluation as appropriate.
    return native_kernel(x, alpha, beta, gamma, tol, LOGICAL_ELT(log, 0), LOGICAL_ELT(diagnostics, 0));
}

// [[Rcpp::export(rng = false)]]
SEXP native_unified_density(SEXP x, SEXP location, SEXP scatter, SEXP a, SEXP alpha,
                            SEXP b, SEXP weight, SEXP tol, bool log, bool diagnostics) {
    return prabhakar::unified_density_impl(x,location,scatter,a,alpha,b,weight,tol,log,diagnostics);
}

// [[Rcpp::export(rng = false)]]
SEXP native_density(SEXP x, SEXP alpha, SEXP beta, SEXP gamma, SEXP location,
                    SEXP scatter, SEXP tol, bool log, bool diagnostics) {
    if (tol == R_NilValue) return R_NilValue;
    try {
        return prabhakar::density_impl(x, alpha, beta, gamma, location, scatter,
                                       tol, log ? tol : R_NilValue,
                                       prabhakar::output_mode(log, diagnostics));
    } catch (const prabhakar::InvalidPN&) {
        return R_NilValue;
    }
}

// [[Rcpp::export(rng = false)]]
SEXP native_sample(SEXP n, SEXP dimension, SEXP location, SEXP scatter,
                   SEXP alpha, SEXP beta, SEXP gamma) {
    return prabhakar::pnd_random(n, dimension, location, scatter, alpha, beta, gamma);
}

// [[Rcpp::export(rng = false)]]
SEXP native_unified_sample(SEXP n, SEXP dimension, SEXP location, SEXP scatter,
                           SEXP family, SEXP a, SEXP alpha, SEXP delta, SEXP weight) {
    return prabhakar::pnd_unified_random(n,dimension,location,scatter,family,a,alpha,delta,weight);
}

void pnd9013::reset_radial_plan() noexcept {
    prabhakar::fused9013::cached.reset();
    prabhakar::fused9013::elementary_plan.reset();
}

bool pnd9013::radial(arb_ptr out,arb_srcptr rho,arb_srcptr u,arb_srcptr v,
                     arb_srcptr q,int d,int stratum,int order,slong bits,
                     int max_terms,int& work,const char*& method,bool region) {
    return prabhakar::fused9013::evaluate(out,rho,u,v,q,d,stratum,order,bits,max_terms,work,method,false,region);
}

// [[Rcpp::export(rng = false)]]
Rcpp::List prabhakar_nll_joint_cpp(Rcpp::List spec) {
    return prabhakar::nj::dispatch(spec);
}

#include "prepare.h"

// [[Rcpp::export(rng = false)]]
SEXP native_prepare(SEXP mu, SEXP sigma, bool draw, std::string id, SEXP shape) {
    // Internal fit lifecycle. A nested call may reset or disable reuse
    // but can never supply a factor or change the exact predicate.
    if (mu==R_NilValue && sigma==R_NilValue && shape==R_NilValue && !draw &&
        (id=="fit_enter" || id=="fit_leave")) {
        auto& slot=prabhakar::fit_slot;
        const double hits=slot.hits, misses=slot.misses;
        slot=prabhakar::FitFactor();
        slot.enabled=id=="fit_enter";
        if (slot.enabled) return R_NilValue;
        return Rcpp::NumericVector::create(Rcpp::Named("hits")=hits,Rcpp::Named("misses")=misses);
    }
    const int d=prabhakar::model_dimension(mu,sigma,0);
    if (d<1 || mu==R_NilValue || sigma==R_NilValue)
        throw prabhakar::InvalidPN("Missing geometry");
    // The full R model needs the determinant of the represented
    // matrix. Reuse the density engine's exact LDL in a single pass.
    if (id=="determinant" && !draw && shape==R_NilValue) {
        try {
            prabhakar::Geometry g(d,mu,sigma);
            return Rcpp::wrap(prabhakar::fraction_text(g.determinant));
        } catch (const prabhakar::InvalidPN&) { return R_NilValue; }
    }
    if (!prabhakar::compact_geometry(d,mu,sigma,draw)) return R_NilValue;
    if(id=="parsed") return Rcpp::List::create();
    return prabhakar::active_law(id,shape);
}

// [[Rcpp::export(rng = false)]]
SEXP native_direct(SEXP model, bool draw) {
    try { return prabhakar::direct_law(model,draw); }
    catch (const prabhakar::InvalidPN&) { return R_NilValue; }
}

#include "moments.h"

// [[Rcpp::export(rng = false)]]
SEXP native_moments(Rcpp::List spec) {
    return prabhakar::moments::evaluate(spec);
}

#include "rad_density.h"
#include "rad_draw.h"

// [[Rcpp::export(rng = false)]]
SEXP native_rad_density(Rcpp::List spec) {
    return prabhakar::rad_density::evaluate(spec);
}

// [[Rcpp::export(rng = false)]]
SEXP native_rad_draw(Rcpp::List spec) {
    return prabhakar::rad_draw::evaluate(spec);
}

#include "pq_fourier.h"
#include "rad_prob.h"

// [[Rcpp::export(rng = false)]]
SEXP native_rad_prob(Rcpp::List spec) {
    return prabhakar::rad_prob::evaluate(spec);
}

#include "geometry.h"

// [[Rcpp::export(rng = false)]]
SEXP native_geometry(Rcpp::List spec) {
    return prabhakar::geometry::dispatch(spec);
}

#include "posterior.h"

// [[Rcpp::export(rng = false)]]
SEXP native_posterior(Rcpp::List spec) {
    return prabhakar::posterior::evaluate(spec);
}
