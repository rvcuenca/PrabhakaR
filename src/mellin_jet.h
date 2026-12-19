// Certified trapezoidal Mellin inversion. Included after namespace sj.
#ifndef PRABHAKAR_MELLIN_JET_H
#define PRABHAKAR_MELLIN_JET_H
namespace mj {
using sj::Real;
using sj::Jet;
using sj::Shape;
using sj::absolute;
using sj::largest;
using sj::max_abs;
using sj::logarithm;
using sj::exponential;
using sj::log_gamma;
using sj::pow_ui;

struct Complex : C {
    slong bits;
    explicit Complex(slong p) : bits(p) {}
    explicit Complex(const Real& r) : bits(r.bits) { acb_set_arb(*this,r); }
    Complex(const Real& re,const Real& im) : bits(std::max(re.bits,im.bits)) {
        acb_set_arb_arb(*this,re,im);
    }
    Complex(const Complex& z) : C(),bits(z.bits) { acb_set(*this,z); }
    Complex(Complex&& z) noexcept : bits(z.bits) { acb_swap(*this,z); }
    Complex& operator=(const Complex& z) { bits=z.bits; acb_set(*this,z); return *this; }
    Complex& operator=(Complex&& z) noexcept { bits=z.bits; acb_swap(*this,z); return *this; }
};
inline Complex operator+(const Complex& x,const Complex& y) {
    Complex z(std::max(x.bits,y.bits)); acb_add(z,x,y,z.bits); return z;
}
inline Complex operator-(const Complex& x,const Complex& y) {
    Complex z(std::max(x.bits,y.bits)); acb_sub(z,x,y,z.bits); return z;
}
inline Complex operator*(const Complex& x,const Complex& y) {
    Complex z(std::max(x.bits,y.bits)); acb_mul(z,x,y,z.bits); return z;
}
inline Complex operator*(const Complex& x,const Real& y) {
    Complex z(std::max(x.bits,y.bits)); acb_mul_arb(z,x,y,z.bits); return z;
}
inline Real re(const Complex& x) {
    Real r(x.bits); arb_set(r,acb_realref(x)); return r;
}
using CP = Box<acb_poly_struct,acb_poly_init,acb_poly_clear>;
struct GammaLog {
    Complex value,psi,tri;
    explicit GammaLog(const Complex& x) : value(x.bits),psi(x.bits),tri(x.bits) {
        CP a,b;
        acb_poly_set_coeff_acb(a,0,x); acb_poly_set_coeff_si(a,1,1);
        acb_poly_lgamma_series(b,a,3,x.bits);
        acb_poly_get_coeff_acb(value,b,0); acb_poly_get_coeff_acb(psi,b,1);
        acb_poly_get_coeff_acb(tri,b,2); acb_mul_2exp_si(tri,tri,1);
    }
};

// Integral from t to infinity of (1+y)^5 exp(-lambda*y) dy.
inline Real envelope_integral(const Real& t,const Real& lambda) {
    const Real one(t.bits,1), inv=one/lambda;
    Real tail=inv;
    for(int k=1;k<=5;++k)
        tail=(pow_ui(one+t,k)+Real(t.bits,k)*tail)*inv;
    return tail*exponential(-lambda*t);
}

struct Rule {
    Shape sh;
    Real q,logq,pi,lambda,sigma,width;
    bool fused;
    int order;
    Rule(const Q& r,const Q& u,const Q& v,const Q& x,int d,slong bits)
        : Rule(Real(bits,r),Real(bits,u),Real(bits,v),Real(bits,x),d,bits,false) {}
    Rule(const Real& r,const Real& u,const Real& v,const Real& x,int d,slong bits,bool all,int requested_order=2)
        : sh(r,u,v,d,bits),q(x),logq(logarithm(q)),pi(bits),lambda(bits),
          sigma(bits),width(bits),fused(all),order(requested_order) {
        Real offset(bits);
        arb_min(offset,sh.a.val,sh.one,bits);
        // The contour is held fixed when forming the derivatives.
        sigma=(sh.half+offset)/Real(bits,2);
        if(fused) arb_get_mid_arb(sigma,sigma);
        width=Real(bits,7)*sigma/Real(bits,8);
        arb_const_pi(pi,bits);
        lambda=pi*(Real(bits,2)/Real(bits,3)-sh.alpha.val/Real(bits,2));
    }

    // Simultaneously majorize each differentiated complex integrand on
    // the vertical line Re(s)=sigma_line, including the shifted F1 integrand.
    Real coefficient(const Real& sigma_line) const {
        const slong bits=sh.bits;
        const Real one(bits,1),zero(bits),z0=sh.half-sigma_line;
        const Jet A0=sh.a+Jet(z0), B0=sh.b+sj::scale(sh.alpha,z0);
        if(!arb_is_positive(sigma_line) || !arb_is_positive(A0.val) || !arb_is_positive(B0.val)) {
            Real invalid(bits); arb_indeterminate(invalid); return invalid;
        }
        const Real widthz=largest(one,absolute(z0));
        Real G=max_abs(sh.constant.g)+widthz*max_abs(sh.log_m.g);
        Real B=max_abs(sh.constant.h)+widthz*max_abs(sh.log_m.h);
        auto add_gamma=[&](const Jet& x,const Jet& slope) {
            const Real inv=one/x.val,tri=inv+inv*inv;
            const Real psi=largest(one+inv+x.val,absolute(slope.val)*tri);
            const Real v=largest(max_abs(x.g),max_abs(slope.g));
            const Real w=largest(max_abs(x.h),max_abs(slope.h));
            G=G+psi*v;
            B=B+tri*v*v+psi*w;
        };
        add_gamma(A0,Jet(one)); add_gamma(B0,sh.alpha);
        // Gamma rotation at pi/3. The reciprocal gamma contributes at most
        // (1+alpha*t/B0) exp(pi*alpha*t/2) / Gamma(B0).
        const Real logK=sh.constant.val-sigma_line*logq-z0*sh.log_m.val+
            (sigma_line+A0.val)*logarithm(Real(bits,2))+
            log_gamma(sigma_line)+log_gamma(A0.val)-log_gamma(B0.val);
        const Real K=exponential(logK)*largest(one,sh.alpha.val/B0.val);
        const Real first=largest(G,G*largest(one,sigma_line)/q);
        const Real Cmax=order==0 ? zero : (order==1 ? first : largest(first,G*G+B));
        if(!fused) return K*Cmax;
        const Real smax=largest(one,sigma_line);
        return K*largest(Cmax,largest(one,largest(smax/q,
                            smax*largest(one,sigma_line+one)/(q*q))));
    }

    template<std::size_t N> bool node(std::array<Real,N>& acc,const Real& t,bool at_zero) const {
        const slong bits=sh.bits;
        const Complex s(sigma,t),z(sh.half-sigma,-t);
        const GammaLog top(Complex(sh.a.val)+z);
        const GammaLog bot(Complex(sh.b.val)+z*sh.alpha.val);
        Complex ls(bits),integrand(bits);
        acb_lgamma(ls,s,bits);
        const Complex argument=ls+top.value-bot.value+Complex(sh.constant.val)-
                               z*sh.log_m.val-s*logq;
        acb_exp(integrand,argument,bits);
        if(!acb_is_finite(integrand)) return false;
        const Complex weight=at_zero ? integrand : integrand*Real(bits,2);
        const Complex shift=s*(sh.one/q);
        if constexpr(N==15) {
            acc[12]=acc[12]+re(weight);
            acc[13]=acc[13]+re(weight*shift);
            acc[14]=acc[14]+re(weight*shift*(s+Complex(sh.one))*(sh.one/q));
            if(order==0) return true;
        }
        std::array<Complex,3> b_i{Complex(bits),Complex(bits),Complex(bits)};
        std::array<Complex,3> g{Complex(bits),Complex(bits),Complex(bits)};
        for(int i=0;i<3;++i) {
            b_i[i]=Complex(sh.b.g[i])+z*sh.alpha.g[i];
            g[i]=Complex(sh.constant.g[i])+top.psi*sh.a.g[i]-bot.psi*b_i[i]-z*sh.log_m.g[i];
            const Complex first=weight*g[i];
            acc[i]=acc[i]+re(first);
            acc[3+i]=acc[3+i]+re(first*shift);
        }
        if(order==1) return true;
        for(int h=0;h<6;++h) {
            const int i=sj::left[h],j=sj::right[h];
            const Complex b_ij=Complex(sh.b.h[h])+z*sh.alpha.h[h];
            const Complex l_ij=Complex(sh.constant.h[h])+top.psi*sh.a.h[h]+
                top.tri*(sh.a.g[i]*sh.a.g[j])-bot.psi*b_ij-
                bot.tri*b_i[i]*b_i[j]-z*sh.log_m.h[h];
            acc[6+h]=acc[6+h]+re(weight*(g[i]*g[j]+l_ij));
        }
        return true;
    }
};
} // namespace mj

template<std::size_t N>
inline bool mellin_integrate(std::array<A,N>& out,const mj::Rule& rule,
                             const sj::Real& target,int max_nodes,int& nodes) {
    using namespace mj;
    nodes=0;
    const slong bits=rule.sh.bits;
    const Real zero(bits),one(bits,1),two(bits,2);
    if(!arb_is_positive(rule.lambda) || !arb_is_positive(rule.width)) return false;
    const Real center=rule.coefficient(rule.sigma);
    const Real I0=envelope_integral(zero,rule.lambda);
    const Real total=center*I0/rule.pi;
    if(arb_lt(total,target)) {
        for(auto& ball:out) { arb_zero(ball); arb_add_error(ball,total); }
        return true;
    }
    if(max_nodes<2) return false;
    const Real edge=(rule.coefficient(rule.sigma-rule.width)+
                     rule.coefficient(rule.sigma+rule.width))*I0/rule.pi;
    if(!arb_is_finite(edge) || !arb_is_positive(edge)) return false;
    const Real spacing_numerator=two*rule.pi*rule.width;
    const Real raw=spacing_numerator/logarithm(one+two*edge/target);
    Real h(bits);
    arb_min(h,one,raw,bits);
    arb_get_mid_arb(h,h);
    if(!arb_is_finite(h) || !arb_is_positive(h)) return false;
    Real denom(bits);
    arb_expm1(denom,spacing_numerator/h,bits);
    if(!arb_is_positive(denom)) return false;
    const Real discretization=edge/denom;
    if(!arb_lt(discretization,target)) return false;
    auto tail=[&](int n,Real& val) {
        const Real t=Real(bits,n)*h;
        if(!arb_gt(rule.lambda*(one+t),Real(bits,5))) return false;
        val=center*envelope_integral(t,rule.lambda)/rule.pi;
        return arb_lt(val,target)!=0;
    };
    Real truncation(bits);
    int hi=max_nodes-1,lo=0;
    if(!tail(hi,truncation)) return false;
    while(hi-lo>1) {
        const int n=lo+(hi-lo)/2;
        if(tail(n,truncation)) hi=n; else lo=n;
    }
    if(!tail(hi,truncation)) return false;
    std::array<Real,N> acc;
    for(int n=0;n<=hi;++n) {
        if((n&31)==0) Rcpp::checkUserInterrupt();
        if(!rule.node(acc,h*Real(bits,n),n==0)) return false;
    }
    const Real scale=h/(two*rule.pi),error=truncation+discretization;
    for(std::size_t j=0;j<N;++j) {
        arb_mul(out[j],acc[j],scale,bits);
        arb_add_error(out[j],error);
        if(!arb_is_finite(out[j])) return false;
    }
    nodes=hi+1;
    return true;
}
inline bool mellin_shape_row(std::array<A,12>& out,const Q& rho,const Q& u,const Q& v,
                             const Q& q,int d,const Q& eps,slong bits,int max_nodes,int& nodes) {
    if(fmpq_sgn(q)<=0 || fmpq_sgn(u)<=0 || max_nodes<1) return false;
    const mj::Rule rule(rho,u,v,q,d,bits);
    return mellin_integrate(out,rule,sj::Real(bits,eps)/sj::Real(bits,8),max_nodes,nodes);
}

// The same nodes and the same two independently bounded quadrature errors
// serve all requested scalar moments and shape derivatives. The contour is
// fixed for the entire input box, including when its shape coordinates vary.
inline bool mellin_fused_row(arb_ptr out15,arb_srcptr rho,arb_srcptr u,arb_srcptr v,
                             arb_srcptr q,int d,int order,slong bits,
                             int max_nodes,int& nodes) {
    using sj::Real;
    nodes=0;
    if(!arb_is_positive(q) || !arb_is_positive(rho) || !arb_is_positive(u) ||
       order<0 || order>2 || max_nodes<1) return false;
    const mj::Rule rule(Real(rho,bits),Real(u,bits),Real(v,bits),Real(q,bits),
                        d,bits,true,order);
    Real target(bits,1);
    arb_mul_2exp_si(target,target,-bits/2-4);
    std::array<A,15> permuted;
    if(!mellin_integrate(permuted,rule,target,max_nodes,nodes)) return false;
    for(int j=0;j<3;++j) arb_set(out15+j,permuted[12+j]);
    for(int j=0;j<12;++j) arb_set(out15+3+j,permuted[j]);
    return true;
}
// Whole-cell fallback. A positive-radius contour at Re(s)=p/2 lies
// strictly inside the moment strip for every supported beta/ordinary shape.
// The integrated absolute majorant is valid without any quadrature nodes.
inline bool mellin_fused_envelope(arb_ptr out15,arb_srcptr rho,arb_srcptr u,arb_srcptr v,
                                  arb_srcptr q,int d,int order,slong bits) {
    using sj::Real;
    if(!arb_is_positive(q) || !arb_is_positive(rho) || !arb_is_positive(u) ||
       order<0 || order>2) return false;
    const mj::Rule rule(Real(rho,bits),Real(u,bits),Real(v,bits),Real(q,bits),
                        d,bits,true,order);
    const Real line=rule.sh.half/Real(bits,2);
    // Every *actual* alpha in these boxes is at most one, even when the
    // natural interval for u/(u+v) straddles one through dependency.
    const Real rate=rule.pi/Real(bits,6);
    const Real constant=rule.coefficient(line);
    const Real bound=constant*mj::envelope_integral(Real(bits,0),rate)/rule.pi;
    if(!arb_is_finite(bound) || !arb_is_positive(bound)) return false;
    for(int j=0;j<15;++j) {
        arb_zero(out15+j);
        arb_add_error(out15+j,bound);
    }
    return true;
}
#endif
