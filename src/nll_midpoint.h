// Scalar-only ordinary Mellin inversion. See inst/scalar-series.md.
// Cache one contour within this model and this precision pass. The exact
// midpoint sigma=(a+h)/2 is enclosed, never replaced by its rounded center.
struct MidpointMellin {
    using Complex=mj::Complex;
    const Inputs& s;
    const slong p;
    Real sigma,alpha,B,log_m,constant,spacing,scale,error,normalizer;
    std::vector<Complex> nodes;
    bool ready=false;
    MidpointMellin(const Inputs& spec,slong bits):s(spec),p(bits) {
        using namespace sj;
        const Real one(p,1),two(p,2),h=Real(p,s.d)/two;
        const Real a=one/s.shape->ball(0,p);
        const Real u=s.shape->ball(1,p),w=u+s.shape->ball(2,p);
        if(!arb_is_positive(w) || !arb_is_positive(a) || arb_gt(a,Real(p,32))) return;
        alpha=u/w;
        const Real b=alpha/w;
        if(!arb_is_positive(alpha) || !arb_lt(alpha,one) ||
           !arb_is_positive(b) || !arb_le(b,Real(p,4096))) return;
        sigma=(a+h)/two;
        B=b+alpha*(h-sigma);
        if(!arb_is_positive(B)) return;
        const Real width=Real(p,15)*sigma/Real(p,16);
        Real pi(p);
        arb_const_pi(pi,p);
        const Real lambda=pi*(Real(p,5)/Real(p,6)-alpha/two);
        const Real lb=log_gamma(b);
        log_m=logarithm(a)+lb-log_gamma(b+alpha);
        normalizer=log_gamma(B)-two*log_gamma(sigma);
        constant=lb-log_gamma(a)-h*log_m-normalizer;
        if(!arb_is_finite(constant) || !arb_is_positive(lambda)) return;

        // Gamma rotation at 5*pi/12 costs sec(5*pi/12) < 4 per
        // unit real exponent. Reciprocal gamma costs one linear factor.
        auto envelope=[&](const Real& x) {
            const Real z=B-alpha*x;
            if(!arb_is_positive(z) || !arb_is_positive(sigma-x) ||
               !arb_is_positive(sigma+x)) {
                Real invalid(p); arb_indeterminate(invalid); return invalid;
            }
            const Real c=two*sigma*logarithm(Real(p,4))+normalizer+
                log_gamma(sigma+x)+log_gamma(sigma-x)-log_gamma(z)+
                Real(p,8)*absolute(x);
            return exponential(c)*largest(one,alpha/z);
        };
        auto integral=[&](const Real& t) {
            return exponential(-lambda*t)*(one+t+one/lambda)/(lambda*pi);
        };
        const Real center=envelope(Real(p));
        const Real edge=(envelope(width)+envelope(-width))*integral(Real(p));
        if(!arb_is_positive(edge) || !arb_is_finite(edge) ||
           !arb_is_positive(center) || !arb_is_finite(center)) return;
        Real goal=one;
        arb_mul_2exp_si(goal,goal,-p/2-24);
        const Real num=two*pi*width;
        const Real candidate=num/logarithm(one+two*edge/goal);
        arb_get_mid_arb(spacing,candidate);
        if(!arb_is_positive(spacing) || !arb_is_finite(spacing)) return;
        Real denom(p);
        arb_expm1(denom,num/spacing,p);
        if(!arb_is_positive(denom)) return;
        const Real discretization=edge/denom;
        if(!arb_lt(discretization,goal)) return;
        auto tail=[&](int k,Real& bound) {
            const Real t=spacing*Real(p,k);
            if(!arb_gt(lambda*(one+t),one)) return false;
            bound=center*integral(t);
            return arb_lt(bound,goal)!=0;
        };
        int hi=std::min(4096,s.max_terms)-1,lo=0;
        Real truncation(p);
        if(hi<=0 || !tail(hi,truncation)) return;
        while(hi-lo>1) {
            const int mid=lo+(hi-lo)/2;
            if(tail(mid,truncation)) hi=mid; else lo=mid;
        }
        if(!tail(hi,truncation)) return;
        error=discretization+truncation;
        scale=spacing/(two*pi);
        nodes.reserve(hi);
        for(int j=1;j<=hi;++j) {
            if((j&31)==1) { Rcpp::checkUserInterrupt(); s.check_budget(); }
            const Real t=spacing*Real(p,j);
            Complex g(p),r(p),v(p);
            acb_lgamma(g,Complex(sigma,t),p);
            acb_lgamma(r,Complex(B,-alpha*t),p);
            // At this exact midpoint Gamma(s) Gamma(a+h-s) is
            // |Gamma(s)|^2; the imaginary log phases cancel identically.
            acb_exp(v,Complex(normalizer+two*mj::re(g))-r,p);
            if(!acb_is_finite(v)) return;
            nodes.emplace_back(std::move(v));
        }
        ready=true;
    }
    bool log_factor(arb_ptr out,const Real& q,int& work) const {
        if(!ready || !arb_is_positive(q) || !arb_is_finite(q)) return false;
        const Real oscillation=log_m-sj::logarithm(q);
        if(!arb_le(sj::absolute(oscillation),Real(p,8))) return false;
        Real sum(p),sn(p),cs(p);
        const Real phase=spacing*oscillation;
        for(size_t k=0;k<nodes.size();++k) {
            if((k&127)==0) { Rcpp::checkUserInterrupt(); s.check_budget(); }
            arb_sin_cos(sn,cs,phase*Real(p,static_cast<slong>(k+1)),p);
            arb_addmul(sum,acb_realref(&nodes[k].value),cs,p);
            arb_submul(sum,acb_imagref(&nodes[k].value),sn,p);
        }
        Real value=(Real(p,1)+Real(p,2)*sum)*scale;
        arb_add_error(value,error);
        if(!arb_is_finite(value) || !arb_is_positive(value)) return false;
        const Real result=constant+sigma*oscillation+sj::logarithm(value);
        if(!arb_is_finite(result) ||
           mag_cmp_2exp_si(arb_radref(&result.value),-p/2-4)>0) return false;
        arb_set(out,result);
        work=static_cast<int>(nodes.size())+1;
        return true;
    }
};
