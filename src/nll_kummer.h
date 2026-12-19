// Included in fused9013. Beta shape coordinates are r=1/a, u=1/b.
// Kummer's transformation yields a positive series for each shifted
// moment. This path is independent of the scalar order-zero rescue.
namespace beta_jet {
using sj::max_abs;
using sj::log_jet;
using sj::lgamma_jet;
using sj::scale;
using sj::inverse;
using sj::exp_jet;

struct Growth {
    Real g,h;
    explicit Growth(const Jet& x) {
        // Uniform entrywise log-derivative bounds for x+i, i>=0.
        // A positive lower endpoint for x.val is required.
        g=max_abs(x.g)/x.val;
        h=max_abs(x.h)/x.val+g*g;
    }
};

// For s=d/2+j, set z=q*b/a, gap=b-a, and B=b+s. Term k is
// exp(log0) (gap)_k z^k / ((B)_k k!). Every later ratio at index
// k+l is <= R=z/(k+1), since gap<B. For each shape partial the log
// derivatives are bounded by G*(l+1) and H*(l+1). The original
// second derivatives are thus bounded by term_k*(H+G^2)*(l+1)^2 R^l.
// Sum this bound before normalizing and taking logarithms.
inline bool moment(Jet& out,const Jet& gap,const Jet& B,const Jet& z,
                   const Jet& log0,int& work,Clock::time_point deadline,int cap) {
    const slong p=z.val.bits;
    const Real one(p,1),two(p,2);
    if(!arb_is_positive(gap.val) || !arb_is_positive(B.val) ||
       !arb_is_positive(z.val) || !arb_lt(gap.val,B.val)) return false;
    const Growth cg(gap),cb(B),cz(z);
    const Real g0=max_abs(log0.g),h0=max_abs(log0.h);
    const Real dg=cg.g+cb.g+cz.g,dh=cg.h+cb.h+cz.h;
    Jet term=exp_jet(log0),sum{Real(p)};
    Real target=one;
    arb_mul_2exp_si(target,target,-p/2-8);
    for(int k=0;k<=cap;++k) {
        if((k&63)==0) {
            Rcpp::checkUserInterrupt();
            if(Clock::now()>=deadline || !arb_is_positive(term.val)) return false;
            const Real count(p,k+1),R=z.val/count;
            if(arb_lt(R,one) && arb_is_positive(sum.val)) {
                const Real G=g0+count*dg,H=h0+count*dh;
                const Real bound=term.val*(one+G+H+G*G)*two/sj::pow_ui(one-R,3);
                if(arb_is_finite(bound) && arb_lt(bound,target*sum.val)) {
                    arb_add_error(sum.val,bound);
                    for(auto& v:sum.g) arb_add_error(v,bound);
                    for(auto& v:sum.h) arb_add_error(v,bound);
                    out=std::move(sum);
                    work=std::max(work,k);
                    return true;
                }
            }
        }
        if(k==cap) break;
        sum=sum+term;
        const Jet index{Real(p,k)};
        term=scale(term*z*(gap+index)*inverse(B+index),one/Real(p,k+1));
    }
    return false;
}

inline bool evaluate(arb_ptr out,const Real& r,const Real& u,const Real& q,
                     int d,int order,int& work,Clock::time_point deadline,int cap=24576) {
    const slong p=q.bits;
    if(cap<64 || cap>24576 || order<1 || order>2 || !arb_is_positive(q) ||
       !arb_is_positive(r) || !arb_is_positive(u)) return false;
    const Jet a=inverse(Jet(r,0)),b=inverse(Jet(u,1)),gap=b-a;
    const Jet multiplier=b*inverse(a),z=scale(multiplier,q);
    if(!arb_is_positive(gap.val) || !arb_is_positive(z.val) ||
       !arb_lt(z.val,Real(p,24576))) return false;
    const Jet common=lgamma_jet(b)-lgamma_jet(a)-z;
    const Jet log_scale=log_jet(multiplier);
    work=0;
    Full res;
    for(int j=0;j<3;++j) {
        const Real s=Real(p,d+2*j)/Real(p,2);
        const Jet B=b+Jet(s);
        const Jet log0=common+scale(log_scale,s)+lgamma_jet(a+Jet(s))-lgamma_jet(B);
        Jet F;
        if(!moment(F,gap,B,z,log0,work,deadline,cap)) return false;
        res[j]=F.val;
        if(j<2) for(int i=0;i<2;++i) res[3+j*3+i]=F.g[i];
        if(j==0 && order==2) for(int i=0;i<6;++i) res[9+i]=F.h[i];
    }
    if(!normalized(res,3,order) || arb_is_negative(res[17])) return false;
    arb_nonnegative_part(res[17],res[17]);
    for(int i=0;i<30;++i) {
        if(wanted(3,order,i)) {
            if(!arb_is_finite(res[i])) return false;
            arb_set(out+i,res[i]);
        } else arb_zero(out+i);
    }
    return true;
}
} // namespace beta_jet
