// Included inside fused9013, after normalized(). The proof is in
// inst/row-recovery.md for the unrotated branch. Only point paths use residues.
namespace residue {
using sj::largest;
using sj::absolute;
using sj::max_abs;
using sj::exponential;
using sj::logarithm;
using sj::log_gamma;

// Entire reciprocal gamma, including its zeros and derivatives there.
inline Jet reciprocal_gamma(const Jet& z) {
    const slong bits=z.val.bits;
    P arg,result;
    arb_poly_set_coeff_arb(arg,0,z.val);
    arb_poly_set_coeff_si(arg,1,1);
    arb_poly_rgamma_series(result,arg,3,bits);
    Real f(bits),df(bits),ddf(bits);
    arb_poly_get_coeff_arb(f,result,0);
    arb_poly_get_coeff_arb(df,result,1);
    arb_poly_get_coeff_arb(ddf,result,2);
    arb_mul_2exp_si(ddf,ddf,1);
    return sj::compose(z,f,df,ddf);
}

// Entrywise bounds on value, every gradient entry and every Hessian
// entry. Each has the same implicit polynomial degree in (1+|y|).
struct Major {
    Real v,g,h;
    Major operator*(const Major& r) const {
        return {v*r.v,g*r.v+v*r.g,h*r.v+Real(v.bits,2)*g*r.g+v*r.h};
    }
    static Major affine(const Jet& x,const Jet& slope) {
        return {largest(absolute(x.val),absolute(slope.val)),
                largest(max_abs(x.g),max_abs(slope.g)),
                largest(max_abs(x.h),max_abs(slope.h))};
    }
};

struct Line {
    const sj::Shape& sh;
    Real logq,one,two,pi;
    Line(const sj::Shape& shape,const Real& q)
        : sh(shape),logq(logarithm(q)),one(sh.one),two(q.bits,2),pi(q.bits) {
        arb_const_pi(pi,q.bits);
    }
    // t=s-a-p. After shifting to t=n-1/2+iy, write
    // A=a+p+Re t, B=b-alpha(a+Re t), Y=B+shift and
    // L=log Gamma(b)-log Gamma(a)+(a+Re t)log m-A log q.
    // The argument of Gamma(-t) is independent of the shape here.
    bool bounds(Major& bound,int n,bool extended,bool unrotated) const {
        const slong bits=sh.bits;
        const Real tau=Real(bits,n)-one/two;
        const Jet at=sh.a+Jet(tau),A=at+Jet(sh.half);
        const Jet B=sh.b-sh.alpha*at;
        // For a large positive B, direct reciprocal gamma removes n
        // unnecessary polynomial factors. Gamma(-t) always shifts n times.
        const int m=extended && arb_ge(B.val,one) ? 0:n;
        const Jet Y=B+Jet(Real(bits,m));
        const Jet L=sh.constant+at*sh.log_m-sj::scale(A,logq);
        // At large A the unrotated Euler integral removes the 2^A
        // penalty. Keep the correspondingly slower exponential decay.
        const Real lambda=unrotated ? pi*(one-sh.alpha.val)/two :
            pi*(Real(bits,5)/Real(bits,6)-sh.alpha.val/two);
        if(!arb_is_positive(A.val) || !arb_is_positive(Y.val) ||
           !arb_is_positive(lambda)) return false;

        // First and second derivatives of the smooth logarithmic factors
        // are bounded respectively by G(1+|y|)^2 and H(1+|y|)^2.
        Real G=largest(max_abs(L.g),max_abs(sh.log_m.g));
        Real H=largest(max_abs(L.h),max_abs(sh.log_m.h));
        auto add_log_gamma=[&](const Jet& x,const Jet& slope) {
            const Real inv=one/x.val,tri=inv+inv*inv;
            const Real psi=largest(one+x.val+inv,absolute(slope.val)*tri);
            const Major m=Major::affine(x,slope);
            G=G+psi*m.g;
            H=H+psi*m.h+tri*m.g*m.g;
        };
        const Jet unit(one);
        add_log_gamma(A,unit);
        add_log_gamma(Y,sh.alpha);

        // Gamma(-t) = Gamma(1/2-iy) divided by n linear factors.
        // Keep the reciprocal-gamma numerator polynomial separate:
        // a vanishing factor never requires division or log evaluation.
        Real denom=one;
        Major poly{one,Real(bits),Real(bits)};
        for(int k=0;k<n;++k) {
            const Real factor=Real(bits,n-k)-one/two;
            if(extended && k<m) {
                // |x+i*c*y|/|h+i*y| <= max(|x|/h,|c|), h>0.
                // The same pair works for each shape derivative because
                // the denominator is independent of all shape coordinates.
                const Jet scaled=sj::scale(B+Jet(Real(bits,k)),one/factor);
                poly=poly*Major::affine(scaled,sh.alpha);
            } else {
                denom=denom*(Real(bits,k)+one/two);
                if(k<m) poly=poly*Major::affine(B+Jet(Real(bits,k)),sh.alpha);
            }
        }
        const Real angle_cost=unrotated ? Real(bits):A.val*logarithm(two);
        const Real logK=L.val+angle_cost+log_gamma(A.val)-log_gamma(Y.val)
                       +logarithm(two/pi)/two;
        const Real K=exponential(logK)*largest(one,sh.alpha.val/Y.val)/denom;
        // Paired factors contribute no additional powers of |y|.
        const int degree=extended ? 7:m+7;
        Real integral=one/lambda;
        for(int k=1;k<=degree;++k) integral=(one+Real(bits,k)*integral)/lambda;
        const Real scale=K*integral;
        bound=Major{scale,scale*G,scale*(H+G*G)}*poly;
        // q F1 and q^2 F2 add the factors s and s(s+1). Dominate
        // either shift and the unshifted jet by two copies of 1+A+iy.
        const Major factor=Major::affine(A+unit,unit);
        bound=bound*factor*factor;
        return arb_is_finite(bound.v) && arb_is_finite(bound.g) && arb_is_finite(bound.h);
    }
};

inline bool compute(Full& out,const Real& r,const Real& u,const Real& v,
                    const Real& q,int d,int basis,int order,int cap,int& work,
                    const Real* exact_gap,bool extended=false,
                    Clock::time_point deadline=Clock::time_point::max(),bool unrotated=false) {
    const slong bits=q.bits;
    if(unrotated && (!extended || basis!=4 || order<1)) return false;
    if(cap<2 || (!arb_ge(q,Real(bits,extended ? 16:1024)) &&
            !(extended && arb_ge(q*r,Real(bits,4))))) return false;
    const sj::Shape sh(r,u,v,d,bits);
    if(!arb_is_positive(sh.a.val) || !arb_is_positive(sh.b.val) ||
       !arb_is_positive(sh.alpha.val)) return false;
    if(unrotated && !arb_lt(sh.alpha.val,sh.one)) return false;
    const Line line(sh,q);
    const Real one(bits,1),iq=one/q;
    Jet regular=sj::exp_jet(sh.constant+sh.a*sh.log_m-
                            sj::scale(sh.a+Jet(sh.half),line.logq));
    const Jet step=sj::scale(sj::exp_jet(sh.log_m),-iq);
    Jet sum0(Real(bits,0)),sum1(Real(bits,0)),sum2(Real(bits,0));
    Real target=one;
    arb_mul_2exp_si(target,target,-bits/2-8);
    const int limit=std::min(cap,extended ? 384:48);
    for(int n=1;n<=limit;++n) {
        if(extended && (n&15)==0) {
            Rcpp::checkUserInterrupt();
            if(Clock::now()>=deadline) return false;
        }
        const Jet at=sh.a+Jet(Real(bits,n-1)),s=at+Jet(sh.half);
        if(n==1) regular=regular*sj::exp_jet(sj::lgamma_jet(s));
        Jet arg=sh.b-sh.alpha*at;
        // At k=0, b-alpha*a may be far smaller than b. At public
        // exact points only, enclose the rational difference directly.
        // The full chain-rule derivatives are retained unmodified.
        if(n==1 && exact_gap) arg.val=*exact_gap;
        const Jet term=regular*reciprocal_gamma(arg);
        sum0=sum0+term;
        sum1=sum1+term*s;
        sum2=sum2+term*s*(s+Jet(one));
        regular=sj::scale(regular*step*s,one/Real(bits,n));
        if(n<2 || (n%2 && n<limit) || !arb_is_positive(sum0.val)) continue;
        if(extended && n>48 && n<limit && (n%16)) continue;
        Major err;
        if(!line.bounds(err,n,extended,unrotated)) return false;
        Real e=err.v;
        if(order>0) e=largest(e,err.g);
        if(order>1) e=largest(e,err.h);
        if(!arb_lt(e,target*sum0.val)) continue;
        auto pad=[](Real x,const Real& error) {
            arb_add_error(x,error);
            return x;
        };
        out[0]=pad(sum0.val,err.v);
        out[1]=pad(sum1.val,err.v)*iq;
        out[2]=pad(sum2.val,err.v)*iq*iq;
        if(order>0) for(int i=0;i<3;++i) {
            out[3+i]=pad(sum0.g[i],err.g);
            out[6+i]=pad(sum1.g[i],err.g)*iq;
        }
        if(order>1) for(int i=0;i<6;++i) out[9+i]=pad(sum0.h[i],err.h);
        if(!normalized(out,basis,order)) return false;
        work=n;
        return true;
    }
    return false;
}
// A scalar tail cannot recover a gradient. Rebuild the complete
// set of requested moments and derivatives or decline the whole row.
inline bool derivative_tail(arb_ptr out,const Real& r,const Real& x,const Real& y,
                            const Real& q,int d,int stratum,int order,int cap,int& work,
                            Clock::time_point deadline,bool unrotated=false) {
    if(order<1 || order>2 || stratum<3 || stratum>4 ||
       !arb_is_finite(q) || !arb_is_positive(q)) return false;
    Full res;
    if(!compute(res,r,x,y,q,d,stratum,order,cap,work,nullptr,true,deadline,unrotated)) return false;
    if(arb_is_negative(res[17])) return false;
    arb_nonnegative_part(res[17],res[17]);
    for(int i=0;i<30;++i) {
        if(wanted(stratum,order,i)) {
            if(!arb_is_finite(res[i])) return false;
            arb_set(out+i,res[i]);
        } else arb_zero(out+i);
    }
    return true;
}
} // namespace residue
