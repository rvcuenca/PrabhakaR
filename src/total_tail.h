// Order-zero point likelihood only. The canonical tuple here is exact.
// The contour sum is E[S^h exp(-q S/m)] for raw precision S, h=d/2.
// Subtract h log m to obtain log E[T^h exp(-q T)] with T=S/m.
// Determinants and (2 pi)^h have already been included by Evaluation.
struct TotalTail {
    MixShape mix;
    Real mean,offset;
    std::unique_ptr<DensityTail> series;
    slong p,goal;
    TotalTail(const Inputs& s,slong bits):mean(bits),offset(bits),p(bits) {
        const auto& t=s.shape->lo;
        Q sum,shift;
        fmpq_inv(mix.a,t[0]);
        fmpq_add(sum,t[1],t[2]);
        fmpq_div(mix.alpha,t[1],sum);
        fmpq_div(mix.b,mix.alpha,sum);
        fmpq_mul(shift,mix.a,mix.alpha);
        fmpq_sub(mix.nu,mix.b,shift);
        if(fmpq_sgn(mix.nu)<=0) throw InvalidPN("nonpositive reduced gap");
        fmpq_add(shift,mix.b,mix.alpha);
        Real lm(p),v(p),w(p);
        if(s.stratum==3) {
            Q m; fmpq_div(m,mix.a,mix.b); arb_set_fmpq(mean,m,p); arb_log(lm,mean,p);
        } else {
            arb_set_fmpq(v,mix.b,p); arb_lgamma(lm,v,p);
            arb_set_fmpq(v,shift,p); arb_lgamma(w,v,p); arb_sub(lm,lm,w,p);
            arb_set_fmpq(v,mix.a,p); arb_log(v,v,p); arb_add(lm,lm,v,p);
            if(!arb_is_finite(lm)||arf_cmpabs_2exp_si(arb_midref(&lm.value),19)>=0) return;
            arb_exp(mean,lm,p);
        }
        arb_mul_si(offset,lm,s.d,p); arb_mul_2exp_si(offset,offset,-1);
        series=std::make_unique<DensityTail>(mix,s.d,s.deadline);
        D eps; arf_set_fmpq(eps,s.eps,64,ARF_RND_FLOOR);
        goal=std::min<slong>(p-12,std::max<slong>(48,10+static_cast<slong>(FLINT_BIT_COUNT(static_cast<ulong>(s.n)))-
                arf_abs_bound_lt_2exp_si(eps)));
    }
    bool log_factor(arb_ptr out,const Real& q) {
        if(!series || !arb_is_positive(mean) || !arb_is_positive(q)) return false;
        Real arg=q/mean,value(p);
        if(!arb_is_positive(arg) || !series->shifted_tail(value,arg,true,p,goal,true,true)) return false;
        arb_log(value,value,p); arb_sub(out,value,offset,p);
        return arb_is_finite(out);
    }
};
