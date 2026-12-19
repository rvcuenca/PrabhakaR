// Point evaluations only. Assumes a validated CM shape, x > 10^9,
// and excludes alpha=1, delta=0. See inst/validation/large-ray.md.
bool stored_density_log(Input& in, const DensityNorm& norm, const A& log_f, slong p);

// For t<=0 reduce to the nearest integer *before* rounding. Reflection
// preserves arbitrarily small displacements from a reciprocal-gamma zero.
// The input satisfies t>=-j, so no more than j shifts can be taken.
void large_ray_rgamma(A& out, const Q& t, unsigned int j, const A& pi, slong p) {
    A x;
    arb_set_fmpq(x,t,p);
    if (fmpq_sgn(t)>0) {
        arb_rgamma(out,x,p);
        return;
    }
    Q r,cut;
    fmpq_set(r,t);
    fmpq_set_si(cut,-1,2);
    unsigned int k=0;
    while(k<j && fmpq_cmp(r,cut)<0) {
        fmpq_add_ui(r,r,1);
        ++k;
    }
    if (fmpq_is_zero(r)) { arb_zero(out); return; }
    A s;
    arb_set_fmpq(s,r,p);
    arb_sin_pi(s,s,p);
    if(k%2) arb_neg(s,s);
    arb_neg(x,x);
    arb_add_ui(x,x,1,p);
    arb_gamma(out,x,p);
    arb_mul(out,out,s,p);
    arb_div(out,out,pi,p);
}

bool large_ray(Input& in) {
    if(fmpq_cmp_ui(in.b,4096)>0 || fmpq_cmp_ui(in.g,4096)>0) return false;
    constexpr slong p=192;
    in.balls(p);
    Q half,t;
    fmpq_set_si(half,1,2);
    const bool seam=fmpq_cmp(in.delta,half)<=0;
    A edge,one,base,rad,inv,coef,sum,term,err,logscale,shift;
    arb_one(one);
    arb_one(coef);
    arb_inv(inv,in.xx,p);
    arb_log(logscale,in.xx,p);
    arb_mul(logscale,logscale,in.negg,p);
    if(in.density) {
        arb_set_interval_arf(shift,in.density->log_scale.lo,in.density->log_scale.hi,p);
        arb_add(logscale,logscale,shift,p);
    }
    if(seam) {
        if(fmpq_cmp(in.a,half)<=0) arb_set(edge,in.aa);
        else {
            fmpq_one(t);
            fmpq_sub(t,t,in.a);
            arb_set_fmpq(edge,t,p);
        }
    } else {
        arb_max(rad,in.dd,one,p);
        arb_add_ui(rad,rad,65,p);
    }
    for(unsigned int j=0;j<16;++j) {
        fmpq_mul_ui(t,in.a,j);
        fmpq_sub(t,in.delta,t);
        large_ray_rgamma(term,t,j,in.pi,p);
        if(!j && !seam) arb_mul_ui(base,term,792,p);
        arb_mul(term,term,coef,p);
        arb_fac_ui(err,j,p);
        arb_div(term,term,err,p);
        if(j%2) arb_sub(sum,sum,term,p); else arb_add(sum,sum,term,p);
        arb_add_ui(term,in.gg,j,p);
        arb_mul(coef,coef,term,p);
        arb_mul(coef,coef,inv,p);
        const unsigned int n=j+1;
        if(n!=2 && n!=4 && n!=8 && n!=12 && n!=16) continue;
        if(seam) {
            arb_mul_ui(err,edge,n,p);
            arb_add(err,err,in.dd,p);
            arb_mul_2exp_si(err,err,2);
            arb_mul(err,err,coef,p);
            arb_mul_2exp_si(term,one,-50000);
            arb_add(err,err,term,p);
        } else {
            arb_pow_ui(err,rad,n,p);
            arb_mul(err,err,base,p);
            arb_mul(err,err,coef,p);
        }
        if(!arb_is_finite(err) || !arb_is_finite(sum)) return false;
        A answer;
        arb_set(answer,sum);
        arb_add_error(answer,err);
        if(!arb_is_positive(answer)) continue;
        arb_log(answer,answer,p);
        arb_add(answer,answer,logscale,p);
        if(in.density) {
            if(stored_density_log(in,*in.density,answer,p)) return true;
        } else {
            I li,iv;
            if(li.set(answer,p+8) &&
               (!in.value_required || exp_interval(iv,answer,li,p)) &&
               certify(in,iv,in.log ? &li : nullptr,p)) return true;
        }
    }
    return false;
}
