// Distribution functions and inverses of W = R^2/2 = G_h/T.
// The only decisions that locate a general quantile use strict signs of
// enclosed tail probabilities. Derivatives and binary64 hints are proposals.
namespace prabhakar { namespace { namespace rad_prob {
using moments::Law;
using moments::required;
using moments::lg;
using rad_density::log_shift;
using Time=Clock::time_point;
struct Result: moments::Output { int iterations=0; };
double hint(const A& x) { return arf_get_d(arb_midref(&x.value),ARF_RND_NEAR); }
void complement(A& y,const A& x,int p){ arb_neg(y,x); arb_add_ui(y,y,1,p); }
bool finite_pos(const A& x){ return arb_is_finite(x) && arb_is_positive(x); }
bool bounded_log(const A& x) {
    return arb_is_finite(x) && arf_cmpabs_2exp_si(arb_midref(&x.value),20)<0;
}
struct Pair {
    A f,s,k;
    bool remote_log=false;
    bool ok() const { return finite_pos(f) && finite_pos(s); }
    void get(A& out,bool lower,bool logp,int p) const {
        const A& y=lower?f:s;
        const A& other=lower?s:f;
        if(!logp) arb_set(out,y);
        else if(hint(other)<.5) {
            arb_neg(out,other); arb_log1p(out,out,p);
        } else arb_log(out,y,p);
    }
};

struct Panel {
    const Law& m;
    const int d,p;
    const Time deadline;
    Q B,order,delta;
    A h,a,b,alpha,g,mean,weight,one_minus,lh,lognorm,small_norm,tail_norm,
      gb,pi,angle,rising,rising2,raypower,angle_g;
    P left,right;
    int nl=0,nr=-1;
    bool use_tail=false;
    std::unique_ptr<pq_fourier::Plan> wave;
    Panel(const Law& model,int dim,int bits,Time end):m(model),d(dim),p(bits),deadline(end) {
        A t,v;
        arb_set_fmpq(h,m.h,p); lg(lh,m.h,p);
        arb_neg(lognorm,lh);
        if(m.gauss) {arb_one(mean);return;}
        arb_set_fmpq(a,m.a,p);
        fmpq_add(order,m.a,m.h); arb_set_fmpq(g,order,p);
        log_shift(t,m.a,m.h,p); arb_add(lognorm,lognorm,t,p);
        if(!m.ordinary && !m.beta) {
            Q w;
            if(m.linked) fmpq_mul(w,m.a,m.c);
            arb_set_fmpq(weight,w,p);
            fmpq_neg(w,w); fmpq_add_ui(w,w,1);
            arb_set_fmpq(one_minus,w,p);
            arb_add(mean,a,weight,p);
            return;
        }
        arb_set_fmpq(b,m.b,p); arb_set_fmpq(alpha,m.alpha,p);
        Q shift;
        fmpq_mul(shift,m.alpha,m.h); fmpq_add(B,m.b,shift);
        fmpq_mul(delta,m.a,m.alpha); fmpq_sub(delta,m.b,delta);
        if(m.beta) arb_div(mean,a,b,p);
        else {
            log_shift(t,m.b,m.alpha,p); arb_neg(t,t);
            arb_exp(mean,t,p); arb_mul(mean,mean,a,p);
        }
        log_shift(t,m.b,shift,p); arb_sub(t,lognorm,t,p);
        arb_exp(small_norm,t,p);
        if(fmpq_cmp_ui(B,4096)<=0) {
            arb_set_fmpq(v,B,p); arb_gamma(gb,v,p);
        }
        arb_one(rising); arb_inv(t,h,p); arb_poly_set_coeff_arb(left,0,t);
        use_tail=fmpq_cmp_ui(order,4096)<=0 && fmpq_cmp_ui(B,4096)<=0;
        if(use_tail){
            arb_gamma(tail_norm,b,p); arb_exp(t,lognorm,p);
            arb_mul(tail_norm,tail_norm,t,p);
            arb_one(rising2); arb_const_pi(pi,p);
            arb_set_ui(angle,7); arb_div_ui(angle,angle,6,p);
            arb_pow(angle_g,angle,g,p);
        }
    }
    bool done(const Pair& r) const {
        return r.ok() && arb_rel_accuracy_bits(r.f)>=std::min(1536,p/2) &&
                         arb_rel_accuracy_bits(r.s)>=std::min(1536,p/2);
    }
    // Taylor polynomials for exp(-v*S) bound the tilted integral globally
    // in odd/even order. Integrating from 0 to z adds 1/(h+j).
    bool near(Pair& r,const A& z) {
        A pref,t,w,bz,neg,term,odd,v;
        arb_pow(pref,z,h,p); arb_mul(pref,pref,small_norm,p);
        if(!finite_pos(pref)) return false;
        arb_neg(neg,z);
        const bool large=fmpq_cmp_ui(B,4096)>0;
        if(!large) arb_set_fmpq(bz,B,p);
        const int cap=std::min(3072,std::max(128,p));
        for(int n:{16,32,64,128,256,512,1024,2048,3072}) {
            if(n>cap || Clock::now()>=deadline) break;
            while(nl<n+1) {
                arb_add_ui(t,g,nl,p); ++nl;
                arb_mul(rising,rising,t,p); arb_div_ui(rising,rising,nl,p);
                if(large || m.beta) {
                    if(m.beta) {
                        if(large) arb_set_fmpq(bz,B,p);
                        arb_add_ui(t,bz,nl-1,p); arb_div(rising,rising,t,p);
                    } else {
                        Q arg; fmpq_mul_ui(arg,m.alpha,nl-1); fmpq_add(arg,arg,B);
                        log_shift(t,arg,m.alpha,p); arb_neg(t,t); arb_exp(t,t,p);
                        arb_mul(rising,rising,t,p);
                    }
                    arb_set(w,rising);
                } else {
                    arb_mul_ui(t,alpha,nl,p); arb_add(t,t,bz,p);
                    arb_rgamma(w,t,p); arb_mul(w,w,gb,p);
                    arb_mul(w,w,rising,p);
                }
                arb_add_ui(t,h,nl,p); arb_div(w,w,t,p);
                arb_poly_set_coeff_arb(left,nl,w);
            }
            if(left.value.length<n+2) return false;
            arb_poly_get_coeff_arb(t,left,n+1);
            arb_pow_ui(term,z,n+1,p); arb_mul(term,term,t,p);
            arb_mul(term,term,pref,p);
            if(!arb_is_finite(term)) break;
            if(arf_cmpabs_2exp_si(arb_midref(&term.value),-std::min(1536,p/2)+4)>0)
                continue;
            _arb_poly_evaluate2(v,w,left.value.coeffs,n+1,neg,p);
            arb_mul(r.f,v,pref,p);
            arb_mul(r.k,v,h,p); arb_addmul(r.k,neg,w,p); arb_mul(r.k,r.k,pref,p);
            arb_sub(odd,r.f,term,p); arb_union(r.f,r.f,odd,p);
            complement(r.s,r.f,p);
            if(done(r)) return true;
            if(!r.ok() && arb_is_positive(odd)) break;
        }
        return false;
    }
    // Integrate the Hankel-ray expansion of the positive density over
    // [z,infinity). A uniform kth remainder contributes z^(-a-k)/(a+k).
    bool far(Pair& r,const A& z) {
        if(!use_tail) return false;
        A iz,pre,t,v,w,err,fac,coef;
        arb_inv(iz,z,p); arb_pow(pre,iz,a,p); arb_mul(pre,pre,tail_norm,p);
        if(!finite_pos(pre)) return false;
        for(int k:{4,8,16,32,64,128,256,512}) {
            if(k>std::max(64,p/2) || Clock::now()>=deadline) break;
            while(nr<k-1) {
                ++nr;
                Q s; fmpq_mul_ui(s,m.alpha,nr); fmpq_sub(s,delta,s);
                large_ray_rgamma(t,s,nr,pi,p);
                arb_mul(t,t,rising2,p);
                arb_add_ui(v,a,nr,p); arb_div(t,t,v,p);
                if(nr%2) arb_neg(t,t);
                arb_poly_set_coeff_arb(right,nr,t);
                arb_add_ui(v,g,nr,p); arb_mul(rising2,rising2,v,p);
                arb_div_ui(rising2,rising2,nr+1,p);
            }
            // Coefficients may end in exact reciprocal-gamma zeros.
            const int length=std::min<int>(right.value.length,k);
            if(!length) continue;
            arb_pow_ui(t,iz,k,p); arb_mul(t,t,pre,p);
            arb_fac_ui(fac,k,p); arb_mul_2exp_si(fac,fac,k+1);
            arb_div_ui(fac,fac,3,p); arb_add_ui(fac,fac,2,p);
            arb_pow_ui(err,angle,k,p); arb_mul(err,err,angle_g,p);
            arb_mul(err,err,t,p); arb_mul(err,err,fac,p);
            if(nr==k-1) arb_set(coef,rising2);
            else {
                arb_rising_ui(coef,g,k,p); arb_fac_ui(w,k,p); arb_div(coef,coef,w,p);
            }
            arb_mul(err,err,coef,p);
            arb_add_ui(w,a,k,p); arb_div(err,err,w,p);
            if(!arb_is_finite(err)) return false;
            _arb_poly_evaluate2(v,w,right.value.coeffs,length,iz,p);
            arb_mul(r.s,v,pre,p); arb_add_error(r.s,err);
            complement(r.f,r.s,p);
            if(done(r)) {
                arb_mul(r.k,v,a,p); arb_addmul(r.k,w,iz,p); arb_mul(r.k,r.k,pre,p);
                return true;
            }
        }
        return false;
    }
    // I_x(h,a) = K/h sum_{j>=0} (h+a)_j x^j/(h+1)_j, where
    // K=x^h(1-x)^a/B(h,a). This avoids a large-shape incomplete
    // beta normalization. For a>1 successive ratios decrease to x.
    bool beta_series(Pair& r,const A& x) {
        A term,u,v,ratio,tail,limit,half;
        arb_one(half); arb_mul_2exp_si(half,half,-1);
        arb_div(term,r.k,h,p); arb_set(r.f,term);
        for(int j=0;j<std::min(8192,1024+2*p);++j) {
            if(!(j%128) && Clock::now()>=deadline) return false;
            arb_add_ui(u,g,j,p); arb_add_ui(v,h,j+1,p);
            arb_mul(ratio,x,u,p); arb_div(ratio,ratio,v,p);
            arb_mul(term,term,ratio,p);
            if(arb_le(ratio,half)){
                arb_mul_2exp_si(limit,r.f,-p+6);
                if(arb_le(term,limit)){
                    arb_mul_2exp_si(tail,term,1);
                    arb_add_error(r.f,tail);
                    complement(r.s,r.f,p);
                    return r.ok();
                }
            }
            arb_add(r.f,r.f,term,p);
        }
        return false;
    }

    bool eval(Pair& r,const A& u) {
        if(!finite_pos(u) || Clock::now()>=deadline) return false;
        A x,y,t,v,both;
        if(m.gauss) {
            if(hint(u)<hint(h)) {
                arb_hypgeom_gamma_lower(r.f,h,u,1,p);
                complement(r.s,r.f,p);
            } else {
                arb_hypgeom_gamma_upper(r.s,h,u,1,p);
                complement(r.f,r.s,p);
            }
            arb_log(t,u,p); arb_mul(t,t,h,p); arb_sub(t,t,lh,p);
            arb_sub(t,t,u,p); arb_exp(r.k,t,p);
            return r.ok();
        }
        if(!m.beta && !m.ordinary) {
            arb_add(both,u,mean,p);
            arb_div(x,u,both,p); arb_div(y,mean,both,p);
            arb_log(t,x,p); arb_mul(t,t,h,p);
            arb_div(v,u,mean,p); arb_log1p(v,v,p);
            arb_submul(t,v,a,p); arb_add(t,t,lognorm,p); arb_exp(r.k,t,p);
            bool series=fmpq_cmp_ui(m.a,1000000000UL)>=0 && hint(u)<=512 &&
                        finite_pos(r.k) && beta_series(r,x);
            if(!series) {
                if(hint(x)<.5) {
                    arb_hypgeom_beta_lower(r.f,h,a,x,1,p); complement(r.s,r.f,p);
                } else {
                    arb_hypgeom_beta_lower(r.s,a,h,y,1,p); complement(r.f,r.s,p);
                }
            }
            if(m.linked){
                arb_mul(t,r.k,weight,p); arb_div(t,t,a,p);
                arb_add(r.f,r.f,t,p); arb_sub(r.s,r.s,t,p);
                arb_mul(t,t,g,p); arb_mul(t,t,y,p);
                arb_mul(r.k,r.k,one_minus,p); arb_add(r.k,r.k,t,p);
            }
            return r.ok();
        }
        arb_div(x,u,mean,p);
        if(!finite_pos(x)) return false;
        const double z=hint(x);
        if(z>32 && far(r,x)) return true;
        double av=hint(alpha);
        if((z<=1 || (z<=std::max(16,p/2) && av>0 &&
            std::log(z)<=av*std::log(std::max(20,p/2)))) && near(r,x)) return true;
        if(!wave) wave.reset(new pq_fourier::Plan(m,p,deadline));
        return wave->evaluate(r.f,r.s,r.k,u) && r.ok();
    }
};


// Compute both exact-tail logarithms from the input, avoiding 1-exp(p) and
// inexact subtraction from a probability close to one.
struct Target {
    A lf,ls;
    bool left=true;
    void init(const Q& q,bool lower,bool logp,int p) {
        A& given=lower?lf:ls;
        A& other=lower?ls:lf;
        arb_set_fmpq(given,q,p);
        if(logp) {
            if(hint(given)>-.7) {
                arb_expm1(other,given,p); arb_neg(other,other);
                arb_log(other,other,p);
            } else {
                arb_exp(other,given,p); arb_neg(other,other); arb_log1p(other,other,p);
            }
        } else {
            Q t; fmpq_neg(t,q); fmpq_add_ui(t,t,1);
            arb_set_fmpq(other,t,p);
            if(fmpq_cmp(q,t)<0) {
                arb_neg(other,given); arb_log1p(other,other,p); arb_log(given,given,p);
            } else {
                arb_neg(given,other); arb_log1p(given,given,p); arb_log(other,other,p);
            }
        }
        left=arb_lt(lf,ls);
    }
    const A& small() const {return left?lf:ls;}
};
void output_scale(A& x,const A& u,bool squared,int p) {
    arb_mul_2exp_si(x,u,1);
    if(!squared) arb_sqrt(x,x,p);
}
bool one_shape(const Law& m,int d) {
    return d==2 && (m.gauss || (!m.linked && !m.ordinary && !m.beta));
}
// Analytic exponential tail when d=2 and the precision is Gaussian
// or Student. For Student Q(t) = (1+t/a)^(-a) on t=R^2/2.
bool elementary(A& v,Panel& c,const Q& x,bool inverse,bool sq,bool lower,bool logp) {
    const int p=c.p;
    A u,t,ls;
    if(inverse){
        Target goal; goal.init(x,lower,logp,p);
        arb_neg(u,goal.ls);
        if(!c.m.gauss) {
            arb_div(t,u,c.a,p); if(!bounded_log(t)) return false;
            arb_expm1(t,t,p); arb_mul(u,c.a,t,p);
        }
        output_scale(v,u,sq,p);
        return finite_pos(v);
    }
    arb_set_fmpq(u,x,p);
    if(!sq) arb_sqr(u,u,p);
    arb_mul_2exp_si(u,u,-1);
    if(c.m.gauss) arb_neg(ls,u);
    else {
        arb_div(t,u,c.a,p); arb_log1p(t,t,p);
        arb_mul(ls,c.a,t,p); arb_neg(ls,ls);
    }
    if(!lower && logp) arb_set(v,ls);
    else if(!lower) arb_exp(v,ls,p);
    else if(!logp || hint(ls)>-.7) {
        arb_expm1(v,ls,p); arb_neg(v,v);
        if(logp) arb_log(v,v,p);
    } else {
        arb_exp(t,ls,p); arb_neg(t,t); arb_log1p(v,t,p);
    }
    return arb_is_finite(v);
}

// A proposal in log(u), where u=R^2/2. Neither a starting estimate nor
// any computed Newton step is used as an assertion about the true root.
double seed_log(Panel& c,const Target& t) {
    double h=c.d*.5, lp=hint(t.small()),a=hint(c.a);
    if(!std::isfinite(lp)) {
        // A finite log probability can exceed binary64 by many orders
        // of magnitude. log(-log S) remains a usable Gaussian proposal.
        if(c.m.gauss && c.d==1 && !t.left) {
            A b; arb_neg(b,t.small()); arb_log(b,b,c.p);
            const double start=hint(b);
            if(std::isfinite(start)) return start;
        }
        return 0;
    }
    double start=std::log(h);
    if(c.m.gauss) {
        if(lp < -1.e5) return t.left ? lp/h : std::log(-lp);
        const double q=R::qgamma(lp,h,1,t.left,1);
        if(q>0 && std::isfinite(q)) return std::log(q);
    }
    if(t.left && lp < -3) {
        return start+lp/h;
    }
    if(!t.left && !c.m.gauss && a>0 && std::isfinite(a)) {
        // Leading right-tail exponent. A finite constant only improves the hint.
        if(lp<-3 || a<.5) {
            double loc=std::log(h);
            if(c.m.ordinary || c.m.beta){
                double b=hint(c.b),al=hint(c.alpha),m=hint(c.mean);
                if(a<1000 && b<1000 && m>0 && b>al*a) {
                    double val=std::log(m)+(std::lgamma(h+a)-std::lgamma(h)-
                         std::lgamma(a+1)+std::lgamma(b)-std::lgamma(b-al*a))/a;
                    if(std::isfinite(val)) loc=val;
                }
            }
            double ans=loc-lp/a;
            if(std::isfinite(ans) && ans>start && ans<start+64) return ans;
        }
    }
    return start;
}
void gaussian_log_sf(A& ls,const Law& m,const A& u,int p) {
    A t,h;
    // Q(h,u) = u^(h-1) exp(-u)/Gamma(h)
    //           * integral exp(-v) (1+v/u)^(h-1) dv.
    // Beyond degree h-1 the next integrated term bounds the
    // binomial remainder, since the remaining power is nonpositive.
    A term,sum,ab,j;
    arb_set_fmpq(h,m.h,p);
    arb_one(term); arb_one(sum);
    for(int k=1;k<=std::min(4096,p+32);++k){
        arb_sub_ui(j,h,k,p);
        arb_mul(term,term,j,p); arb_div(term,term,u,p);
        if(arb_is_zero(term)) break;
        if(k>=32 && (k==std::min(4096,p+32) ||
            arf_cmpabs_2exp_si(arb_midref(&term.value),-p)<=0)){
            arb_abs(ab,term); arb_add_error(sum,ab); break;
        }
        arb_add(sum,sum,term,p);
    }
    arb_log(ls,sum,p); arb_sub(ls,ls,u,p);
    arb_log(t,u,p); arb_sub_ui(h,h,1,p); arb_addmul(ls,t,h,p);
    lg(t,m.h,p); arb_sub(ls,ls,t,p);
}

struct Inverter {
    Panel& c;
    const Target& t;
    const int p;
    int& count;
    Inverter(Panel& panel,const Target& goal,int& n):c(panel),t(goal),p(panel.p),count(n){}
    bool sample(Pair& r,const A& l) {
        if(!bounded_log(l)) return false;
        A u; arb_exp(u,l,p); ++count;
        if(c.m.gauss && !t.left && c.d==1) {
            A edge; arb_one(edge); arb_mul_2exp_si(edge,edge,19);
            if(arb_ge(u,edge)) {
                // Store the log survival directly. The Newton slope u
                // is an asymptotic proposal, never used for certification.
                gaussian_log_sf(r.f,c.m,u,p);
                r.remote_log=true; arb_one(r.s); arb_set(r.k,u);
                return arb_is_finite(r.f);
            }
        }
        return c.eval(r,u);
    }
    void gap(A& z,const Pair& r) {
        // Increasing sign irrespective of the requested probability scale.
        if(r.remote_log) {arb_sub(z,t.ls,r.f,p);return;}
        const A& v=t.left?r.f:r.s;
        arb_log(z,v,p);
        if(t.left) arb_sub(z,z,t.lf,p); else arb_sub(z,t.ls,z,p);
    }
    bool bracket(A& out,const A& l,const A& step,bool sq) {
        A l0,l1,v,w;
        Pair a,b;
        arb_sub(l0,l,step,p); arb_add(l1,l,step,p);
        if(!sample(a,l0)) return false;
        gap(v,a); if(!arb_is_negative(v)) return false;
        if(!sample(b,l1)) return false;
        gap(w,b); if(!arb_is_positive(w)) return false;
        arb_union(w,l0,l1,p); arb_exp(v,w,p); output_scale(out,v,sq,p);
        return finite_pos(out);
    }
    bool solve(A& out,A& previous,bool sq,const Q& tol,const A* scale=nullptr,int relative=57) {
        A l,lo,hi,res,dx,nxt,u,val,radius,eps,lim;
        bool have_lo=false,have_hi=false;
        if(arb_is_finite(previous)) arb_set_round(l,previous,p);
        else arb_set_d(l,seed_log(c,t));
        if(!bounded_log(l) || !arb_is_finite(t.small())) return false;
        arb_set_fmpq(eps,tol,p); arb_mul_2exp_si(eps,eps,-5);
        if(scale) arb_div(eps,eps,*scale,p);
        arb_one(lim); arb_mul_2exp_si(lim,lim,scale?-relative:-54);
        for(int i=0;i<112 && Clock::now()<c.deadline;i++) {
            arb_get_mid_arb(l,l);
            Pair r;
            if(!sample(r,l)) return false;
            gap(res,r);
            if(!arb_is_finite(res)) return false;
            arb_set(previous,l);
            arb_exp(u,l,p); output_scale(val,u,sq,p);
            arb_div(radius,eps,val,p); arb_min(radius,radius,lim,p);
            if(!finite_pos(radius)) return false;
            const bool neg=arb_is_negative(res),pos=arb_is_positive(res);
            if(neg) { arb_set(lo,l); have_lo=true; }
            if(pos) { arb_set(hi,l); have_hi=true; }
            bool use=finite_pos(r.k);
            if(use) {
                arb_mul(dx,res,t.left?r.f:r.s,p); arb_div(dx,dx,r.k,p);
                use=arb_is_finite(dx);
            }
            if(use) arb_abs(nxt,dx);
            if((!pos && !neg) || (use && arb_lt(nxt,radius))){
                if(bracket(out,l,radius,sq)) return true;
                if(!pos && !neg) return false;
                if(use && arb_lt(nxt,radius)) return false;
            }
            if(use) {
                arb_sub(nxt,l,dx,p);
                arb_get_mid_arb(nxt,nxt);
                use=bounded_log(nxt) && (!have_lo || arb_gt(nxt,lo)) &&
                     (!have_hi || arb_lt(nxt,hi));
            }
            if(!use) {
                if(have_lo && have_hi) {
                    arb_add(nxt,lo,hi,p); arb_mul_2exp_si(nxt,nxt,-1);
                } else {
                    arb_set_si(nxt,neg?1:-1);
                    arb_mul_2exp_si(nxt,nxt,std::min(i,15));
                    arb_add(nxt,nxt,l,p);
                }
            }
            if(arb_equal(nxt,l)) return false;
            arb_set(l,nxt);
        }
        return false;
    }
};

bool compute(A& out,Panel& c,A& previous,const Q& x,const Q& tol,
             bool inverse,bool sq,bool lower,bool logp,int& count) {
    const int p=c.p;
    if(one_shape(c.m,c.d)){
        count=1;
        return elementary(out,c,x,inverse,sq,lower,logp);
    }
    if(inverse) {
        Target t; t.init(x,lower,logp,p);
        Inverter solver(c,t,count);
        return solver.solve(out,previous,sq,tol);
    }
    ++count;
    A u;
    arb_set_fmpq(u,x,p);
    if(!sq) arb_sqr(u,u,p);
    arb_mul_2exp_si(u,u,-1);
    Pair r;
    if(!c.eval(r,u)) return false;
    r.get(out,lower,logp,p);
    return arb_is_finite(out);
}


bool emit(Result& v,const A& y,const Q& eps,int p,int mode,bool inverse,bool logp) {
    const bool logval=!inverse && logp;
    // No support endpoint can stand in for a finite interior quantile.
    if(!arb_is_finite(y) || (logval ? !arb_is_negative(y) : !arb_is_positive(y))) return false;
    if(mode!=1 && moments::enclose(v,y,eps,p,false,logval)) return true;
    if(logval && mode!=1){
        A pos; arb_neg(pos,y);
        if(rad_density::tiny_double(v,pos,eps,p)) { v.y=-v.y; return true; }
    }
    if(!logval && !inverse && mode!=1 && rad_density::tiny_double(v,y,eps,p)) return true;
    return mode!=0 && moments::enclose(v,y,eps,p,true,logval);
}
// For W=Gamma(h,1) and u>=2^19, Markov at 1/2 gives
// Q(h,u) <= 2^32 exp(-2^18) < 2^-30001. The same bound doubled
// covers |log(1-Q)|. Preserve the exact exponent for a log upper tail.
bool remote(Result& v,const Law& m,const Q& x,bool sq,bool lower,bool logp,
            const Q& eps,int p,int mode,bool univariate=false) {
    if(!m.gauss) return false;
    A u,b,ls;
    arb_set_fmpq(u,x,p);
    if(!univariate){
        if(!sq) arb_sqr(u,u,p);
        arb_mul_2exp_si(u,u,-1);
    }
    arb_one(b); arb_mul_2exp_si(b,b,19);
    if(!arb_ge(u,b)) return false;
    if(!lower && logp){
        gaussian_log_sf(ls,m,u,p);
        if(univariate) {arb_const_log2(b,p); arb_sub(ls,ls,b,p);}
        return emit(v,ls,eps,p,mode,false,true);
    }
    if(lower && !logp){
        arb_one(b); arb_add_error_2exp_si(b,-30000);
        return emit(v,b,eps,p,mode,false,false);
    }
    if(mode==1 && !logp) return false;
    D bound,tol;
    arf_one(bound); arf_mul_2exp_si(bound,bound,-1074);
    arf_set_fmpq(tol,eps,p,ARF_RND_FLOOR);
    if(mode!=1 && arf_cmp(bound,tol)<=0){
        v.y=logp?-0.0:0.; v.e=std::numeric_limits<double>::denorm_min();
        v.state=0; v.reason=0; return true;
    }
    if(mode!=0 && logp){
        arb_zero(b); arb_add_error_2exp_si(b,-30000);
        return moments::enclose(v,b,eps,p,true,true);
    }
    return false;
}

#include "univariate.h"

Rcpp::List evaluate(const Rcpp::List& spec) {
    using Rcpp::Named;
    auto flag=[&](const char* key) {
        SEXP x=spec[key];
        required(TYPEOF(x)==LGLSXP && XLENGTH(x)==1 && !Rf_isObject(x) &&
                 Rf_getAttrib(x,R_DimSymbol)==R_NilValue && LOGICAL_ELT(x,0)!=NA_LOGICAL,
                 "Bad probability flag");
        return LOGICAL_ELT(x,0)!=0;
    };
    const Rcpp::List law=spec["law"];
    const int d=Rcpp::as<int>(spec["d"]), mode=Rcpp::as<int>(spec["mode"]);
    const bool sq=flag("squared"),logp=flag("log"),lower=flag("lower"),inv=flag("inverse");
    const Law m(law,Rcpp::as<std::string>(law["family"]),"R",d);
    const bool uni=spec.containsElementNamed("location");
    Affine affine;
    if(uni) affine.init(spec,d,sq);
    const int first=Rcpp::as<int>(spec["start"]), step=Rcpp::as<int>(spec["step"]),
              cap=Rcpp::as<int>(spec["cap"]);
    const double seconds=Rcpp::as<double>(spec["seconds"]);
    check_batch_limits(first,step,cap,mode,seconds);
    SEXP x=spec["x"],tol=spec["tol"];
    Q eps;
    required(XLENGTH(tol)==1 && read_batch_q(tol,0,eps) && fmpq_sgn(eps)>0,"Expected a positive tolerance");
    required(XLENGTH(x)<=1000000,"At most one million arguments");
    const int n=static_cast<int>(XLENGTH(x));
    Rcpp::NumericVector value(n),error(n);
    Rcpp::CharacterVector high(n,NA_STRING),radius(n,NA_STRING);
    Rcpp::IntegerVector state(n),bits(n),why(n),iter(n);
    std::map<int,std::unique_ptr<Panel>> panels;
    std::unordered_map<std::string,Result> seen;
    std::size_t used=0,total=0;
    const auto deadline=Clock::now()+std::chrono::duration_cast<Clock::duration>(
                        std::chrono::duration<double>(seconds));
    for(int i=0;i<n;++i) {
        if(!(i%64)) Rcpp::checkUserInterrupt();
        const bool inf=TYPEOF(x)==REALSXP && std::isinf(REAL_ELT(x,i));
        Q arg;
        if(!inf && !read_batch_q(x,i,arg)) Rcpp::stop("INVALID_INPUT: invalid argument at element %d",i+1);
        if(inv) {
            if(inf ? !(logp && REAL_ELT(x,i)<0) :
                  (logp ? (fmpq_sgn(arg)>0) : (fmpq_sgn(arg)<0 || fmpq_cmp_ui(arg,1)>0)))
                Rcpp::stop("INVALID_INPUT: invalid probability at element %d",i+1);
            const bool zero=logp?inf:!fmpq_sgn(arg);
            const bool one=logp?(!inf && !fmpq_sgn(arg)):!fmpq_cmp_ui(arg,1);
            if(zero || one) {
                value[i]=(lower==one)?R_PosInf:(uni?R_NegInf:0.); continue;
            }
            if(uni && !logp && fmpq_equal(arg,affine.half)){
                value[i]=affine.location; continue;
            }
        } else if(inf || (!uni && fmpq_sgn(arg)<=0)) {
            bool unit=(lower==(inf && REAL_ELT(x,i)>0));
            value[i]=logp?(unit?0:R_NegInf):(unit?1:0); continue;
        }
        if(uni && !inv && !logp && fmpq_equal(arg,affine.mu)) {
            value[i]=0.5; continue;
        }
        std::string key=fraction_text(arg);
        auto it=seen.find(key);
        Result v;
        if(it!=seen.end()) v=it->second;
        else {
            A previous; arb_indeterminate(previous);
            for(int p=first;;p=std::min(p+step,cap)) {
                if(Clock::now()>=deadline) {v.reason=3; break;}
                v.bits=p; v.iterations=0;
                if(!uni && !inv && remote(v,m,arg,sq,lower,logp,eps,p,mode)){
                    v.iterations=1; break;
                }
                if(panels.size()>=6 && !panels.count(p)) panels.clear();
                auto& panel=panels[p];
                if(!panel) panel.reset(new Panel(m,d,p,deadline));
                A y;
                v.ym.clear(); v.em.clear();
                if(uni) {
                    if(inv ? affine.inverse(v,*panel,previous,arg,lower,logp,eps,mode,p>=cap)
                           : affine.forward(v,*panel,arg,lower,logp,eps,mode)) break;
                } else if(compute(y,*panel,previous,arg,eps,inv,sq,lower,logp,v.iterations)
                   && emit(v,y,eps,p,mode,inv,logp)) break;
                v.ym.clear(); v.em.clear();
                if(p>=cap) break;
                if(((p-first)/step)%4==3) Rcpp::checkUserInterrupt();
            }
            const std::size_t bytes=key.size()+v.ym.size()+v.em.size()+sizeof(Result);
            if(v.reason!=3 && seen.size()<4096 && used+bytes<=4194304) {
                seen.emplace(key,v); used+=bytes;
            }
        }
        if(!v.ym.empty()){
            account_batch_text(total,v.ym,v.em);
            high[i]=v.ym; radius[i]=v.em;
        }
        value[i]=v.y; error[i]=v.e; state[i]=v.state; why[i]=v.reason;
        bits[i]=v.bits; iter[i]=v.iterations;
    }
    return Rcpp::List::create(Named("value")=value,Named("error")=error,
        Named("mp_value")=high,Named("mp_error")=radius,Named("state")=state,
        Named("bits")=bits,Named("why")=why,Named("iterations")=iter);
}
}}}
