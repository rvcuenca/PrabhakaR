// d = 1. The observation scatter is Omega = sigma^2. Preserve the
// signed distance as a rational until after exact centering and division.
// No intermediate result travels through an R numeric vector.
struct Affine {
    Q mu,omega,half;
    double location=0;
    void init(const Rcpp::List& spec,int d,bool sq) {
        SEXP x=spec["location"],s=spec["scatter"];
        required(d==1 && !sq && XLENGTH(x)==1 && XLENGTH(s)==1 &&
                 TYPEOF(x)==REALSXP && TYPEOF(s)==REALSXP &&
                 readq(x,0,mu) && readq(s,0,omega) && fmpq_sgn(omega)>0,
                 "Expected a univariate model with positive scatter");
        location=REAL_ELT(x,0);
        fmpq_set_si(half,1,2);
    }
    // For x!=mu, the smaller observation tail is exactly S_R(r)/2.
    bool forward(Result& v,Panel& c,const Q& x,bool lower,bool logp,
                 const Q& tol,int mode) const {
        const int p=c.p;
        v.iterations=1;
        Q delta,z;
        fmpq_sub(delta,x,mu);
        A y;
        if(!fmpq_sgn(delta)) {
            arb_const_log2(y,p); arb_neg(y,y);
            return emit(v,y,tol,p,mode,false,true);
        }
        const bool big=lower==(fmpq_sgn(delta)>0);
        fmpq_mul(z,delta,delta); fmpq_div(z,z,omega); fmpq_div_2exp(z,z,1);
        if(remote(v,c.m,z,false,big,logp,tol,p,mode,true)) return true;
        A u,t;
        arb_set_fmpq(u,z,p);
        Pair r;
        if(!c.eval(r,u)) return false;
        arb_mul_2exp_si(t,r.s,-1);
        if(big){
            if(logp) {arb_neg(t,t); arb_log1p(y,t,p);}
            else complement(y,t,p);
        } else if(logp) arb_log(y,t,p);
        else arb_set(y,t);
        return emit(v,y,tol,p,mode,false,logp);
    }

    // rho is the probability in the requested observation tail.
    // The radial upper target is 2 min(rho,1-rho). Determine the
    // side from the exact input, refining if the log comparison overlaps.
    bool target(Target& t,bool& small,const Q& x,bool logp,int p) const {
        if(!logp) {
            small=fmpq_cmp(x,half)<0;
            Q s;
            if(small) fmpq_set(s,x);
            else {fmpq_neg(s,x); fmpq_add_ui(s,s,1);}
            fmpq_mul_2exp(s,s,1);
            t.init(s,false,false,p);
        } else {
            A l,b,w,r;
            arb_set_fmpq(l,x,p); arb_const_log2(b,p); arb_add(w,l,b,p);
            small=arb_is_negative(w);
            if(!small && !arb_is_positive(w)) return false;
            if(small) {
                arb_set(t.ls,w);
                // Only the smaller tail log is used. Avoid exp(l) for
                // extremely negative l, even in arbitrary precision.
                arb_set_si(r,-1);
                if(arb_lt(w,r)){ t.left=false; return true; }
                arb_expm1(r,w,p); arb_neg(r,r);
            } else {
                // 2(1-exp(l)), and 2 exp(l)-1. Use both expm1
                // differences to retain near-unit and near-half inputs.
                arb_expm1(r,l,p); arb_neg(r,r); arb_log(t.ls,r,p);
                arb_add(t.ls,t.ls,b,p);
                arb_expm1(r,w,p);
            }
            arb_log(t.lf,r,p);
            t.left=arb_lt(t.lf,t.ls);
        }
        return arb_is_finite(t.small()) && arb_is_negative(t.small());
    }

    bool inverse(Result& v,Panel& c,A& previous,const Q& x,bool lower,bool logp,
                 const Q& tol,int mode,bool last) const {
        const int p=c.p;
        Target t;
        bool small;
        if(!target(t,small,x,logp,p)) return false;
        A scale,r,y,offset,center;
        arb_set_fmpq(scale,omega,p); arb_sqrt(scale,scale,p);
        arb_set_fmpq(center,mu,p);
        // For the Cauchy law the two quartiles are exactly mu +/- sigma.
        // In particular either can be zero, even at enormous scales.
        Q four;
        if(!logp) fmpq_mul_2exp(four,x,2);
        const bool quartile=!logp && !c.m.gauss && !c.m.beta && !c.m.linked && !c.m.ordinary &&
           fmpq_equal(c.m.a,half) && (fmpq_cmp_ui(four,1)==0 || fmpq_cmp_ui(four,3)==0);
        if(quartile) {
            arb_one(r); v.iterations=1;
        } else {
            Inverter solver(c,t,v.iterations);
            if(!solver.solve(r,previous,false,tol,&scale)) return false;
        }
        arb_mul(offset,r,scale,p);
        if(lower==small) arb_neg(offset,offset);
        arb_add(y,center,offset,p);
        if(!arb_is_finite(y)) return false;
        // A good radial interval can lose even the sign when the affine
        // displacement nearly cancels the location. Try a narrower
        // bracket before allowing an absolute-only result at the cap.
        if(!quartile && arb_rel_accuracy_bits(y)<40) {
            if(p>=192) {
                Inverter solver(c,t,v.iterations);
                if(solver.solve(r,previous,false,tol,&scale,p/2-16)) {
                    arb_mul(offset,r,scale,p);
                    if(lower==small) arb_neg(offset,offset);
                    arb_add(y,center,offset,p);
                }
            }
            if(!arb_is_finite(y) || (!last && arb_rel_accuracy_bits(y)<40))
                return false;
        }
        // Signed interval. Use the absolute-error path of the dyadic
        // verifier (no positivity or relative constraint on X).
        const bool lost=arf_get_d(arb_midref(&y.value),ARF_RND_NEAR)==location;
        if(mode!=1 && !(mode==2 && lost) &&
           moments::enclose(v,y,tol,p,false,true)) return true;
        if(mode==0 || (!last && !arb_ne(y,center))) return false;
        return moments::enclose(v,y,tol,p,true,true);
    }
};

