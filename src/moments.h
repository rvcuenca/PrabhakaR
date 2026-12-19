// Called only after deterministic validation and exact active-law reduction.
// A moment order is never rounded before the integrability tests.
namespace prabhakar { namespace { namespace moments {
void required(bool ok, const char* why) {
    if (!ok) Rcpp::stop("INVALID_INPUT: %s", why);
}
void rational(Q& out, const Rcpp::List& law, const char* field) {
    const std::string text=Rcpp::as<std::string>(law[field]);
    required(!text.empty() && text.size()<=65536 &&
             text.find_first_not_of("0123456789/")==std::string::npos &&
             fmpq_set_str(out,text.c_str(),10)==0 &&
             fmpq_is_canonical(out) && fmpq_sgn(out)>=0, "Bad reduced shape");
}
struct Law {
    Q a,b,alpha,c,h;
    const bool gauss,linked,ordinary,beta,radial,square,raw;
    Law(const Rcpp::List& law,const std::string& fam,const std::string& target,int d)
      : gauss(fam=="gaussian"),linked(fam=="linked"),ordinary(fam=="ordinary"),
        beta(fam=="beta"),radial(target=="R" || target=="R2"),
        square(target=="R2"),raw(target=="S") {
        required(d>=1 && d<=64 && (radial||raw||target=="T"),"Bad target or dimension");
        fmpq_set_si(h,d,2);
        if(gauss) return;
        rational(a,law,"a");
        required(fmpq_sgn(a)>0,"Bad a");
        if(linked){
            Q w;
            rational(w,law,"weight");
            required(fmpq_sgn(w)>0 && fmpq_cmp_ui(w,1)<0,"Bad linked weight");
            fmpq_div(c,w,a);
        } else if(beta || ordinary) {
            rational(b,law,"b");
            rational(alpha,law,"alpha");
            Q t; fmpq_mul(t,alpha,a);
            required(fmpq_sgn(alpha)>0 && (beta ? fmpq_is_one(alpha) : fmpq_cmp_ui(alpha,1)<0)
                     && fmpq_cmp(b,t)>0,"Bad ordinary or beta shape");
        } else required(fam=="student","Bad family");
    }
};
// z is the power of the precision. The gamma radial factor has power -z.
struct Row {
    Q z,az,bz,hz,link;
    bool set(const Law& m,const Q& s){
        fmpq_set(z,s);
        if(m.radial) {
            if(!m.square) fmpq_div_2exp(z,z,1);
            fmpq_neg(z,z);
            fmpq_sub(hz,m.h,z);
            if(fmpq_sgn(hz)<=0) return false;
        }
        if(!m.gauss) {
            fmpq_add(az,m.a,z);
            if(fmpq_sgn(az)<=0) return false;
            if(m.beta || m.ordinary){
                fmpq_mul(bz,m.alpha,z);
                fmpq_add(bz,m.b,bz);
            }
            if(m.linked){
                fmpq_mul(link,m.c,z);
                fmpq_add_si(link,link,1);
            }
        }
        return true;
    }
};
void rational_mean(Q& out,const Law& m){
    if(m.gauss) fmpq_one(out);
    else if(m.linked) { fmpq_add_si(out,m.c,1); fmpq_mul(out,out,m.a); }
    else if(m.beta) fmpq_div(out,m.a,m.b);
    else fmpq_set(out,m.a);
}
// Integer shifts of short rational gamma ratios. This preserves exact
// zeros of log moments, even with very small requested error bounds.
void rising(Q& out,const Q& x,slong j) {
    Q term;
    fmpq_one(out);
    for(slong i=std::min<slong>(0,j); i<std::max<slong>(0,j); ++i){
        fmpq_add_si(term,x,i);
        fmpq_mul(out,out,term);
    }
    if(j<0) fmpq_inv(out,out);
}
bool exact(Q& out,const Row& r,const Law& m) {
    fmpq_one(out);
    if(!fmpq_sgn(r.z) || (m.gauss && !m.radial) ||
       (!m.raw && !m.radial && fmpq_is_one(r.z))) return true;
    if(m.ordinary || !fmpz_is_one(fmpq_denref(&r.z.value)) ||
       fmpq_cmp_si(r.z,-32)<0 || fmpq_cmp_si(r.z,32)>0) return false;
    const slong k=fmpz_get_si(fmpq_numref(&r.z.value));
    Q q;
    if(!m.gauss){
        rising(out,m.a,k);
        if(m.linked) fmpq_mul(out,out,r.link);
        if(m.beta) {rising(q,m.b,k); fmpq_div(out,out,q);}
        if(!m.raw) {
            rational_mean(q,m);
            fmpq_pow_si(q,q,k);
            fmpq_div(out,out,q);
        }
    }
    if(m.radial) {
        rising(q,m.h,-k);
        fmpq_mul(out,out,q);
        if(k<0) fmpq_mul_2exp(out,out,-k); else fmpq_div_2exp(out,out,k);
    }
    return true;
}

void lg(A& out,const Q& x,slong p) {
    arb_set_fmpq(out,x,p);
    arb_lgamma(out,out,p);
}
struct Base {
    A la,lb,lm,lh,l2;
    Base(const Law& m,slong p) {
        if(m.radial){
            lg(lh,m.h,p);
            arb_const_log2(l2,p);
        }
        if(m.gauss) return;
        lg(la,m.a,p);
        if(m.ordinary || m.beta) lg(lb,m.b,p);
        if(m.raw) return;
        Q q;
        rational_mean(q,m); // for ordinary, start with a
        arb_set_fmpq(lm,q,p);
        arb_log(lm,lm,p);
        if(m.ordinary) {
            A t;
            fmpq_add(q,m.b,m.alpha);
            lg(t,q,p);
            arb_add(lm,lm,lb,p);
            arb_sub(lm,lm,t,p);
        }
    }
    void logarithm(A& out,const Law& m,const Row& r,slong p) const {
        A t,power;
        arb_set_fmpq(power,r.z,p);
        arb_zero(out);
        if(!m.gauss) {
            lg(out,r.az,p);
            arb_sub(out,out,la,p);
            if(m.linked) {
                arb_set_fmpq(t,r.link,p);
                arb_log(t,t,p);
                arb_add(out,out,t,p);
            } else if(m.beta || m.ordinary) {
                lg(t,r.bz,p);
                arb_sub(t,lb,t,p);
                arb_add(out,out,t,p);
            }
            if(!m.raw) arb_submul(out,power,lm,p);
        }
        if(m.radial) {
            lg(t,r.hz,p);
            arb_sub(t,t,lh,p);
            arb_add(out,out,t,p);
            arb_submul(out,power,l2,p);
        }
    }
};

// Calculate the maximum distance to both outward endpoints AFTER rounding
// the returned centre. Upward rounding is away from zero before taking abs.
struct Output {
    double y=NA_REAL, e=NA_REAL;
    std::string ym,em;
    int state=2, bits=0, reason=1; // 0 certified, 1 divergent, 2 unresolved
};
bool as_text(const D& x,std::string& s) {
    if(!arf_is_finite(x) || arf_cmpabs_2exp_si(x,200000)>0) return false;
    Z b;
    if(!arf_is_zero(x)) {
        arf_bot(b,x);
        if(fmpz_cmp_si(b,-200000)<0) return false;
    }
    Q q;
    arf_get_fmpq(q,x);
    s=fraction_text(q);
    return true;
}
// Prior and posterior rational identities share one conversion. Subtract
// one exactly before log1p so a near-unit ratio cannot round to one first.
void ratio_ball(A& y,const Q& ratio,slong p,bool logarithm) {
    if(logarithm && fmpq_cmp_ui(ratio,2)<0) {
        Q half; fmpq_set_si(half,1,2);
        if(fmpq_cmp(ratio,half)>0) {
            Q t; fmpq_sub_ui(t,ratio,1);
            arb_set_fmpq(y,t,p); arb_log1p(y,y,p);
            return;
        }
    }
    arb_set_fmpq(y,ratio,p);
    if(logarithm) arb_log(y,y,p);
}
// Absolute accuracy alone can leave a tiny logarithm with the wrong
// sign. Refine first. At the cap, include the full shift to zero when
// the enclosed sign is indeterminate.
bool refine_log(A& y,slong p,slong cap) {
    if(arb_is_zero(y) || arb_rel_accuracy_bits(y)>=48) return true;
    if(p<cap || !arb_is_finite(y)) return false;
    if(arb_contains_zero(y)) {
        A symmetric;
        arb_add_error(symmetric,y);
        arb_set(y,symmetric);
    }
    return true;
}
bool enclose(Output& v,const A& ball,const Q& tol,slong p,bool mp,bool logarithm,
             int strict_sign=0){
    if(!arb_is_finite(ball) || (!logarithm && !arb_is_positive(ball))) return false;
    D mid,lo,hi,below,above,err,limit;
    if(mp) arf_set_round(mid,arb_midref(&ball.value),p,ARF_RND_NEAR);
    else {
        const double y=arf_get_d(arb_midref(&ball.value),ARF_RND_NEAR);
        if(!std::isfinite(y) || (y==0 && !arf_is_zero(arb_midref(&ball.value)))) return false;
        arf_set_d(mid,y);
    }
    arb_get_interval_arf(lo,hi,ball,p);
    arf_sub(below,mid,lo,p,ARF_RND_UP);
    arf_sub(above,hi,mid,p,ARF_RND_UP);
    arf_abs(below,below); arf_abs(above,above);
    arf_set(err,arf_cmp(below,above)>0?below:above);
    if(!mp) {
        double e=arf_get_d(err,ARF_RND_CEIL);
        if(!std::isfinite(e)) return false;
        D check; arf_set_d(check,e);
        if(arf_cmp(check,err)<0) return false;
        arf_set(err,check);
    }
    arf_set_fmpq(limit,tol,p+8,ARF_RND_FLOOR);
    if(!arf_is_finite(err) || arf_cmp(err,limit)>0) return false;
    // When strict Jensen applies, require even the exported, rounded
    // interval to lie on the correct side of zero.
    if(strict_sign && (arf_sgn(mid)!=strict_sign || arf_cmpabs(mid,err)<=0)) return false;
    // Avoid accepting a useless relative enclosure merely because a
    // positive linear moment is smaller than the absolute tolerance.
    if(!logarithm) {
        arf_mul_2exp_si(limit,mid,-40);
        if(arf_sgn(mid)<=0 || arf_cmp(err,limit)>0) return false;
    }
    if(mp) {
        if(!as_text(mid,v.ym) || !as_text(err,v.em)) return false;
    } else {
        v.y=arf_get_d(mid,ARF_RND_NEAR);
        v.e=arf_get_d(err,ARF_RND_NEAR);
    }
    v.state=0; v.reason=0;
    return true;
}

Rcpp::List evaluate(const Rcpp::List& spec) {
    const Rcpp::List law=spec["law"];
    const std::string family=Rcpp::as<std::string>(law["family"]);
    const Law m(law,family,Rcpp::as<std::string>(spec["target"]),Rcpp::as<int>(spec["d"]));
    SEXP x=spec["order"], tol=spec["tol"];
    const int first=Rcpp::as<int>(spec["start"]), step=Rcpp::as<int>(spec["step"]),
              cap=Rcpp::as<int>(spec["cap"]), mode=Rcpp::as<int>(spec["mode"]);
    const bool logarithm=Rcpp::as<bool>(spec["log"]);
    const double seconds=Rcpp::as<double>(spec["seconds"]);
    check_batch_limits(first,step,cap,mode,seconds);
    Q eps;
    required(XLENGTH(tol)==1 && read_batch_q(tol,0,eps) && fmpq_sgn(eps)>0,"Expected a positive scalar tolerance");
    required(XLENGTH(x)<=1000000,"At most one million orders");
    const int n=static_cast<int>(XLENGTH(x));
    Rcpp::NumericVector val(n),bound(n);
    Rcpp::IntegerVector state(n),bits(n),why(n);
    Rcpp::CharacterVector vm(n,NA_STRING),em(n,NA_STRING);
    std::map<int,std::unique_ptr<Base>> constants;
    // Bounded cache for a single request. Do not retain user inputs across calls.
    std::unordered_map<std::string, Output> seen;
    std::size_t occupied=0, total=0;
    const auto start=Clock::now();
    const auto expired=[&](){return std::chrono::duration<double>(Clock::now()-start).count()>seconds;};
    for(int i=0;i<n;++i) {
        if(!(i%128)) Rcpp::checkUserInterrupt();
        Q s;
        if(!read_batch_q(x,i,s)) Rcpp::stop("INVALID_INPUT: invalid real order at element %d",i+1);
        const std::string key=fraction_text(s);
        const auto hit=seen.find(key);
        Output v;
        if(hit!=seen.end()) v=hit->second;
        else {
            Row r;
            if(!r.set(m,s)){
                v.state=1; v.reason=2; v.y=R_PosInf;
            } else {
                Q ratio;
                const bool simple=exact(ratio,r,m);
                int sign=0;
                if(logarithm && !m.gauss && !m.raw && !m.radial &&
                   !fmpq_is_zero(r.z) && !fmpq_is_one(r.z))
                    sign=(fmpq_sgn(r.z)<0 || fmpq_cmp_ui(r.z,1)>0) ? 1 : -1;
                for(int p=first;;p=std::min(cap,p+step)){
                    if(expired()) {v.reason=3; break;}
                    v.bits=p;
                    A ball;
                    if(simple) {
                        ratio_ball(ball,ratio,p,logarithm);
                    } else {
                        auto& base=constants[p];
                        if(!base) base.reset(new Base(m,p));
                        base->logarithm(ball,m,r,p);
                        if(!logarithm) {
                            if(!arb_is_finite(ball) || arf_cmpabs_2exp_si(arb_midref(&ball.value),19)>0) {
                                if(arb_is_finite(ball) && arb_rel_accuracy_bits(ball)>4) break;
                                if(p==cap) break;
                                continue;
                            }
                            arb_exp(ball,ball,p);
                        }
                    }
                    if(!logarithm || refine_log(ball,p,cap)) {
                        if(mode!=1 && enclose(v,ball,eps,p,false,logarithm,sign)) break;
                        if(mode!=0 && enclose(v,ball,eps,p,true,logarithm,sign)) break;
                    }
                    v.ym.clear(); v.em.clear();
                    if(p==cap) break;
                    if((p-first)/step%8==7) Rcpp::checkUserInterrupt();
                    if(constants.size()>64) constants.clear();
                }
            }
            std::size_t bytes=key.size()+v.ym.size()+v.em.size()+sizeof(Output);
            if(v.reason!=3 && seen.size()<4096 && occupied+bytes<=4194304){
                seen.emplace(key,v);
                occupied+=bytes;
            }
        }
        if(!v.ym.empty()){
            account_batch_text(total,v.ym,v.em);
            vm[i]=v.ym; em[i]=v.em;
        }
        val[i]=v.y; bound[i]=v.e;
        state[i]=v.state; why[i]=v.reason; bits[i]=v.bits;
    }
    using Rcpp::Named;
    return Rcpp::List::create(Named("value")=val,Named("error")=bound,
        Named("mp_value")=vm,Named("mp_error")=em,Named("state")=state,
        Named("why")=why,Named("bits")=bits);
}
}}}

