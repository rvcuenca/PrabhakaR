// Standardized radius and squared radius. Every approximation remains an
// Arb enclosure until the *requested* density has its final Jacobian.
namespace prabhakar { namespace { namespace rad_density {
using moments::Output;
using moments::Law;
using moments::required;
using moments::lg;
using Time = Clock::time_point;

// log Gamma(x+s) - log Gamma(x) with exact x>0 and 0<=s<=32.
// For enormous x, subtracting two log-gammas can destroy every bit.
// Split s=n+t. Log convexity gives, for 0<=t<1,
// x^t (1+t/x)^(t-1) <= Gamma(x+t)/Gamma(x) <= x^t.
// The remaining n factors are evaluated as a rising factorial.
void log_shift(A& out,const Q& x,const Q& s,int p){
    Q arg;
    A z,t,r;
    arb_set_fmpq(z,x,p);
    if(fmpq_cmp_ui(s,1)==0) { arb_log(out,z,p); return; }
    if(arf_cmpabs_2exp_si(arb_midref(&z.value),p/2)<0) {
        fmpq_add(arg,x,s); lg(out,arg,p);
        arb_lgamma(t,z,p); arb_sub(out,out,t,p);
        return;
    }
    fmpq_set(arg,s);
    unsigned int n=0;
    while(fmpq_cmp_ui(arg,1)>=0) {fmpq_sub_ui(arg,arg,1); ++n;}
    arb_set_fmpq(t,arg,p);
    arb_log(out,z,p); arb_mul(out,out,t,p);
    if(!fmpq_is_zero(arg)) {
        arb_div(r,t,z,p); arb_log1p(r,r,p);
        A tminus,lo; arb_sub_ui(tminus,t,1,p);
        arb_mul(lo,tminus,r,p); arb_add(lo,out,lo,p);
        arb_union(out,out,lo,p);
    }
    if(n){
        arb_add(r,z,t,p); arb_rising_ui(r,r,n,p);
        arb_log(r,r,p); arb_add(out,out,r,p);
    }
}


struct Panel {
    int bits;
    const Law& m;
    const bool square;
    const Time deadline;
    Q order, shifted, rate;
    A base, exponent, g, lower, upper, mean, loggamma, rise, gamma;
    Input in;
    P coeff;
    int degree=0;
    bool usable=true;
    std::map<int,std::unique_ptr<PreparedMesh>> plans;
    // Kernel alone for a posterior transform, with the original raw
    // mean and exact tilted parameters. Avoid radial normalization and
    // any artificial dimension restriction on the shifted order.
    Panel(const Law& model,const Q& shape,const Q& scale,const A& raw_mean,
          int p,Time stop): bits(p),m(model),square(false),deadline(stop) {
        fmpq_set(order,shape); fmpq_set(shifted,scale);
        fmpq_set(in.a,m.alpha); fmpq_set(in.b,shifted); fmpq_set(in.g,order);
        required(in.prepare_shape() && fmpq_sgn(in.delta)>0,"Invalid tilted shape");
        in.balls(p);
        arb_set_fmpq(g,order,p); arb_set(mean,raw_mean);
        lg(loggamma,shifted,p);
        arb_one(rise); arb_poly_set_coeff_arb(coeff,0,rise);
    }
    Panel(const Law& model,int d,bool sq,int p,Time stop):
        bits(p),m(model),square(sq),deadline(stop) {
        A t,h,log2;
        arb_const_log2(log2,p);
        arb_set_fmpq(h,m.h,p);
        arb_set_si(exponent,square?d-2:d-1);
        if(square) arb_mul_2exp_si(exponent,exponent,-1);
        // r^(d-1) 2^(1-h)/Gamma(h) or y^(h-1) 2^(-h)/Gamma(h).
        lg(base,m.h,p); arb_neg(base,base);
        arb_submul(base,h,log2,p);
        if(!square) arb_add(base,base,log2,p);
        if(m.gauss) return;
        Q w,tq;
        fmpq_add(order,m.a,m.h); arb_set_fmpq(g,order,p);
        log_shift(t,m.a,m.h,p); arb_add(base,base,t,p);
        if(!m.ordinary && !m.beta) {
            if(m.linked) fmpq_mul(w,m.a,m.c);
            fmpq_add(rate,m.a,w);
            arb_set_fmpq(t,rate,p); arb_log(t,t,p);
            arb_submul(base,h,t,p);
            if(m.linked) {
                fmpq_one(tq); fmpq_sub(tq,tq,w);
                arb_set_fmpq(lower,tq,p);
                fmpq_mul(tq,m.c,order); arb_set_fmpq(upper,tq,p);
            }
            return;
        }
        fmpq_mul(shifted,m.alpha,m.h); fmpq_add(shifted,shifted,m.b);
        fmpq_set(in.a,m.alpha); fmpq_set(in.b,shifted); fmpq_set(in.g,order);
        required(in.prepare_shape() && fmpq_sgn(in.delta)>0,"Invalid kernel parameters");
        in.balls(p);
        A lm;
        lg(loggamma,shifted,p);
        if(m.beta) {
            fmpq_div(tq,m.a,m.b);
            arb_set_fmpq(mean,tq,p); arb_log(lm,mean,p);
        } else {
            arb_set_fmpq(lm,m.a,p); arb_log(lm,lm,p);
            log_shift(t,m.b,m.alpha,p); arb_sub(lm,lm,t,p);
            if(arb_is_finite(lm) && arf_cmpabs_2exp_si(arb_midref(&lm.value),19)<0)
                arb_exp(mean,lm,p);
        }
        // The remaining kernel is Gamma(shifted) E^order_{alpha,shifted}.
        fmpq_mul(tq,m.alpha,m.h); log_shift(t,m.b,tq,p);
        arb_sub(base,base,t,p);
        arb_submul(base,h,lm,p);
        arb_one(rise);
        arb_poly_set_coeff_arb(coeff,0,rise);
    }
    bool accurate(const A& v) const {
        return arb_is_positive(v) && arb_rel_accuracy_bits(v)>=std::min(1280,bits/2);
    }
    // For the positive representing measure, integrated even/odd Taylor
    // polynomials bound exp(-z S) globally. Coefficients are per call.
    bool series(A& out) {
        const int p=bits;
        A neg,even,odd,term,t,w;
        arb_neg(neg,in.xx);
        if(!usable) return false;
        const bool large=fmpq_cmp_ui(shifted,4096)>0;
        if(!degree && !large) arb_gamma(gamma,in.bb,p);
        const int cap=p<=128 ? 128 : p<=256 ? 256 : std::min(2048,2*p);
        for(int n : {12,32,64,128,256,512,1024,2048}) {
            if(n>cap || Clock::now()>=deadline) break;
            while(degree<n+1) {
                arb_add_ui(t,g,degree,p); ++degree;
                arb_mul(rise,rise,t,p); arb_div_ui(rise,rise,degree,p);
                if(large) {
                    Q arg;
                    fmpq_mul_ui(arg,m.alpha,degree-1);
                    fmpq_add(arg,arg,shifted);
                    log_shift(t,arg,m.alpha,p); arb_neg(t,t); arb_exp(t,t,p);
                    arb_mul(rise,rise,t,p); arb_set(w,rise);
                } else {
                    arb_mul_ui(t,in.aa,degree,p); arb_add(t,t,in.bb,p);
                    arb_rgamma(w,t,p); arb_mul(w,w,gamma,p); arb_mul(w,w,rise,p);
                }
                if(!arb_is_finite(w) || arb_is_zero(w)) { usable=false; return false; }
                arb_poly_set_coeff_arb(coeff,degree,w);
            }
            arb_poly_get_coeff_arb(t,coeff,n+1);
            arb_pow_ui(term,in.xx,n+1,p); arb_mul(term,term,t,p);
            if(!arb_is_finite(term)) break;
            if(arf_cmpabs_2exp_si(arb_midref(&term.value),-std::min(1280,p/2)+3)>0)
                continue;
            // Evaluate the degree-n prefix without modifying cached coefficients.
            if(coeff.value.length<n+2) return false;
            arb_poly_struct prefix=coeff.value;
            prefix.length=n+1;
            arb_poly_evaluate(even,&prefix,neg,p);
            arb_sub(odd,even,term,p);
            if(!arb_is_finite(even) || !arb_is_finite(odd)) return false;
            arb_union(out,odd,even,p);
            if(accurate(out)) return true;
            if(!arb_is_positive(even)) break;
        }
        return false;
    }
    // Principal rays at +/-2*pi/3 and unit connecting arc. For m-term
    // Taylor remainder of (1+t^alpha/z)^(-g), the segment stays at
    // distance >= sqrt(3)/2 from zero. For r>=1 use r^(alpha*m-delta)
    // <= r^m, and integrate exp(-r/2) r^m on [0,infinity).
    bool rays(A& out) {
        int p=bits;
        A inv,c,sum,tmp,term,err,fac,angle,adj;
        arb_inv(inv,in.xx,p); arb_one(c);
        arb_set_ui(angle,7); arb_div_ui(angle,angle,6,p);
        arb_pow(adj,angle,g,p);
        const unsigned cap=(p<=128 ? 32: p<=256 ? 64:128);
        for(unsigned j=0;j<cap;++j) {
            if(!(j%8) && Clock::now()>=deadline) return false;
            Q s;
            fmpq_mul_ui(s,m.alpha,j); fmpq_sub(s,in.delta,s);
            large_ray_rgamma(term,s,j,in.pi,p);
            arb_mul(term,term,c,p);
            if(j%2) arb_sub(sum,sum,term,p); else arb_add(sum,sum,term,p);
            const unsigned k=j+1;
            arb_add_ui(tmp,g,j,p); arb_mul(c,c,tmp,p);
            arb_mul(c,c,inv,p); arb_div_ui(c,c,k,p);
            if(k!=2 && k!=4 && k%8) continue;
            arb_fac_ui(fac,k,p); arb_mul_2exp_si(fac,fac,k+1);
            arb_div_ui(fac,fac,3,p); arb_add_ui(fac,fac,2,p);
            arb_pow_ui(err,angle,k,p); arb_mul(err,err,adj,p);
            arb_mul(err,err,c,p); arb_mul(err,err,fac,p);
            arb_set(tmp,sum); arb_add_error(tmp,err);
            if(!accurate(tmp)) continue;
            arb_log(out,tmp,p); arb_log(term,in.xx,p);
            arb_submul(out,g,term,p);
            arb_add(out,out,loggamma,p);
            return arb_is_finite(out);
        }
        return false;
    }
    bool quadrature(A& out) {
        // Reuse the verified parabolic contour. Both the quadrature sum
        // and the x-dependent error bound see the full ball for z=u/m.
        const int p=bits;
        for(int n : {28,48,80,128,208,320,400,640,960,1440}) {
            if(Clock::now()>=deadline || n>std::max(208,2*p)) break;
            Mesh mesh; mesh.n=n; mesh.N=(3*n+4)/5;
            fmpq_set_si(mesh.mu,n,5); fmpq_set_si(mesh.h,9,2*n);
            fmpq_set_si(mesh.dp,3,4); fmpq_set_si(mesh.dm,5,2);
            A err,val;
            if(!contour_error(err,in,mesh,p)) continue;
            auto& plan=plans[n];
            if(!plan) {
                plan=std::make_unique<PreparedMesh>(mesh,p);
                if(!prepare_mesh(*plan,in,mesh,p,deadline)) { plan.reset(); continue; }
            }
            if(!contour_sum(val,in,*plan,p,deadline)) continue;
            arb_add_error(val,err);
            if(!accurate(val)) continue;
            arb_log(out,val,p); arb_add(out,out,loggamma,p);
            return arb_is_finite(out);
        }
        return false;
    }
    bool kernel(A& out,const A& u) {
        if(!arb_is_positive(mean)) return false;
        arb_div(in.xx,u,mean,bits);
        if(!arb_is_positive(in.xx)) return false;
        const double z=arf_get_d(arb_midref(&in.xx.value),ARF_RND_NEAR);
        // Only method selection uses binary64. No point estimate of m
        // or of the argument enters the bounds.
        if(z>=64 && fmpq_cmp_ui(order,4096)<=0 && fmpq_cmp_ui(shifted,4096)<=0 &&
           rays(out)) return true;
        A k,t;
        if(m.beta && z<=16384 && fmpq_cmp_ui(shifted,4096)<=0) {
            arb_neg(t,in.xx);
            arb_hypgeom_1f1(k,g,in.bb,t,0,bits);
            if(accurate(k)) { arb_log(out,k,bits); return true; }
        }
        if(z<=std::max(8.0,std::min(256.0,bits/8.0)) && series(k)) {
            arb_log(out,k,bits); return true;
        }
        if(fmpq_cmp_ui(order,4096)>0 || fmpq_cmp_ui(shifted,4096)>0 ||
           bits>8192) return false;
        return quadrature(out);
    }
    bool log_density(A& out,const Q& x,const Q& q) {
        const int p=bits;
        A t,u;
        arb_set(out,base);
        if(!fmpq_is_zero(x) && !arb_is_zero(exponent)) {
            arb_set_fmpq(t,x,p); arb_log(t,t,p); arb_addmul(out,exponent,t,p);
        }
        if(m.gauss) {
            arb_set_fmpq(u,q,p); arb_sub(out,out,u,p);
        } else if(m.ordinary || m.beta) {
            if(!fmpq_is_zero(q)){
                arb_set_fmpq(u,q,p);
                if(!kernel(t,u)) return false;
                arb_add(out,out,t,p);
            }
        } else {
            Q s; fmpq_div(s,q,rate);
            arb_set_fmpq(u,s,p); arb_log1p(t,u,p); arb_submul(out,g,t,p);
            if(m.linked) {
                arb_add_ui(u,u,1,p); arb_div(t,upper,u,p);
                arb_add(t,t,lower,p); arb_log(t,t,p); arb_add(out,out,t,p);
            }
        }
        return arb_is_finite(out);
    }
};

// Resolve subnormal binary64 results from the exact outward endpoints.
// A rounded zero requires an upper endpoint no larger than half a quantum.
bool tiny_double(Output& v,const A& value,const Q& tol,int p) {
    if(!arb_is_positive(value)) return false;
    D lo,hi,mid,below,above,bound,limit;
    arb_get_interval_arf(lo,hi,value,p);
    if(arf_cmp_2exp_si(hi,-981)>0 || arf_sgn(lo)<0) return false;
    const double y=arf_get_d(arb_midref(&value.value),ARF_RND_NEAR);
    if(y==0 && arf_cmp_2exp_si(hi,-1075)>0) return false;
    arf_set_d(mid,y);
    arf_sub(below,mid,lo,p,ARF_RND_UP); arf_abs(below,below);
    arf_sub(above,hi,mid,p,ARF_RND_UP); arf_abs(above,above);
    const double e=arf_get_d(arf_cmp(below,above)>0?below:above,ARF_RND_CEIL);
    arf_set_d(bound,e); arf_set_fmpq(limit,tol,p+8,ARF_RND_FLOOR);
    if(!std::isfinite(e) || arf_cmp(bound,below)<0 || arf_cmp(bound,above)<0 ||
       arf_cmp(bound,limit)>0 || arf_cmp_2exp_si(bound,-1074)>0) return false;
    v.y=y; v.e=e; v.state=0; v.reason=0;
    return true;
}
bool finish(Output& v,A& value,const Q& tol,int p,int mode,bool log) {
    if(!log) {
        if(mode!=1 && arb_is_negative(value)) {
            D hi; arb_get_ubound_arf(hi,value,p);
            if(arf_cmp_si(hi,-800)<0) {
                D quantum,t;
                arf_one(quantum); arf_mul_2exp_si(quantum,quantum,-1074);
                arf_set_fmpq(t,tol,p+8,ARF_RND_FLOOR);
                if(arf_cmp(quantum,t)<=0) {
                    v.state=0;v.reason=0;v.y=0;v.e=std::numeric_limits<double>::denorm_min();
                    return true;
                }
            }
        }
        if(arf_cmpabs_2exp_si(arb_midref(&value.value),19)>0) return false;
        arb_exp(value,value,p);
    }
    if(mode!=1 && moments::enclose(v,value,tol,p,false,log)) return true;
    if(mode!=1 && !log && tiny_double(v,value,tol,p)) return true;
    if(mode!=0 && moments::enclose(v,value,tol,p,true,log)) return true;
    v.ym.clear(); v.em.clear();
    return false;
}
Rcpp::List evaluate(const Rcpp::List& spec) {
    using Rcpp::Named;
    auto boolean=[&](const char* key) {
        SEXP x=spec[key];
        required(TYPEOF(x)==LGLSXP && XLENGTH(x)==1 && !Rf_isObject(x) &&
                 Rf_getAttrib(x,R_DimSymbol)==R_NilValue && LOGICAL_ELT(x,0)!=NA_LOGICAL,
                 "Bad density flag");
        return LOGICAL_ELT(x,0)!=0;
    };
    const Rcpp::List law=spec["law"];
    const int d=Rcpp::as<int>(spec["d"]), mode=Rcpp::as<int>(spec["mode"]);
    const bool sq=boolean("squared"), log=boolean("log");
    const Law m(law,Rcpp::as<std::string>(law["family"]),"R",d);
    const int first=Rcpp::as<int>(spec["start"]), step=Rcpp::as<int>(spec["step"]),
              cap=Rcpp::as<int>(spec["cap"]);
    const double seconds=Rcpp::as<double>(spec["seconds"]);
    check_batch_limits(first,step,cap,mode,seconds);
    SEXP x=spec["x"],tol=spec["tol"];
    Q eps;
    required(XLENGTH(tol)==1 && read_batch_q(tol,0,eps) && fmpq_sgn(eps)>0,"Expected a positive tolerance");
    required(XLENGTH(x)<=1000000,"At most one million density arguments");
    const int n=static_cast<int>(XLENGTH(x));
    Rcpp::NumericVector value(n),error(n);
    Rcpp::CharacterVector high(n,NA_STRING),radius(n,NA_STRING);
    Rcpp::IntegerVector state(n),bits(n),why(n);
    std::map<int,std::unique_ptr<Panel>> panels;
    std::unordered_map<std::string,Output> seen;
    std::size_t used=0,total=0;
    const auto deadline=Clock::now()+std::chrono::duration_cast<Clock::duration>(
                        std::chrono::duration<double>(seconds));
    for(int i=0;i<n;++i) {
        if(!(i%64)) Rcpp::checkUserInterrupt();
        const bool inf=TYPEOF(x)==REALSXP && std::isinf(REAL_ELT(x,i));
        Q arg,q;
        if(!inf && !read_batch_q(x,i,arg)) Rcpp::stop("INVALID_INPUT: invalid radial argument at element %d",i+1);
        const bool zero=fmpq_is_zero(arg);
        if(inf || fmpq_sgn(arg)<0 || (zero && d>(sq?2:1))) {
            value[i]=log ? R_NegInf : 0; continue;
        }
        if(zero && sq && d==1) { value[i]=R_PosInf; continue; }
        if(zero && sq && !log) { value[i]=0.5; continue; }
        std::string key=fraction_text(arg);
        auto it=seen.find(key);
        Output v;
        if(it!=seen.end()) v=it->second;
        else {
            if(sq) fmpq_set(q,arg); else fmpq_mul(q,arg,arg);
            fmpq_div_2exp(q,q,1);
            for(int p=first;;p=std::min(p+step,cap)) {
                if(Clock::now()>=deadline) {v.reason=3; break;}
                v.bits=p;
                A y;
                if(zero && sq) {
                    // h=1 and E[T]=1 for every represented law.
                    arb_const_log2(y,p); arb_neg(y,y);
                    if(finish(v,y,eps,p,mode,true)) break;
                } else {
                    if(panels.size()>=6 && !panels.count(p)) panels.clear();
                    auto& panel=panels[p];
                    if(!panel) panel=std::make_unique<Panel>(m,d,sq,p,deadline);
                    if(panel->log_density(y,arg,q) && finish(v,y,eps,p,mode,log)) break;
                }
                if(p>=cap) break;
                if(((p-first)/step)%4==3) Rcpp::checkUserInterrupt();
            }
            const std::size_t bytes=key.size()+v.ym.size()+v.em.size()+sizeof(Output);
            if(v.reason!=3 && seen.size()<4096 && used+bytes<=4194304) {
                seen.emplace(key,v); used+=bytes;
            }
        }
        if(!v.ym.empty()){
            account_batch_text(total,v.ym,v.em);
            high[i]=v.ym; radius[i]=v.em;
        }
        value[i]=v.y; error[i]=v.e; state[i]=v.state; why[i]=v.reason; bits[i]=v.bits;
    }
    return Rcpp::List::create(Named("value")=value,Named("error")=error,
        Named("mp_value")=high,Named("mp_error")=radius,Named("state")=state,
        Named("bits")=bits,Named("why")=why);
}
}}}
