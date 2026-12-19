// Included by core.cpp after the 9012 jet, contour and model definitions.
namespace fused9013 {
using sj::Real;
using sj::Jet;
using Raw=std::array<Real,15>;
using Full=std::array<Real,30>;

inline bool active(int stratum,int i) {
    return stratum>0 && (i==0 || stratum==4 ||
                         (stratum==2 && i==2) || (stratum==3 && i==1));
}
inline bool wanted(int s,int order,int j) {
    if(j>=15) j-=15;
    if(j<3) return true;
    if(j<9) return order>=1 && active(s,(j-3)%3);
    return order==2 && active(s,sj::left[j-9]) && active(s,sj::right[j-9]);
}

// Radius-independent normalized log moment and its rho derivatives.
// Keys compare the entire Arb input balls; no midpoint matching or
// approximate boundary recognition enters a certified calculation.
struct ElementaryPlan {
    Real rho,c,s,one,g,ig,z,zr,zrr,K,Kr,Krr;
    int dimension,stratum,order;
    slong bits;
    ElementaryPlan(const Real& r,const Real& v,int d,int family,int requested)
      : rho(r),c(v),s(Real(r.bits,d)/Real(r.bits,2)),one(r.bits,1),
        g(one+c),ig(one/g),dimension(d),stratum(family),order(requested),bits(r.bits) {
        const Real a=one/r;
        z=a+s; zr=-(a*a); zrr=-(Real(bits,2)*a*zr);
        if(d%2==0) {
            // Gamma(a+s)/(Gamma(a) a^s) = prod_k (1+k*rho).
            K=Kr=Krr=Real(bits);
            for(int j=1;j<d/2;++j) {
                const Real k(bits,j),term=k*r;
                Real f(bits); arb_log1p(f,term,bits); K=K+f;
                if(order>0) {
                    const Real derivative=k/(one+term);
                    Kr=Kr+derivative;
                    if(order==2) Krr=Krr-derivative*derivative;
                }
            }
        } else if(order==0) {
            K=sj::log_gamma(z)-sj::log_gamma(a)-s*sj::logarithm(a);
        } else {
            const Jet aj=sj::inverse(Jet(r,0));
            const Jet k=sj::lgamma_jet(aj+Jet(s))-sj::lgamma_jet(aj)-
                        sj::scale(sj::log_jet(aj),s);
            K=k.val; Kr=k.g[0]; Krr=k.h[0];
        }
        Real lc(bits); arb_log1p(lc,c,bits); K=K-s*lc;
    }
    bool matches(const Real& r,const Real& v,int d,int family,int requested) const {
        return dimension==d && stratum==family && order==requested && bits==r.bits &&
               arb_equal(rho,r) && arb_equal(c,v);
    }
};
inline thread_local std::unique_ptr<ElementaryPlan> elementary_plan;

// Tilted consecutive gamma shapes have the same rate. The formulas below
// differentiate their normalized mixture directly in its one or two free
// coordinates. In particular, variance is assembled from conditional moments.
inline bool elementary(Full& out,const Real& rho,const Real& v,const Real& q,
                       int d,int stratum,int order) {
    const slong p=q.bits;
    const Real one(p,1),two(p,2);
    if(stratum==0) {
        out[15]=-q;
        out[0]=out[1]=out[2]=sj::exponential(-q);
        out[16]=one; out[17]=Real(p);
        return true;
    }
    if(!elementary_plan || !elementary_plan->matches(rho,v,d,stratum,order))
        elementary_plan=std::make_unique<ElementaryPlan>(rho,v,d,stratum,order);
    const auto& sh=*elementary_plan;
    const Real& s=sh.s;
    const Real qr=q*rho, den=sh.g+qr, inv=one/den, ar=q*inv;
    if(!arb_is_positive(den)) return false;
    Real A(p); arb_log1p(A,qr*sh.ig,p);
    const Real base=(one+s*rho)*inv;
    Real L=sh.K-sh.z*A,w=base,nu=rho*base*inv;
    Real Lr(p),Lrr(p),wr(p),Lc(p),Lrc(p),Lcc(p),wc(p);
    if(order>0) {
        Lr=sh.Kr-sh.zr*A-sh.z*ar;
        wr=(s-q*base)*inv;
        if(order==2) Lrr=sh.Krr-sh.zrr*A-two*sh.zr*ar+sh.z*ar*ar;
    }
    if(stratum==2) {
        const Real& c=sh.c;
        const Real D=(s*sh.g-q)*inv, W=one+c*D;
        if(!arb_is_positive(W)) return false;
        const Real iw=one/W, C=c*sh.g*inv*iw, t=sh.z*C;
        Real lw(p); arb_log1p(lw,c*D,p);
        L=L+lw; w=base*(one+C);
        const Real ih=rho*inv;
        nu=(sh.z+t+t*(one-t))*ih*ih;
        if(order>0) {
            const Real dr=-D*ar, dc=(s-D)*inv;
            const Real U=c*dr*iw,V=(D+c*dc)*iw;
            const Real ac=-qr*inv*sh.ig;
            Lr=Lr+U; Lc=-s*sh.ig-sh.z*ac+V;
            wr=wr*(one+C)-base*C*(ar+U);
            wc=-base*inv*(one+C)+base*((one+two*c)*inv*iw-C*(inv+V));
            if(order==2) {
                Lrr=Lrr-two*c*ar*dr*iw-U*U;
                Lrc=-sh.zr*ac+sh.z*ar*inv+(dr-c*(dr+q*dc)*inv)*iw-U*V;
                Lcc=s*sh.ig*sh.ig-sh.z*(sh.ig*sh.ig-inv*inv)+
                    two*dc*(one-c*inv)*iw-V*V;
            }
        }
    }
    const Real f=sj::exponential(L);
    out[0]=f; out[1]=f*w; out[2]=f*(w*w+nu);
    out[15]=L; out[16]=w; out[17]=nu;
    if(order>0) {
        out[3]=f*Lr; out[6]=out[1]*Lr+f*wr; out[18]=Lr; out[21]=wr;
        if(stratum==2) {
            out[5]=f*Lc; out[8]=out[1]*Lc+f*wc; out[20]=Lc; out[23]=wc;
        }
        if(order==2) {
            out[9]=f*(Lrr+Lr*Lr); out[24]=-Lrr;
            if(stratum==2) {
                out[11]=f*(Lrc+Lr*Lc); out[14]=f*(Lcc+Lc*Lc);
                out[26]=-Lrc; out[29]=-Lcc;
            }
        }
    }
    return true;
}

// Immutable after build. The guard compares complete input balls, precision,
// order and cap. Coefficients have the same first 12 columns as the legacy
// derivative table; the three additional value columns have independent tails.
struct Series {
    Real rho,u,v,radius;
    int dimension,order,degree=0;
    slong bits;
    bool fast_ready=false;
    std::vector<Raw> coef;
    std::array<Real,5> tail; // value 0..2, derivative orders p and p+1
    sj::FastHornerFor<15> fast;
    Series(const Real& r,const Real& x,const Real& y,const Real& end,int d,int ord)
        : rho(r),u(x),v(y),radius(end),dimension(d),order(ord),bits(r.bits) {}
    bool covers(const Real& r,const Real& x,const Real& y,const Real& end,int d,
                int ord,int cap) const {
        return bits==r.bits && dimension==d && order==ord && degree<=cap &&
            arb_equal(rho,r) && arb_equal(u,x) && arb_equal(v,y) && arb_le(end,radius);
    }
    const Real& remainder(unsigned j) const {
        if(j>=12) return tail[j-12];
        return tail[j>=3 && j<6 ? 4 : 3];
    }
    // A rational value of alpha allows a shift in the special function
    // argument at the evaluation point. Its derivatives are NOT constant.
    // Update the three scalar functions, then compose with the current jet.
    struct GammaTriplet {
        Real value,psi,tri;
        Jet at(const Jet& y,int shift) {
            const slong p=y.val.bits;
            if(!shift) {
                const Jet tmp=sj::lgamma_jet(Jet(y.val,0));
                value=tmp.val; psi=tmp.g[0]; tri=tmp.h[0];
            } else {
                for(int j=shift;j>0;--j) {
                    Real base=y.val-Real(p,j);
                    if(!arb_is_positive(base)) return at(y,0);
                    Real inv=Real(p,1)/base;
                    value=value+sj::logarithm(base);
                    psi=psi+inv;
                    tri=tri-inv*inv;
                }
            }
            return sj::compose(y,value,psi,tri);
        }
    };
    bool build(const Real& target,int cap,bool shared=false,int stride=0,int rise=0,
               Clock::time_point deadline=Clock::time_point::max()) {
        const sj::Shape sh(rho,u,v,dimension,bits);
        if(!arb_is_positive(sh.a.val) || !arb_is_positive(sh.b.val) ||
           !arb_is_positive(sh.alpha.val)) return false;
        auto fits=[&](int n) {
            for(int j=0;j<3;++j)
                if(!sh.tail_bound(tail[j],sh.half+Real(bits,j),n,radius,0) ||
                   !arb_lt(tail[j],target)) return false;
            if(order==0) return true;
            return sh.tail_bound(tail[3],sh.half,n,radius,order) &&
                   arb_lt(tail[3],target) &&
                   sh.tail_bound(tail[4],sh.half+sh.one,n,radius,1) &&
                   arb_lt(tail[4],target);
        };
        int n=1;
        if(!arb_is_zero(radius)) {
            if(!fits(cap)) return false;
            int lo=0;
            if(shared) n=std::min(cap,32);
            while(n<cap && !fits(n)) {
                lo=n;
                n=std::min(cap,shared ? n+n/2 : 2*n);
            }
            // Coarse length selection saves tail tests. The last fits()
            // still validates every one of the five required bounds.
            while(n-lo>(shared ? 12:1)) {
                int k=lo+(n-lo)/2;
                if(fits(k)) n=k; else lo=k;
            }
            if(!fits(n)) return false;
        }
        if(double(n)*15*(sizeof(Real)+double(bits)/8+48)>128.*1024*1024) return false;
        degree=n; coef.resize(n);
        Jet top=sh.a+Jet(sh.half), lg_top=sj::lgamma_jet(top);
        Real logfact(bits);
        std::vector<GammaTriplet> bottom(stride);
        for(int k=0;k<=n+1;++k) {
            if((k&63)==0) {
                Rcpp::checkUserInterrupt();
                if(deadline!=Clock::time_point::max() && Clock::now()>=deadline) return false;
            }
            const Real s=sh.half+Real(bits,k);
            const Jet yk=sh.b+sj::scale(sh.alpha,s);
            const Jet den=stride ? bottom[k%stride].at(yk,k<stride?0:rise) : sj::lgamma_jet(yk);
            Jet l=sh.constant+lg_top-den-
                  sj::scale(sh.log_m,s);
            l.val=l.val-logfact;
            const Jet term=sj::exp_jet(l);
            if(k<n) {
                coef[k][12]=term.val;
                if(order>=1) for(int i=0;i<3;++i) coef[k][i]=term.g[i];
                if(order>=2) for(int i=0;i<6;++i) coef[k][6+i]=term.h[i];
            }
            if(k>0 && k<=n) {
                const Real factor(bits,k);
                coef[k-1][13]=term.val*factor;
                if(order>=1) for(int i=0;i<3;++i) coef[k-1][3+i]=term.g[i]*factor;
            }
            if(k>=2) coef[k-2][14]=term.val*Real(bits,k)*Real(bits,k-1);
            if(k<=n) {
                lg_top=lg_top+sj::log_jet(top); top.val=top.val+sh.one;
                logfact=logfact+sj::logarithm(Real(bits,k+1));
            }
        }
        return true;
    }
    void eval(Full& out,const Real& q,bool hardware=true) {
        if(arb_is_zero(q)) {
            // At zero all omitted powers vanish identically, even when this
            // coefficient table was prepared for a nonzero upper radius.
            for(int j=0;j<15;++j) out[j<12 ? j+3:j-12]=coef.front()[j];
            return;
        }

        // Fast Horner can only consume a single exact binary64 radius. The
        // actual coefficient, hardware and tail errors become Arb radii.
        if(hardware && arb_is_exact(q)) {
            const double x=arf_get_d(arb_midref(static_cast<arb_srcptr>(q)),ARF_RND_NEAR);
            D qd; if(std::isfinite(x)) arf_set_d(qd,x);
            if(std::isfinite(x) && arf_equal(qd,arb_midref(static_cast<arb_srcptr>(q)))) {
                if(!fast_ready) {
                    D upper; arb_get_ubound_arf(upper,radius,64);
                    fast.prepare(*this,arf_get_d(upper,ARF_RND_CEIL));
                    fast_ready=true;
                }
                double values[15],errors[15];
                // Restrict the fast kernel's absolute width; otherwise later
                // precision retries could repeat an intrinsically coarse result.
                const double want=std::ldexp(1.0,-int(bits/2));
                if(fast.eval(x,want,values,errors,0,15)) {
                    for(int j=0;j<15;++j) {
                        int pos=j<12 ? j+3:j-12;
                        out[pos]=Real(bits); arb_set_d(out[pos],values[j]);
                        A e; arb_set_d(e,errors[j]); arb_add_error(out[pos],e);
                    }
                    return;
                }
            }
        }
        const Real minus_q=-q;
        for(int j=0;j<15;++j) {
            const int pos=j<12 ? j+3:j-12;
            out[pos]=coef.back()[j];
            for(int k=degree-2;k>=0;--k) {
                arb_mul(out[pos],out[pos],minus_q,bits);
                arb_add(out[pos],out[pos],coef[k][j],bits);
            }
            arb_add_error(out[pos],remainder(j));
        }
    }
};

inline Real radius_bucket(const Real& q) {
    D hi;
    arb_get_abs_ubound_arf(hi,q,4);
    Real end(q.bits); arb_set_arf(end,hi);
    return end;
}

inline std::unique_ptr<Series> prepare_series(const Real& r,const Real& u,const Real& v,
                                              const Real& end,int d,int order,int cap) {
    const slong bits=end.bits;
    Real target(bits,1); arb_mul_2exp_si(target,target,-bits/2-8);
    auto candidate=std::make_unique<Series>(r,u,v,end,d,order);
    int series_cap=std::min<int>(cap,std::max<slong>(192,2*bits));
    if(!candidate->build(target,series_cap)) return nullptr;
    return candidate;
}

inline thread_local std::unique_ptr<Series> cached;

inline bool normalized(Full& r,int stratum,int order) {
    if(!arb_is_positive(r[0])) return false;
    r[15]=sj::logarithm(r[0]); r[16]=r[1]/r[0];
    r[17]=r[2]/r[0]-r[16]*r[16];
    for(int i=0;i<3;++i) if(order>0 && active(stratum,i)) {
        r[18+i]=r[3+i]/r[0]; r[21+i]=r[6+i]/r[0]-r[16]*r[18+i];
    }
    for(int i=0;i<6;++i) if(wanted(stratum,order,9+i)) {
        r[24+i]=r[18+sj::left[i]]*r[18+sj::right[i]]-r[9+i]/r[0];
    }
    return true;
}

#include "radial_residue.h"
#include "nll_kummer.h"

// At even dimension and zero radius the beta moments are finite rational
// products, valid arbitrarily close to the Student axis without log-gamma
// cancellation. The tangent computation holds v=0 throughout.
inline bool beta_integer_moments(Full& res,const Real& rho,const Real& u,int d,int order) {
    const slong bits=rho.bits;
    const Jet r(rho,0),x(u,1),one(Real(bits,1));
    Jet moment=one;
    for(int k=0;k<=d/2+2;++k) {
        const int j=k-d/2;
        if(j>=0) {
            res[j]=moment.val;
            if(j<2) for(int i=0;i<2;++i) res[3+3*j+i]=moment.g[i];
            if(j==0) for(int h=0;h<6;++h) res[9+h]=moment.h[h];
        }
        if(j<2) {
            const Real index(bits,k);
            moment=moment*(one+sj::scale(r,index))*sj::inverse(one+sj::scale(x,index));
        }
    }
    return normalized(res,3,order);
}

// On the beta face T=(b/a)*Beta(a,b-a). A value-only request has
// a scalar confluent hypergeometric expression for each of the three shifts.
inline bool beta_values(Full& res,const Real& rho,const Real& u,const Real& q,int d) {
    const slong p=q.bits;
    const Real one(p,1),a=one/rho,b=one/u,scale=b/a;
    const Real s=Real(p,d)/Real(p,2),arg=-(q*scale);
    if(!arb_is_positive(a) || !arb_is_positive(b) || !arb_is_positive(scale)) return false;
    Real moment=sj::exponential(s*sj::logarithm(scale)+sj::log_gamma(a+s)-sj::log_gamma(a)
                                +sj::log_gamma(b)-sj::log_gamma(b+s));
    for(int j=0;j<3;++j) {
        const Real z=s+Real(p,j),az=a+z,bz=b+z;
        Real kummer(p,1);
        if(!arb_is_zero(q)) arb_hypgeom_1f1(kummer,az,bz,arg,0,p);
        res[j]=moment*kummer;
        if(!arb_is_positive(res[j])) return false;
        if(j<2) moment=moment*scale*az/bz;
    }
    return normalized(res,3,0);
}

// Relative derivatives at a point only. These are never used in a
// full-dimensional regional theorem on a canonical boundary.
inline bool transverse(Full& res,const Real& rho,const Real& v,const Real& q,
                       int d,int stratum,int order) {
    const slong bits=q.bits;
    const Real one(bits,1),two(bits,2),s=Real(bits,d)/two;
    if(stratum==2) {
        res[4]=res[5]; res[7]=res[8];
        if(order==2) {
            res[10]=res[11]; res[13]=res[14];
            Real zeta(bits); arb_zeta_ui(zeta,2,bits);
            const Real shifted=s*(s-one)*res[0]-two*s*q*res[1]+q*q*res[2];
            res[12]=res[14]-zeta*shifted/(v*v);
        }
    } else {
        if(order==2 && (d!=2 || !arb_is_zero(q))) return false;
        const Real f3=stratum==0 ? res[0] :
            res[2]*(one+(s+two)*rho)/(one+q*rho);
        for(int j=0;j<2;++j) {
            const Real z=s+Real(bits,j);
            const Real next2=j==0 ? res[2]:f3;
            const Real term=(z*(z-one)*res[j]-two*z*q*res[j+1]+q*q*next2)/two;
            const int pos=3+3*j;
            res[pos+1]=-term; res[pos+2]=Real(bits);
            if(stratum==0) res[pos]=term;
        }
        if(order==2) for(int j=9;j<15;++j) res[j]=Real(bits);
    }
    // Preserve the scaled elementary values for the log, mean and variance.
    const Real logf=res[15],w=res[16],var=res[17];
    if(!normalized(res,4,order)) return false;
    res[15]=logf; res[16]=w; res[17]=var;
    return true;
}

// For c=p+j let dP_c=t^c dP/M_c. Jensen gives
// log M_c - q M_(c+1)/M_c <= log F_j <= log M_c.
// Form separate directed endpoints. Exponentiating a wide Arb log ball
// directly could lose positivity due to the finite radius mantissa.
inline bool jensen_values(Full& row,const Real& rho,const Real& q,int d) {
    const slong bits=q.bits;
    const Real one(bits,1);
    D ru,qu;
    arb_get_ubound_arf(ru,rho,bits); arb_get_abs_ubound_arf(qu,q,bits);
    Real R(bits),Qmax(bits);
    arb_set_arf(R,ru); arb_set_arf(Qmax,qu);
    if(!arb_is_finite(R) || !arb_is_finite(Qmax) || !arb_is_positive(R)) return false;
    for(int j=0;j<3;++j) {
        const Real c=Real(bits,d)/Real(bits,2)+Real(bits,j);
        const int k=(d+1)/2+j;
        // M_(s+1)/M_s <= 1+s*rho, by monotonicity of Gamma(z+alpha)/Gamma(z).
        // Lyapunov bounds M_c from above by M_ceil(c)^(c/ceil(c)).
        Real product=one;
        for(int t=1;t<k;++t) product=product*(one+Real(bits,t)*R);
        const Real upper=sj::power(product,c/Real(bits,k));
        // For c<1 interpolate M_1 between M_c and M_2. For c>=1 use M_1=1.
        const Real low_m=(d==1 && j==0) ? sj::power(one+R,c-one) : one;
        const Real lower=low_m*sj::exponential(-Qmax*(one+c*R));
        if(!arb_is_finite(lower) || !arb_is_finite(upper)) return false;
        D lo,hi,rawlo,rawhi;
        arb_get_lbound_arf(lo,lower,bits); arb_get_ubound_arf(hi,upper,bits);
        if(arf_sgn(lo)<=0) return false;
        arb_get_interval_arf(rawlo,rawhi,row[j],bits);
        if(arf_cmp(rawlo,lo)>0) arf_set(lo,rawlo);
        if(arf_cmp(rawhi,hi)<0) arf_set(hi,rawhi);
        if(arf_cmp(lo,hi)>0) return false;
        arb_set_interval_arf(row[j],lo,hi,bits);
        if(!arb_is_finite(row[j]) || (j==0 && !arb_is_positive(row[j]))) return false;
    }
    return true;
}

inline bool evaluate(arb_ptr out,arb_srcptr rho,arb_srcptr u,arb_srcptr v,
                     arb_srcptr q_input,int d,int stratum,int order,slong bits,
                     int cap,int& work,const char*& method,bool ambient=false,bool region=false,
                     Series* preferred=nullptr,const Real* exact_gap=nullptr) {
    const int basis=ambient ? 4:stratum;
    work=0; method="unresolved";
    Real r(rho,bits),x(u,bits),y(v,bits),q(q_input,bits);
    if(d<1 || d>64 || stratum<0 || stratum>4 || order<0 || order>2 ||
       cap<1 || bits<32 || !arb_is_finite(q) || arb_is_negative(q)) return false;
    if(!arb_is_nonnegative(q)) arb_nonnegative_part(q,q);
    Full res;
    if(stratum<=2) {
        if(!elementary(res,r,y,q,d,stratum,order)) return false;
        if(ambient && order>0 && !transverse(res,r,y,q,d,stratum,order)) return false;
        method=stratum==0 ? "gaussian" : stratum==1 ? "student_gamma" : "linked_gamma_mixture";
    } else if(stratum==3 && arb_is_zero(q) && d%2==0 && (!ambient || order==0)) {
        if(!beta_integer_moments(res,r,x,d,order)) return false;
        method="beta_integer_moments";
    } else if(!region && residue::compute(res,r,x,y,q,d,basis,order,cap,work,exact_gap)) {
        method="shifted_mellin_residues";
    } else if(stratum==3 && order==0 && beta_values(res,r,x,q,d)) {
        method=arb_is_zero(q) ? "direct_beta_moments":"beta_kummer";
    } else {
        // A four-bit dyadic upper bucket permits safe reuse across nearby rows.
        const Real end=radius_bucket(q);
        Series* plan=nullptr;
        if(preferred && preferred->covers(r,x,y,end,d,order,cap)) {
            plan=preferred;
        } else {
            if(!cached || !cached->covers(r,x,y,end,d,order,cap)) {
                auto candidate=prepare_series(r,x,y,end,d,order,cap);
                if(candidate) cached=std::move(candidate);
            }
            if(cached && cached->covers(r,x,y,end,d,order,cap)) plan=cached.get();
        }
        bool ok=plan!=nullptr;
        if(ok) {
            plan->eval(res,q); work=arb_is_zero(q) ? 1 : plan->degree;
            bool intersected=false;
            if(region && !arb_is_positive(res[0])) {
                intersected=jensen_values(res,r,q,d);
                ok=intersected;
            }
            if(ok) ok=normalized(res,basis,order);
            if(ok && !region && arb_is_positive(q) && work>=128 &&
               arb_rel_accuracy_bits(res[0])<bits/4) ok=false;
            method=arb_is_zero(q) ? "direct_moments" : (intersected ? "series_jensen":"fused_moment_series");
        }
        if(!ok) {
            if(plan && plan==preferred) return false; // retry the original scalar route
            if(!arb_is_positive(q)) return false;
            // The contour bridge fills only the unnormalized entries.
            struct Balls15 {
                arb_ptr p;
                Balls15():p(_arb_vec_init(15)) {}
                ~Balls15(){_arb_vec_clear(p,15);}
            } balls;
            bool envelope=false;
            if(!mellin_fused_row(balls.p,r,x,y,q,d,order,bits,cap,work)) {
                if(!region || !mellin_fused_envelope(balls.p,r,x,y,q,d,order,bits))
                    return false;
                work=0; envelope=true;
            }
            for(int i=0;i<15;++i) res[i]=Real(balls.p+i,bits);
            bool intersected=false;
            if(region && !arb_is_positive(res[0])) {
                intersected=jensen_values(res,r,q,d);
                if(!intersected) return false;
            }
            if(!normalized(res,basis,order)) return false;
            method=envelope ? "mellin_envelope_jensen" : (intersected ? "mellin_jensen":"fused_mellin");
        }
    }
    if(d==2 && arb_is_zero(q)) {
        res[0]=Real(bits,1); res[15]=Real(bits);
        for(int i=0;i<3;++i) {
            res[3+i]=res[18+i]=Real(bits); res[21+i]=res[6+i];
        }
        for(int i=0;i<6;++i) res[9+i]=res[24+i]=Real(bits);
    }
    if(arb_is_negative(res[17])) return false;
    arb_nonnegative_part(res[17],res[17]);
    for(int i=0;i<30;++i) {
        if(wanted(basis,order,i)) {
            if(!arb_is_finite(res[i])) return false;
            arb_set(out+i,res[i]);
        } else arb_zero(out+i);
    }
    return true;
}
} // namespace fused9013

inline Rcpp::List radial_fused_impl(SEXP q, SEXP rho, SEXP u, SEXP v, int d,
                                     SEXP eps, bool binary64, int max_bits,
                                     int max_terms,int order,bool unified) {
    ::pnd9013::reset_radial_plan();
    if(order<0 || order>2 || d<1 || d>max_pnd_dim ||
       max_bits<64 || max_bits>1048576 || max_terms<1 || max_terms>1000000)
        throw InvalidPN("invalid radial order, dimension, or work limits");
    Q r,x,y,w,tol,argument;
    auto shape_scalar=[](SEXP value,Q& dst,const char* name) {
        if(plain_vector(value) && XLENGTH(value)==1 && readq(value,0,dst)) return;
        // The public validator can supply an expanded exact rational after
        // law reduction, beyond the input grammar's individual digit limit.
        unified_scalar_shape(value,dst,name);
    };
    shape_scalar(rho,r,"rho"); shape_scalar(u,x,"u"); shape_scalar(v,y,"v");
    sj::tolerance(eps,tol,max_bits); fmpq_add(w,x,y);
    const bool axis=fmpq_is_zero(x) && fmpq_is_zero(y);
    if(fmpq_sgn(tol)<=0 || fmpq_sgn(r)<0 || fmpq_sgn(x)<0 || fmpq_sgn(y)<0 ||
       (!axis && fmpq_cmp(w,r)>=0))
        throw InvalidPN("require positive eps and a canonical shape (rho,u,v)");
    const int stratum=axis ? (fmpq_is_zero(r) ? 0:1) :
        (fmpq_is_zero(x) ? 2 : (fmpq_is_zero(y) ? 3:4));
    Q gap;
    if(stratum>=3) {
        // w = u+v. The input gap is u*(rho-w)/(rho*w^2).
        Q den;
        fmpq_sub(gap,r,w);
        fmpq_mul(gap,gap,x);
        fmpq_mul(den,w,w);
        fmpq_mul(den,den,r);
        fmpq_div(gap,gap,den);
    }
    const char* labels[]={"gaussian","student","linked","beta","ordinary"};
    if(!plain_vector(q) || XLENGTH(q)<1 || XLENGTH(q)>max_pnd_rows)
        throw InvalidPN("q must be a nonempty exact nonnegative vector");
    const int n=static_cast<int>(XLENGTH(q));
    const int basis=unified ? 4:stratum;
    sj::Receipt receipt(n,binary64,30);
    Rcpp::IntegerVector row_bits(n),row_terms(n);
    for(int j=0;j<30;++j) if(!fused9013::wanted(basis,order,j)) {
        for(int i=0;i<n;++i) {
            if(binary64) receipt.numbers(i,j)=receipt.bounds(i,j)=NA_REAL;
            else { receipt.strings(i,j)=NA_STRING; receipt.radii(i,j)=NA_STRING; }
        }
    }
    struct Output {
        arb_ptr p;
        Output():p(_arb_vec_init(30)) {}
        ~Output(){_arb_vec_clear(p,30);}
    } row;
    int high_bits=0,high_terms=0;
    D et; arf_set_fmpq(et,tol,64,ARF_RND_FLOOR);
    const slong initial=std::min<slong>(max_bits,std::max<slong>(96,32-arf_abs_bound_lt_2exp_si(et)));
    // One bounded plan suffices for all original-order modest radii. Looking
    // ahead only selects its domain. Refusals, validation and output remain
    // in source order, and a failed common certificate retries the scalar path.
    Q modest_max;
    int modest_count=0;
    if(n>=4 && (stratum==4 || (stratum==3 && order>0))) {
        for(int i=0;i<n;++i) {
            if((i&2047)==0) Rcpp::checkUserInterrupt();
            if(!readq(q,i,argument) || fmpq_sgn(argument)<0) break;
            if(fmpq_sgn(argument)>0 && fmpq_cmp_si(argument,1)<=0) {
                ++modest_count;
                if(fmpq_cmp(argument,modest_max)>0) fmpq_set(modest_max,argument);
            }
        }
    }
    // Keep at most two precision tiers. Both plans and failed preparation
    // records are local to this public call.
    std::array<std::unique_ptr<fused9013::Series>,2> warm;
    std::array<slong,2> tried{{0,0}};
    for(int i=0;i<n;++i) {
        if((i&31)==0) Rcpp::checkUserInterrupt();
        if(!readq(q,i,argument) || fmpq_sgn(argument)<0)
            throw InvalidPN("q must contain only finite nonnegative exact values");
        if(unified && stratum<=1 && order==2 && (d!=2 || !fmpq_is_zero(argument)))
            Rcpp::stop("DERIVATIVE_UNDEFINED: axis ambient F0 Hessian requires d=2 and q=0");
        for(slong bits=initial;;bits=std::min<slong>(2*bits,max_bits)) {
            const sj::Real rb(bits,r),xb(bits,x),yb(bits,y),qb(bits,argument);
            int used=0; const char* method=nullptr;
            fused9013::Series* plan=nullptr;
            if(modest_count>=4 && fmpq_sgn(argument)>0 && fmpq_cmp(argument,modest_max)<=0) {
                const int slot=bits==initial ? 0:1;
                if(tried[slot]!=bits) {
                    warm[slot].reset();
                    tried[slot]=bits;
                    const sj::Real largest(bits,modest_max);
                    try {
                        warm[slot]=fused9013::prepare_series(rb,xb,yb,fused9013::radius_bucket(largest),
                                                             d,order,max_terms);
                    } catch(const std::bad_alloc&) {
                        // Optional preparation must never block a smaller scalar plan.
                    }
                }
                plan=warm[slot].get();
            }
            const sj::Real gap_ball(bits,gap);
            auto certify=[&](fused9013::Series* prepared) {
                bool valid=fused9013::evaluate(row.p,rb,xb,yb,qb,d,stratum,order,bits,
                                                max_terms,used,method,unified,false,prepared,&gap_ball);
                for(int j=0;j<30 && valid;++j) if(fused9013::wanted(basis,order,j))
                    valid=receipt.store_arb(i,j,row.p+j,tol,bits);
                return valid;
            };
            const bool ok=certify(plan) || (plan && certify(nullptr));
            if(ok) {
                receipt.methods[i]=method; row_bits[i]=bits; row_terms[i]=used;
                high_bits=std::max<int>(high_bits,bits); high_terms=std::max(high_terms,used);
                break;
            }
            if(bits==max_bits)
                Rcpp::stop("RESOURCE_EXHAUSTED: fused radial output at row %d exceeds the precision or work budget",i+1);
        }
    }
    Rcpp::List result=receipt.finish(high_bits,high_terms);
    result["row_bits"]=row_bits; result["row_terms"]=row_terms; result["stratum"]=labels[stratum];
    return result;
}
