// Included after shape_jet.h inside the private namespace in core.cpp.
// Log-Cholesky likelihood calculus in Arb, using the fused native radial bridge.
namespace nj {
using Real = sj::Real;
using Vec = std::vector<Real>;
using List = Rcpp::List;
using Rcpp::_;

struct Failure {
    std::string code, reason;
};

struct Rationals {
    std::unique_ptr<Q[]> data;
    int size;
    Rationals() : size(0) {}
    explicit Rationals(int count) : data(std::make_unique<Q[]>(count)), size(count) {}
    Q& operator[](int i) { return data[i]; }
    const Q& operator[](int i) const { return data[i]; }
};

bool exact_scalar(SEXP x,int index,Q& out) {
    if (readq(x,index,out)) return true;
    // Exact binary64 data converted to rational text upstream can exceed the
    // public decimal parser's 180-digit bound (especially subnormal doubles).
    if (TYPEOF(x)!=STRSXP || STRING_ELT(x,index)==NA_STRING) return false;
    SEXP v=STRING_ELT(x,index);
    if (LENGTH(v)>65536) return false;
    const std::string s(CHAR(v),LENGTH(v));
    auto slash=s.find('/');
    const std::string num=s.substr(0,slash);
    const std::string den=slash==std::string::npos ? "1":s.substr(slash+1);
    auto whole=[](const std::string& x, bool signed_ok) {
        const size_t start=signed_ok && !x.empty() && x[0]=='-' ? 1:0;
        return x.size()>start && x.find_first_not_of("0123456789",start)==std::string::npos;
    };
    if (!whole(num,true) || !whole(den,false)) return false;
    Z a,b;
    if (fmpz_set_str(a,num.c_str(),10) || fmpz_set_str(b,den.c_str(),10) ||
        fmpz_sgn(b)<=0) return false;
    fmpq_set_fmpz_frac(out,a,b);
    return true;
}

Rationals parse(SEXP x,int size,const char* field) {
    if (!plain_vector(x) || XLENGTH(x)!=size)
        throw InvalidPN(std::string(field)+" has invalid length/type");
    Rationals result(size);
    for (int i=0;i<size;++i)
        if (!exact_scalar(x,i,result[i])) throw InvalidPN(std::string(field)+" contains an invalid exact number");
    return result;
}

// Plain binary input is already an exact dyadic representation. Read it into
// Arb without converting through a decimal string or allocating n*d rationals.
// R owns the pinned vector in spec for this entire (main-thread) evaluation.
struct Observations {
    const double* numeric=nullptr;
    const int* integer=nullptr;
    Rationals exact;
    void prepare(SEXP x,int count,bool public_input) {
        if(!plain_vector(x) || XLENGTH(x)!=count) throw InvalidPN("invalid X dimensions/type");
        if(TYPEOF(x)==REALSXP) {
            numeric=REAL(x);
            for(int i=0;i<count;++i) if(!std::isfinite(numeric[i])) throw InvalidPN("nonfinite X");
        } else if(TYPEOF(x)==INTSXP) {
            integer=INTEGER(x);
            for(int i=0;i<count;++i) if(integer[i]==NA_INTEGER) throw InvalidPN("missing X");
        } else if(public_input) {
            exact=Rationals(count);
            std::size_t budget=0;
            for(int i=0;i<count;++i) {
                if((i&1023)==0) Rcpp::checkUserInterrupt();
                if(!read_batch_q(x,i,exact[i])) throw InvalidPN("invalid exact observation");
                budget+=fmpz_bits(fmpq_numref(&exact[i].value))+fmpz_bits(fmpq_denref(&exact[i].value));
                if(budget>536870912u)
                    Rcpp::stop("RESOURCE_EXHAUSTED: exact observation payload exceeds 64 MiB");
            }
        } else exact=parse(x,count,"X");
    }
    void set(Real& value,int i) const {
        if(numeric) arb_set_d(value,numeric[i]);
        else if(integer) arb_set_si(value,integer[i]);
        else arb_set_fmpq(value,exact[i],value.bits);
    }
};

struct Range {
    Rationals lo,hi;
    Range(const List& s,const List& upper,const char* name,int length,bool region)
      : lo(parse(s[name],length,name)), hi(region ? parse(upper[name],length,name):Rationals()) {
        if (region)
            for (int i=0;i<length;++i)
                if (fmpq_cmp(lo[i],hi[i])>0) throw InvalidPN(std::string(name)+" has reversed endpoints");
    }
    const Q& top(int i) const { return hi.size ? hi[i]:lo[i]; }
    Real ball(int i,slong p) const {
        Real a(p,lo[i]);
        if (hi.size && !fmpq_equal(lo[i],hi[i])) {
            Real b(p,hi[i]);
            arb_union(a,a,b,p);
        }
        return a;
    }
};

#include "nll_cancel.h"

struct Inputs {
    int d,n,k,shape_size,stratum,order,ndir,max_bits,max_terms,workers;
    bool region,dense,binary,scatter,simplex,cancellation;
    bool recover=false;
    int first=0,step=0,extra_nodes=0;
    Clock::time_point deadline=Clock::time_point::max();
    void check_budget() const {
        if(recover && Clock::now()>=deadline)
            throw Failure{"RESOURCE_EXHAUSTED","soft time budget exhausted"};
    }
    Observations data;
    Rationals directions,cancellation_source;
    std::unique_ptr<Range> shape,mu,geo;
    std::unique_ptr<Geometry> exact_factor;
    Q eps,guard;
    std::vector<int> active;

    explicit Inputs(const List& s) {
        n=Rcpp::as<int>(s["n"]); d=Rcpp::as<int>(s["d"]);
        order=Rcpp::as<int>(s["order"]); dense=Rcpp::as<bool>(s["dense"]);
        binary=Rcpp::as<bool>(s["binary64"]);
        max_bits=Rcpp::as<int>(s["max_bits"]); max_terms=Rcpp::as<int>(s["max_terms"]);
        workers=s.containsElementNamed("workers") ? Rcpp::as<int>(s["workers"]):1;
        if(workers<1 || workers>64) throw InvalidPN("workers must be in 1..64");
        if (n<1 || n>max_pnd_rows || d<1 || d>max_pnd_dim || order<0 || order>2 ||
            max_bits<64 || max_bits>1048576 || max_terms<1 || max_terms>1000000)
            throw InvalidPN("joint dimensions, order or work controls outside supported range");
        recover=s.containsElementNamed("recover") && Rcpp::as<bool>(s["recover"]);
        if(recover) {
            first=Rcpp::as<int>(s["start"]); step=Rcpp::as<int>(s["step"]);
            double seconds=Rcpp::as<double>(s["seconds"]);
            check_batch_limits(first,step,max_bits,binary?0:1,seconds);
            deadline=Clock::now()+std::chrono::duration_cast<Clock::duration>(std::chrono::duration<double>(seconds));
            if (s.containsElementNamed("mellin_nodes")) {
                const int limit=Rcpp::as<int>(s["mellin_nodes"]);
                if (limit!=8192 || max_terms!=4096)
                    throw InvalidPN("invalid contour retry budget");
                extra_nodes=limit;
            }
            SEXP user_eps=s["eps"];
            if(XLENGTH(user_eps)!=1 || !read_batch_q(user_eps,0,eps)) throw InvalidPN("invalid tolerance");
        } else sj::tolerance(s["eps"],eps,max_bits);
        if(fmpq_sgn(eps)<=0) throw InvalidPN("eps must be positive");
        auto geo_type=Rcpp::as<std::string>(s["geometry_input"]);
        if (geo_type!="log_cholesky" && geo_type!="scatter") throw InvalidPN("unknown geometry input");
        scatter=geo_type=="scatter";
        region=s.containsElementNamed("upper") && !Rf_isNull(s["upper"]);
        List upper=region ? Rcpp::as<List>(s["upper"]):List::create();
        auto chart=Rcpp::as<std::string>(s["shape_chart"]);
        simplex=chart=="simplex";
        cancellation=chart=="cancellation";
        if(cancellation && region) throw Failure{"UNSUPPORTED_CHART","cancellation is a point chart"};
        if (!simplex && !cancellation && chart!="intrinsic" && chart!="unified") throw InvalidPN("unknown shape chart");
        auto family=Rcpp::as<std::string>(s["stratum"]);
        const std::array<std::string,5> families={"gaussian","student","linked","beta","ordinary"};
        auto found=std::find(families.begin(),families.end(),family);
        if(found==families.end()) throw InvalidPN("unknown intrinsic stratum");
        stratum=static_cast<int>(found-families.begin());
        if(recover && (chart!="intrinsic" || region || !scatter || n*d>4000000))
            throw InvalidPN("expected a point likelihood with finite observations and fixed scatter");
        data.prepare(s["x"],n*d,recover);
        shape=std::make_unique<Range>(s,upper,"theta",3,region);
        mu=std::make_unique<Range>(s,upper,"location",d,region);
        geo=std::make_unique<Range>(s,upper,"geometry",scatter ? d*d:d*(d+1)/2,region);
        const auto &t=*shape;
        int exact_law=(!fmpq_is_zero(t.lo[1]) && !fmpq_is_zero(t.lo[2])) ? 4:
            !fmpq_is_zero(t.lo[1]) ? 3:!fmpq_is_zero(t.lo[2]) ? 2:
            !fmpq_is_zero(t.lo[0]) ? 1:0;
        for(int j=0;j<3;++j) {
            if(fmpq_sgn(t.lo[j])<0) throw InvalidPN("negative unified shape coordinate");
            if (region && fmpq_is_zero(t.lo[j]) && !fmpq_is_zero(t.top(j)))
                throw Failure{"UNRESOLVED_REGION","the box spans distinct strata"};
        }
        if(exact_law!=stratum) throw InvalidPN("stratum disagrees with exact shape");
        Q sum;
        fmpq_add(sum,t.top(1),t.top(2));
        if(stratum>0 && fmpq_cmp(t.lo[0],sum)<=0)
            throw Failure{region ? "UNRESOLVED_REGION":"UNSUPPORTED_CHART",
                          "canonical smooth chart requires rho > u+v throughout"};
        if(!cancellation && chart!="intrinsic" && stratum!=4 && order>0)
            throw Failure{"UNSUPPORTED_CHART","joint transverse derivatives require a qualified chart"};
        if (stratum>=1) active.push_back(0);
        if (stratum==3 || stratum==4) active.push_back(1);
        if (stratum==2 || stratum==4) active.push_back(2);
        if (simplex) {
            if (!Rf_isNull(s["guard"])) {
                auto g=parse(s["guard"],1,"guard");
                fmpq_set(guard,g[0]);
            } else {
                if (n==1) throw InvalidPN("simplex guard must be explicit at n=1");
                fmpq_set_si(guard,d,2*(n-1));
            }
            if (fmpq_sgn(guard)<=0) throw InvalidPN("guard must be positive");
            fmpq_mul(sum,guard,t.top(0));
            if (fmpq_cmp_ui(sum,1)>0) throw InvalidPN("shape exceeds simplex guard");
        }
        shape_size=active.size();
        if(cancellation) {
            if(!s.containsElementNamed("source_cancellation"))
                throw InvalidPN("the cancellation chart requires its original unified tuple");
            cancellation_source=parse(s["source_cancellation"],3,"source_cancellation");
            shape_size=cancellation_dimension(cancellation_source,t.lo,stratum);
        }
        k=shape_size+d+d*(d+1)/2;
        SEXP dirs=s["directions"];
        ndir=0;
        if(!Rf_isNull(dirs)) {
            if(recover && (XLENGTH(dirs)<k || XLENGTH(dirs)>64*k))
                throw InvalidPN("expected 1 to 64 Hessian directions");
            if (XLENGTH(dirs)%k || XLENGTH(dirs)>INT_MAX || order!=2) throw InvalidPN("invalid HVP directions or order");
            ndir=XLENGTH(dirs)/k;
            if(recover) {
                directions=Rationals(ndir*k);
                std::size_t total=0;
                for(int i=0;i<ndir*k;++i) {
                    if(!read_batch_q(dirs,i,directions[i])) throw InvalidPN("invalid direction");
                    total+=fmpz_bits(fmpq_numref(&directions[i].value))+
                           fmpz_bits(fmpq_denref(&directions[i].value));
                    if(total>67108864u)
                        Rcpp::stop("RESOURCE_EXHAUSTED: direction input exceeds 8 MiB");
                }
            } else directions=parse(dirs,ndir*k,"directions");
        }
        if(recover && ((order!=2 && dense) || (order==2 && dense==(ndir>0))))
            throw InvalidPN("choose a dense Hessian or directional products at order two");
        dense=dense && order==2;
        if (scatter) {
            exact_factor=std::make_unique<Geometry>(d);
            for (int j=0;j<d;++j) for (int h=0;h<=j;++h) {
                int ij=j+h*d,ji=h+j*d;
                if(!fmpq_equal(geo->lo[ij],geo->lo[ji]) ||
                   !fmpq_equal(geo->top(ij),geo->top(ji))) throw InvalidPN("scatter must be exactly symmetric");
                if(!fmpq_equal(geo->lo[ij],geo->top(ij)))
                    throw Failure{"UNRESOLVED_REGION","varying scatter cells require direct log-Cholesky coordinates"};
                fmpq_set(exact_factor->lower[j*d+h],geo->lo[ij]);
            }
            // Only point requests with a binary numeric scatter enter
            // the fit slot. Exact text of unbounded size is never stored.
            SEXP g=s["geometry"];
            if (recover && plain_numeric(g)) exact_factor->fit_factor();
            else exact_factor->factor();
        }
    }
};

#include "total_tail.h"
#include "nll_curvature.h"

Vec zero(int n,slong p) { return Vec(n,Real(p)); }
Real square(const Real& x) { Real z(x.bits); arb_sqr(z,x,x.bits); return z; }
Real dot(const Vec& a,const Vec& b,slong p) {
    Real result(p);
    for(size_t j=0;j<a.size();++j) arb_addmul(result,a[j],b[j],p);
    return result;
}
// Solve on the trailing principal block when first is nonzero.
void solve(const Vec& L, Vec& x,int d,slong p,bool transpose,int first=0) {
    for(int t=0;t<d-first;++t) {
        const int j=transpose ? d-t-1:first+t;
        if(transpose) {
            for(int h=j+1;h<d;++h) arb_submul(x[j],L[h*d+j],x[h],p);
        } else {
            for(int h=first;h<j;++h) arb_submul(x[j],L[j*d+h],x[h],p);
        }
        arb_div(x[j],x[j],L[j*d+j],p);
    }
}

#include "nll_gaussian.h"
#include "nll_scalar.h"
#include "nll_midpoint.h"
#include "nll_derivative.h"

struct Row {
    Vec y,z,b,c,D;
    Real w,nu;
    Row(int d,int a,slong p) : y(zero(d,p)),z(zero(d,p)),b(zero(a,p)),
        c(zero(a,p)),D(zero(a*a,p)),w(p),nu(p) {}
};

// RAII for the contiguous array used by the cross-engine bridge.
struct RadialSlots {
    arb_ptr data;
    RadialSlots() : data(_arb_vec_init(30)) {}
    ~RadialSlots() { _arb_vec_clear(data,30); }
    RadialSlots(const RadialSlots&)=delete;
};

struct Evaluation {
    const Inputs& s;
    slong p;
    int d,a,k;
    Vec L,J,map_hessian,gradient,hessian,hvp;
    std::unique_ptr<GaussianMoments> gaussian;
    Real nll;
    std::vector<Row> rows;
    Rcpp::IntegerVector terms;
    Rcpp::CharacterVector methods;
    double geometry_seconds=0,radial_seconds=0,assembly_seconds=0;
    int workers_effective=1;
    const char* dense_worker_mode="not_requested";
    const char* hvp_worker_mode="not_requested";
    Rcpp::CharacterVector worker_modes() const {
        return Rcpp::CharacterVector::create(_["dense"]=dense_worker_mode,
                                              _["hvp"]=hvp_worker_mode);
    }
    Evaluation(const Inputs& spec,slong bits) : s(spec),p(bits),d(s.d),a(s.shape_size),k(s.k),
        L(zero(d*d,p)),J(zero(3*a,p)),gradient(zero(s.order>0 ? k:0,p)),nll(p),
        terms(s.n),methods(s.n) {
        if(s.cancellation) {
            map_hessian=zero(3*a*a,p);
            cancellation_derivatives(J,map_hessian,s.cancellation_source,s.stratum,a,p);
            return;
        }
        for(int j=0;j<a;++j) {
            if(s.simplex) {
                Real inv=Real(p,1)/Real(p,s.guard);
                J[j]=inv; // rho=(lambdaS+lambdaB+lambdaL)/A
                if(j) J[j*a+j]=inv;
            } else arb_one(J[s.active[j]*a+j]);
        }
    }
    bool used_shortcut=false;
    void run(bool allow_shortcut,bool fast_derivatives,bool scouting) {
        auto start=Clock::now();
        Real sum_eta(p);
        for(int i=0,off=0;i<d;++i) {
            for(int j=0;j<=i;++j,++off) {
                if (s.scatter) {
                    if(i==j) {
                        Real pivot(p,s.exact_factor->lower[i*d+i]);
                        arb_sqrt(L[i*d+j],pivot,p);
                        sum_eta=sum_eta+sj::logarithm(L[i*d+j]);
                    } else {
                        L[i*d+j]=Real(p,s.exact_factor->lower[i*d+j])*L[j*d+j];
                    }
                } else {
                    Real e=s.geo->ball(off,p);
                    if(i==j) { sum_eta=sum_eta+e; L[i*d+j]=sj::exponential(e); }
                    else L[i*d+j]=e;
                }
                if(i==j && !arb_is_positive(L[i*d+j]))
                    throw Failure{"SPD_UNRESOLVED","a positive Cholesky diagonal could not be enclosed"};
                if(i==j && s.order>0) arb_set_si(gradient[a+d+off],s.n);
            }
        }
        Real pi(p);
        arb_const_pi(pi,p); arb_mul_2exp_si(pi,pi,1);
        Real constant=sj::logarithm(pi)*Real(p,d);
        arb_mul_2exp_si(constant,constant,-1);
        nll=Real(p,s.n)*(sum_eta+constant);
        Vec theta=zero(3,p),loc=zero(d,p);
        for(int j=0;j<3;++j) theta[j]=s.shape->ball(j,p);
        for(int j=0;j<d;++j) loc[j]=s.mu->ball(j,p);
        geometry_seconds+=std::chrono::duration<double>(Clock::now()-start).count();
        const bool second=s.dense || s.ndir>0;
        if(!s.region && s.stratum==0 && a==0) {
            start=Clock::now();
            gaussian=std::make_unique<GaussianMoments>(s,L,loc,p,nll,gradient);
            std::fill(methods.begin(),methods.end(),Rcpp::String("gaussian"));
            geometry_seconds+=std::chrono::duration<double>(Clock::now()-start).count();
            start=Clock::now();
            if(s.dense) apply_columns(hessian,k,true);
            if(s.ndir) apply_columns(hvp,s.ndir,false);
            assembly_seconds+=std::chrono::duration<double>(Clock::now()-start).count();
            return;
        }
        if(second) rows.reserve(s.n);
        RadialSlots slots;
        std::unique_ptr<TotalTail> tail;
        Real saved_q(p),saved_log(p);
        bool have_saved_tail=false;
        std::array<std::unique_ptr<ScalarSeries>,2> scalar;
        std::unique_ptr<MidpointMellin> midpoint;
        std::unique_ptr<TotalTail> early;
        const bool scalar_only=allow_shortcut && s.recover && s.order==0 && s.stratum==4 &&
                               !s.region && p>=96 && p<=512;
        const bool fast_beta=fast_derivatives && s.recover && s.order>0 &&
                             s.stratum==3 && p>=96 && p<=512;
        Real beta_scale(p);
        if(fast_beta) {
            // The exact intrinsic beta law has rho > u > 0. Divide once
            // before enclosing the ratio, including at dyadic thresholds.
            Q scale;
            fmpq_div(scale,s.shape->lo[0],s.shape->lo[1]);
            arb_set_fmpq(beta_scale,scale,p);
        }
        std::unique_ptr<DerivativeBatch> batch;
        if(fast_derivatives && s.recover && s.stratum==4 && s.order>0 &&
           s.n<=4096 && d<=16 && p>=96 && p<=512) {
            start=Clock::now();
            batch=std::make_unique<DerivativeBatch>(s,L,loc,p);
            radial_seconds+=std::chrono::duration<double>(Clock::now()-start).count();
        }
        for(int i=0;i<s.n;++i) {
            if ((i&63)==0) { Rcpp::checkUserInterrupt(); s.check_budget(); }
            start=Clock::now();
            Row row(d,a,p);
            for(int j=0;j<d;++j) {
                s.data.set(row.y[j],i+j*s.n);
                arb_sub(row.y[j],row.y[j],loc[j],p);
            }
            solve(L,row.y,d,p,false);
            Real q(p);
            for(const Real& y:row.y) q=q+square(y);
            arb_mul_2exp_si(q,q,-1);
            if(s.order>0) { row.z=row.y; solve(L,row.z,d,p,true); }
            geometry_seconds+=std::chrono::duration<double>(Clock::now()-start).count();
            start=Clock::now();
            int work=0; const char* method=nullptr;
            // The same radius ball on a fixed model can reuse the last
            // successful tail enclosure. State never leaves this pass.
            const bool reused=s.order==0 && have_saved_tail && arb_equal(q,saved_q);
            if(reused) { arb_set(slots.data+15,saved_log); method="recovered_tail_repeat"; }
            bool direct=false;
            // On the ordinary stratum the existing certified tail can
            // avoid both severe cancellation and unnecessary derivatives.
            if(scalar_only && !reused && s.max_terms>=384 &&
               arb_is_finite(q) && arb_gt(q,Real(p,3))) {
                if(!early) {
                    early=std::make_unique<TotalTail>(s,p);
                    if(early->series) early->goal=std::max<slong>(early->goal,p/2+12);
                }
                Real lf(p);
                if(early->series && arb_ge(q,Real(p,16)*early->mean) &&
                   early->log_factor(lf,q) && mag_cmp_2exp_si(arb_radref(&lf.value),-p/2-4)<=0) {
                    arb_set(slots.data+15,lf);
                    method="scalar_residues"; work=static_cast<int>(early->series->residues.size());
                    direct=true;
                }
            }
            if(scalar_only && !reused && !direct && arb_le(q,Real(p,32))) {
                const slong guard=std::min<slong>(s.max_bits,p+384);
                int first=guard>p && arb_gt(q,Real(p,3)) ? 1:0;
                for(int j=first;j<2 && !direct;++j) {
                    if(j && guard==p) break;
                    if(!scalar[j]) scalar[j]=std::make_unique<ScalarSeries>(s,j ? guard:p);
                    direct=scalar[j]->log_factor(slots.data+15,q,p,work);
                    if(direct) method=j ? "guarded_scalar_series":"scalar_series";
                }
            }
            if(scalar_only && !reused && !direct && d<=16 && p>=128 &&
               s.max_terms>=192 && arb_is_finite(q) &&
               arb_ge(q,Real(p,1)) && arb_le(q,Real(p,32))) {
                if(!midpoint) midpoint=std::make_unique<MidpointMellin>(s,p);
                direct=midpoint->log_factor(slots.data+15,q,work);
                if(direct) method="scalar_midpoint_mellin";
            }
            if(batch) {
                s.check_budget();
                direct=batch->row(i,slots.data,work,method);
                s.check_budget();
            }
            if(scouting && !reused && !direct)
                throw Failure{"PRECISION_LIMIT","no shortcut at trial precision"};
            // Recover the complete derivative row before normalized
            // jets are accumulated. A miss falls through to the original
            // evaluator with the original q, precision and shared deadline.
            if(batch && batch->permit_recovery && !direct && s.binary && p<=192 && arb_is_finite(q) &&
               arb_ge(q,Real(p,6)) && arb_lt(q,Real(p,1024))) {
                s.check_budget();
                const int cap=std::min(s.max_terms,192);
                bool ok=fused9013::residue::derivative_tail(slots.data,theta[0],
                    theta[1],theta[2],q,d,4,s.order,cap,work,s.deadline,true);
                s.check_budget();
                for(int j=15;j<30 && ok;++j) if(fused9013::wanted(4,s.order,j))
                    ok=mag_cmp_2exp_si(arb_radref(slots.data+j),-p/2-4)<=0;
                if(ok) {
                    method="recovered_unrotated_residues";
                    direct=true;
                }
            }
            // At intermediate beta arguments an alternating series can
            // lose nearly all of its bits and force a long Mellin contour.
            // In the intrinsic chart z = q*b/a = q*rho/u. Use the same
            // differentiated positive series as the last-resort path, but
            // with a short cap. A missed bound falls through on this row.
            if(fast_beta && arb_is_finite(q) && arb_is_positive(q)) {
                const Real z=q*beta_scale;
                // For q<=1 and q/a<=1/2 the old alternating moment
                // ratio at degree k is at most (1+(d/2+j+k)/2)/(k+1)
                // for shift j. A huge b need not imply severe cancellation.
                const bool small=arb_le(q,Real(p,1)) &&
                    arb_le(Real(p,2)*q*theta[0],Real(p,1));
                if(!small && arb_ge(z,Real(p,48)) && arb_le(z,Real(p,512))) {
                    s.check_budget();
                    direct=fused9013::beta_jet::evaluate(slots.data,theta[0],theta[1],
                        q,d,s.order,work,s.deadline,std::min(s.max_terms,1024));
                    s.check_budget();
                    if(direct) method="beta_kummer_series";
                } else if(!small && arb_gt(z,Real(p,512)) && arb_le(z,Real(p,3072)) &&
                          arb_ge(Real(p,16)*theta[0],Real(p,1)) &&
                          arb_ge(Real(p,64)*theta[1],Real(p,1))) {
                    // a <= 16 and b <= 64 limit unsuccessful near-Gaussian
                    // and high-scale probes. The latter implies q/a > 8.
                    // At alpha=1 use the rotated gamma bound. The unrotated
                    // line has zero decay. Require a complete point jet and
                    // tight normalized slots before bypassing the regular path.
                    s.check_budget();
                    direct=fused9013::residue::derivative_tail(slots.data,theta[0],theta[1],
                        theta[2],q,d,3,s.order,std::min(s.max_terms,192),work,s.deadline);
                    s.check_budget();
                    for(int j=15;j<30 && direct;++j) if(fused9013::wanted(3,s.order,j))
                        direct=mag_cmp_2exp_si(arb_radref(slots.data+j),-p/2-4)<=0;
                    if(direct) method="beta_early_residues";
                }
            }
            used_shortcut=used_shortcut || direct;
            bool radial_ok=reused || direct || ::pnd9013::radial(slots.data,theta[0],theta[1],theta[2],q,d,s.stratum,
                second ? 2:std::min(s.order,1),p,s.max_terms,work,method,s.region);
            if(!radial_ok && s.recover && s.order>0 && s.stratum>=3) {
                s.check_budget();
                radial_ok=fused9013::residue::derivative_tail(slots.data,
                    theta[0],theta[1],theta[2],q,d,s.stratum,s.order,s.max_terms,work,s.deadline);
                if(radial_ok) method="recovered_derivative_residues";
            }
            // A higher tier tightens both contour errors and can exceed
            // the ordinary node budget before the requested output is
            // representable. Retry only a failed, large-radius MPFR row
            // with enough working precision for the target. No earlier
            // success is changed and every original error test still runs.
            if(!radial_ok && fast_derivatives && s.recover && !s.binary &&
               s.order>0 && s.stratum==4 && s.extra_nodes && s.d<=16 &&
               p>=320 && p<=640 && arb_gt(q,Real(p,16))) {
                D tol;
                arf_set_fmpq(tol,s.eps,64,ARF_RND_FLOOR);
                const slong ex=arf_abs_bound_lt_2exp_si(tol);
                if(ex<=-80 && ex>=-304 && p>=2*(16-ex)) {
                    s.check_budget();
                    const bool valid=::pnd9013::radial(slots.data,theta[0],theta[1],theta[2],
                        q,d,s.stratum,s.order,p,s.extra_nodes,work,method,false);
                    if(valid && method && std::string(method)=="fused_mellin" &&
                       work>s.max_terms && work<=s.extra_nodes) {
                        method="recovered_derivative_mellin";
                        radial_ok=true;
                    }
                }
            }
            if(!radial_ok && s.recover && s.order>0 && s.stratum==3) {
                s.check_budget();
                radial_ok=fused9013::beta_jet::evaluate(slots.data,theta[0],theta[1],
                    q,d,s.order,work,s.deadline);
                if(radial_ok) method="recovered_derivative_kummer";
            }
            if(!radial_ok && s.recover && s.order==0 && s.stratum>=3) {
                s.check_budget();
                if(!tail) tail=std::make_unique<TotalTail>(s,p);
                radial_ok=tail->log_factor(slots.data+15,q);
                if(radial_ok) {
                    method="recovered_tail"; work=static_cast<int>(tail->series->residues.size());
                    have_saved_tail=true; saved_q=q; arb_set(saved_log,slots.data+15);
                }
            }
            radial_seconds+=std::chrono::duration<double>(Clock::now()-start).count();
            if (!radial_ok) {
                throw Failure{s.region ? "UNRESOLVED_REGION":"RESOURCE_EXHAUSTED",
                    "radial enclosure unsuccessful at observation "+std::to_string(i+1)};
            }
            terms[i]=work; methods[i]=method ? method:"fused";
            start=Clock::now();
            Real logf(p); arb_set(logf,slots.data+15); nll=nll-logf;
            if(s.order>0) {
                arb_set(row.w,slots.data+16);
                for (int j=0;j<a;++j) {
                    for(int h:s.active) arb_addmul(row.b[j],slots.data+18+h,J[h*a+j],p);
                    gradient[j]=gradient[j]-row.b[j];
                }
                for(int j=0;j<d;++j) arb_submul(gradient[a+j],row.w,row.z[j],p);
                int off=a+d;
                for(int j=0;j<d;++j) {
                    Real wz=row.w*row.z[j];
                    for(int h=0;h<=j;++h,++off) {
                        Real y=row.y[h];
                        if(h==j) y=y*L[j*d+j];
                        arb_submul(gradient[off],wz,y,p);
                    }
                }
            }
            if (second) {
                arb_set(row.nu,slots.data+17);
                static constexpr int hc[3][3]={{0,1,2},{1,3,4},{2,4,5}};
                for(int j=0;j<a;++j) for(int h:s.active) {
                    arb_addmul(row.c[j],slots.data+21+h,J[h*a+j],p);
                    for(int l=0;l<a;++l) for(int m:s.active) {
                        Real weight=J[h*a+j]*J[m*a+l];
                        arb_addmul(row.D[j*a+l],slots.data+24+hc[h][m],weight,p);
                    }
                }
                if(s.cancellation) {
                    // Row NLL shape score is -b. Its product with the
                    // second derivatives of the reduction is essential.
                    for(int h:s.active) for(int j=0;j<a;++j) for(int l=0;l<a;++l)
                        arb_submul(row.D[j*a+l],slots.data+18+h,
                                   map_hessian[(h*a+j)*a+l],p);
                }
                rows.emplace_back(std::move(row));
            }
            assembly_seconds+=std::chrono::duration<double>(Clock::now()-start).count();
        }
        start=Clock::now();
        if(s.dense) apply_columns(hessian,k,true);
        if(s.ndir) apply_columns(hvp,s.ndir,false);
        assembly_seconds+=std::chrono::duration<double>(Clock::now()-start).count();
    }

    // The calling thread owns every R object and the fused radial evaluator.
    // Worker columns read immutable row jets and write distinct output slots.
    void apply_columns(Vec& out,int ncol,bool basis) {
        out.resize(size_t(k)*ncol,Real(p));
        int workers=1;
        const char*& mode=basis ? dense_worker_mode : hvp_worker_mode;
        if(s.workers==1) mode="serial_requested";
        else if(ncol<2 || double(ncol)*s.n*d*d<50000) mode="insufficient_column_work";
#if FLINT_USES_TLS
        else if(!mpfr_buildopt_tls_p()) mode="mpfr_without_tls";
        else if(flint_get_num_threads()!=1) mode="flint_thread_pool_active";
        else {
            const unsigned cores=std::thread::hardware_concurrency();
            workers=std::min({s.workers,ncol,int(cores ? cores:1)});
            mode=workers>1 ? "native_workers" :
                 (cores ? "single_hardware_thread" : "hardware_concurrency_unknown");
        }
#else
        else mode="flint_without_tls";
#endif
        std::atomic<bool> cancel(false);
        auto column=[&](int col, bool worker) {
            if(gaussian && basis) {
                gaussian->column(out.data()+size_t(col)*k,col);
                return;
            }
            Vec dir=zero(k,p);
            if(basis) arb_one(dir[col]);
            else for(int h=0;h<k;++h) dir[h]=Real(p,s.directions[h+col*k]);
            Vec result=gaussian ? gaussian->apply(dir):apply(dir,worker ? &cancel:nullptr);
            if(!result.empty()) std::move(result.begin(),result.end(),out.begin()+size_t(col)*k);
        };
        if(workers>1) {
            std::vector<std::thread> pool;
            pool.reserve(workers);
            std::vector<std::exception_ptr> errors(workers);
            std::mutex completion_mutex;
            std::condition_variable completion;
            int finished=0;
            try {
                for(int w=0;w<workers;++w) {
                    pool.emplace_back([&,w]() {
                        try {
                            for(int j=w;j<ncol && !cancel.load();j+=workers) column(j,true);
                        } catch(...) {
                            errors[w]=std::current_exception(); cancel.store(true);
                        }
                        // This FLINT cleanup releases the calling thread's caches.
                        // flint_cleanup_master() is never called by this kernel.
                        flint_cleanup();
                        std::lock_guard<std::mutex> lock(completion_mutex);
                        if(++finished==workers) completion.notify_one();
                    });
                }
            } catch(const std::system_error&) {
                // A failed OS thread launch can safely fall back to serial.
                cancel.store(true);
                for(auto& thread:pool) thread.join();
                pool.clear(); workers=1; cancel.store(false);
                mode="thread_launch_failed";
            } catch(...) {
                cancel.store(true);
                for(auto& thread:pool) thread.join();
                throw;
            }
            if(workers>1) {
                try {
                    std::unique_lock<std::mutex> lock(completion_mutex);
                    while(finished!=workers) {
                        Rcpp::checkUserInterrupt();
                        completion.wait_for(lock,std::chrono::milliseconds(2),
                                            [&] { return finished==workers; });
                    }
                } catch(...) {
                    cancel.store(true);
                    for(auto& thread:pool) thread.join();
                    throw;
                }
                for(auto& thread:pool) thread.join();
                for(const auto& error:errors) if(error) std::rethrow_exception(error);
                workers_effective=std::max(workers_effective,workers);
                return;
            }
        }
        for(int j=0;j<ncol;++j) { Rcpp::checkUserInterrupt(); s.check_budget(); column(j,false); }
    }

    Vec apply(const Vec& direction,const std::atomic<bool>* cancel) const {
        Vec result=zero(k,p),E=zero(d*d,p);
        for(int j=0,off=a+d;j<d;++j) for(int h=0;h<=j;++h,++off)
            E[j*d+h]=j==h ? L[j*d+j]*direction[off]:direction[off];
        int row_number=0;
        Vec dy=zero(d,p),dz=zero(d,p);
        for(const Row& row:rows) {
            if((row_number++ & 63)==0) {
                if(cancel) { if(cancel->load()) return {}; }
                else { Rcpp::checkUserInterrupt(); s.check_budget(); }
            }
            // L dy=-(m+E y); L' dz=dy-E' z.
            for(int j=0;j<d;++j) {
                dy[j]=-direction[a+j];
                for(int h=0;h<=j;++h) arb_submul(dy[j],E[j*d+h],row.y[h],p);
            }
            solve(L,dy,d,p,false);
            dz=dy;
            for(int j=0;j<d;++j) for(int h=j;h<d;++h) arb_submul(dz[j],E[h*d+j],row.z[h],p);
            solve(L,dz,d,p,true);
            Real dq=dot(row.y,dy,p),dw=-row.nu*dq;
            for(int j=0;j<a;++j) {
                arb_addmul(dw,row.c[j],direction[j],p);
                arb_addmul(result[j],row.c[j],dq,p);
                for(int h=0;h<a;++h) arb_addmul(result[j],row.D[j*a+h],direction[h],p);
            }
            for(int j=0,off=a+d;j<d;++j) {
                Real u=dw*row.z[j]+row.w*dz[j], v=row.w*row.z[j];
                result[a+j]=result[a+j]-u;
                for(int h=0;h<=j;++h,++off) {
                    Real diff=u*row.y[h]+v*dy[h];
                    if(j==h) diff=diff*L[j*d+j]+v*row.y[h]*E[j*d+j];
                    result[off]=result[off]-diff;
                }
            }
        }
        return result;
    }
};

struct Output {
    List values=List::create(),errors=List::create(),lower=List::create(),upper=List::create();
    const Inputs& s;
    slong bits;
    sj::Receipt storage;
    D tolerance,y,distance,radius,rounded;
    Output(const Inputs& spec,slong p) : s(spec),bits(p),storage(1,s.binary) {
        arf_set_fmpq(tolerance,s.eps,bits+8,ARF_RND_FLOOR);
    }
    // Bound |midpoint - binary64 center| + Arb radius with upward rounding;
    // the fallback retains the legacy representability and extreme-range checks.
    bool fast_pair(const Real& b,double& center,double& error) {
        const arf_srcptr mid=arb_midref(static_cast<arb_srcptr>(b));
        center=arf_get_d(mid,ARF_RND_NEAR);
        if(!std::isfinite(center)) return false;
        arf_set_d(y,center);
        arf_sub(distance,mid,y,bits+8,ARF_RND_UP);
        arf_abs(distance,distance);
        arf_set_mag(radius,arb_radref(static_cast<arb_srcptr>(b)));
        arf_add(distance,distance,radius,bits+8,ARF_RND_CEIL);
        error=arf_get_d(distance,ARF_RND_CEIL);
        if(!std::isfinite(error)) return false;
        arf_set_d(rounded,error);
        return arf_cmp(rounded,distance)>=0 && arf_cmp(rounded,tolerance)<=0;
    }
    // Convert once, using directed rounding at the destination exponent range.
    // The two dyadic strings are parsed exactly by Rmpfr at the same precision.
    std::string mpfr_endpoint(arf_srcptr a,mpfr_rnd_t direction) const {
        mpfr_t value;
        mpfr_init2(value,bits+8);
        arf_get_mpfr(value,a,direction);
        if(mpfr_inf_p(value) || mpfr_zero_p(value)) {
            const char* result=mpfr_zero_p(value) ? "0":(mpfr_sgn(value)<0 ? "-Inf":"Inf");
            mpfr_clear(value);
            return result;
        }
        mpfr_exp_t exponent;
        char* raw=mpfr_get_str(nullptr,&exponent,2,bits+8,value,MPFR_RNDN);
        mpfr_clear(value);
        std::unique_ptr<char,decltype(&mpfr_free_str)> digits(raw,&mpfr_free_str);
        // mpfr_get_str returns exactly bits+8 base-two digits and a sign.
        return std::string(digits.get())+"@"+std::to_string(exponent-(bits+8));
    }
    List nll_bounds(const Real& nll) const {
        D lo,hi;
        arb_get_interval_arf(lo,hi,nll,bits+8);
        if(s.binary) return List::create(_["lower"]=arf_get_d(lo,ARF_RND_FLOOR),
                                         _["upper"]=arf_get_d(hi,ARF_RND_CEIL));
        return List::create(_["lower"]=mpfr_endpoint(lo,MPFR_RNDD),
                            _["upper"]=mpfr_endpoint(hi,MPFR_RNDU));
    }
    void add(const char* label,const Vec& balls,int nrow=0,int ncol=0) {
        const size_t count=balls.size();
        Rcpp::NumericVector lv(s.region ? count:0),uv(s.region ? count:0);
        Rcpp::NumericVector dv(!s.region && s.binary ? count:0),de(!s.region && s.binary ? count:0);
        Rcpp::CharacterVector cv(!s.region && !s.binary ? count:0),ce(!s.region && !s.binary ? count:0);
        for(size_t j=0;j<count;++j) {
            if((j&1023u)==0u && s.recover) { Rcpp::checkUserInterrupt(); s.check_budget(); }
            const Real& b=balls[j];
            if(!arb_is_finite(b))
                throw Failure{s.region ? "UNRESOLVED_REGION":"PRECISION_LIMIT",
                              std::string("nonfinite enclosure in ")+label};
            if(s.region) {
                D l,h;
                arb_get_interval_arf(l,h,b,bits+8);
                lv[j]=arf_get_d(l,ARF_RND_FLOOR); uv[j]=arf_get_d(h,ARF_RND_CEIL);
                if(!std::isfinite(lv[j]) || !std::isfinite(uv[j]))
                    throw Failure{"UNRESOLVED_REGION","finite double region endpoints unavailable"};
            } else {
                double center=0,error=0;
                if(s.binary && fast_pair(b,center,error)) {
                    dv[j]=center; de[j]=error;
                    continue;
                }
                try {
                    if(!storage.store_arb(0,0,b,s.eps,bits))
                        throw Failure{"PRECISION_LIMIT",std::string("component tolerance exceeded for ")+
                            label+" at linear index "+std::to_string(j+1)};
                } catch(const Rcpp::exception& error) {
                    std::string reason=error.what();
                    const std::string prefix="REPRESENTATION_LIMIT: ";
                    if(reason.compare(0,prefix.size(),prefix)!=0) throw;
                    throw Failure{"REPRESENTATION_LIMIT",std::string(label)+" at linear index "+
                        std::to_string(j+1)+": "+reason.substr(prefix.size())};
                }
                if(s.binary) { dv[j]=storage.numbers(0,0); de[j]=storage.bounds(0,0); }
                else { cv[j]=storage.strings(0,0); ce[j]=storage.radii(0,0); }
            }
        }
        if(nrow) {
            auto shape=Rcpp::IntegerVector::create(nrow,ncol);
            if(s.region) { lv.attr("dim")=shape; uv.attr("dim")=shape; }
            else if(s.binary) { dv.attr("dim")=shape; de.attr("dim")=shape; }
            else { cv.attr("dim")=shape; ce.attr("dim")=shape; }
        }
        if(s.region) { lower[label]=lv; upper[label]=uv; }
        else if(s.binary) { values[label]=dv; errors[label]=de; }
        else { values[label]=cv; errors[label]=ce; }
    }
};

List dispatch(const List& spec) {
    auto start=Clock::now();
    try {
        Inputs s(spec);
        ::pnd9013::reset_radial_plan();
        D et;
        arf_set_fmpq(et,s.eps,64,ARF_RND_FLOOR);
        const slong initial=s.recover ? s.first:std::min<slong>(s.max_bits,std::max<slong>(96,48-arf_abs_bound_lt_2exp_si(et)));
        double geometry=0,radial=0,assembly=0,serialization=0;
        slong doubling_target=initial;
        const bool accelerated=spec.containsElementNamed("accelerated") &&
                               Rcpp::as<bool>(spec["accelerated"]);
        const bool fast_derivatives=spec.containsElementNamed("fast_derivatives") &&
                                    Rcpp::as<bool>(spec["fast_derivatives"]);
        // At a very tight tolerance, try a single inexpensive pass on the
        // requested precision grid. A miss does not start the general fused quadrature.
        // All earlier tiers remain available to the original schedule.
        slong trial=initial;
        if(s.recover && s.stratum==4 && s.n<=4096 && s.d<=16 &&
           ((accelerated && !s.order) || (fast_derivatives && s.order))) {
            const slong exponent=arf_abs_bound_lt_2exp_si(et);
            if(exponent<=-80 && exponent>=-448) {
                // Scalar contour radii are tested at about half of p bits.
                // Try a better matching MPFR tier before paying for a
                // likely failed storage request plus its original-path retry.
                slong aim=40-exponent;
                if(!s.order && !s.binary) {
                    const slong ideal=2*(16-exponent);
                    if(ideal>initial && ideal<=512) {
                        const slong count=(ideal-initial+s.step-1)/s.step;
                        if(std::min<slong>(s.max_bits,initial+count*s.step)<=512)
                            aim=ideal;
                    }
                }
                const slong steps=aim>initial ? (aim-initial+s.step-1)/s.step:0;
                const slong next=std::min<slong>(s.max_bits,initial+steps*s.step);
                if(next<=512 && next>=96 && next>=16-exponent)
                    trial=next;
            }
        }
        bool scouting=trial>initial;
        bool retry_original=false;
        for(slong p=trial;;) {
            Rcpp::checkUserInterrupt();
            s.check_budget();
            if(s.recover && s.order>0) {
                const double cells=1.+s.k+double(s.k)*(s.dense?s.k:s.ndir);
                const double rows=s.order==2 && s.stratum!=0 ?
                    double(s.n)*(2*s.d+2*s.shape_size+s.shape_size*s.shape_size+6):0;
                // Conservative work admission estimate, not an OS memory limit.
                if(cells>262144. || (rows+cells)*(128.+p/8.)>536870912. ||
                   (!s.binary && cells*(2.*p+64.)>33554432.))
                    throw Failure{"RESOURCE_EXHAUSTED","derivative work budget exceeded; use fewer directions, lower order or smaller batches"};
            }
            Evaluation e(s,p);
            auto write_start=start;
            bool writing=false;
            auto timing=[&]() {
                return Rcpp::NumericVector::create(
                    _["geometry"]=geometry+e.geometry_seconds,_["radial"]=radial+e.radial_seconds,
                    _["assembly"]=assembly+e.assembly_seconds,_["serialization"]=serialization,
                    _["native_total"]=std::chrono::duration<double>(Clock::now()-start).count());
            };
            try {
                e.run(accelerated && !retry_original,fast_derivatives && !retry_original,scouting);
                if(s.recover && s.dense) reconcile_hessian(e.hessian,s.k,s);
                s.check_budget();
                writing=true; write_start=Clock::now();
                Output output(s,p);
                output.add("nll",Vec{e.nll});
                if(s.order>0) output.add("gradient",e.gradient);
                if(s.dense) output.add("hessian",e.hessian,s.k,s.k);
                if(s.ndir) output.add("hvp",e.hvp,s.k,s.ndir);
                List result=List::create(_["status"]=s.region ? "CERTIFIED_REGION":"CERTIFIED_POINT",
                    _["bits"]=static_cast<int>(p),_["terms"]=e.terms,_["method"]=e.methods,
                    _["workers_effective"]=e.workers_effective,_["worker_mode"]=e.worker_modes());
                if(s.region) {result["lower"]=output.lower; result["upper"]=output.upper;}
                else {
                    result["value"]=output.values;
                    result["abs_error"]=output.errors;
                    result["nll_interval"]=output.nll_bounds(e.nll);
                }
                serialization+=std::chrono::duration<double>(Clock::now()-write_start).count();
                if(s.recover && s.dense && spec.containsElementNamed("diagnostics") &&
                   Rcpp::as<bool>(spec["diagnostics"]))
                    result["curvature"]=curvature(e.hessian,s.k,s);
                s.check_budget();
                result["timing_seconds"]=timing();
                return result;
            } catch(const Failure& failure) {
                if(writing)
                    serialization+=std::chrono::duration<double>(Clock::now()-write_start).count();
                // This status proves that even the neighboring binary64
                // numbers fail. Repeating a different integral cannot help.
                if(scouting && failure.code!="INTERNAL_ERROR" &&
                   !(s.binary && failure.code=="REPRESENTATION_LIMIT")) {
                    geometry+=e.geometry_seconds; radial+=e.radial_seconds;
                    assembly+=e.assembly_seconds;
                    ::pnd9013::reset_radial_plan();
                    scouting=false; p=initial;
                    continue;
                }
                // A tighter request can expose a difference in enclosure
                // widths. Retry the original calculation at the same outer
                // precision before reporting storage failure or raising p.
                if(!scouting && e.used_shortcut && ((writing && (failure.code=="PRECISION_LIMIT" ||
                   failure.code=="REPRESENTATION_LIMIT")) ||
                   (!writing && failure.code=="RESOURCE_EXHAUSTED"))) {
                    geometry+=e.geometry_seconds; radial+=e.radial_seconds;
                    assembly+=e.assembly_seconds;
                    ::pnd9013::reset_radial_plan();
                    retry_original=true;
                    continue;
                }
                retry_original=false;
                if(p==s.max_bits || failure.code=="REPRESENTATION_LIMIT" || failure.code=="INTERNAL_ERROR")
                    return List::create(_["status"]=failure.code,_["reason"]=failure.reason,
                           _["bits"]=static_cast<int>(p),_["workers_effective"]=e.workers_effective,
                           _["worker_mode"]=e.worker_modes(),
                           _["timing_seconds"]=timing());
                geometry+=e.geometry_seconds; radial+=e.radial_seconds; assembly+=e.assembly_seconds;
                if(s.recover) {
                    s.check_budget();
                    p=std::min<slong>(p+s.step,s.max_bits);
                } else if(p<doubling_target) {
                    p=doubling_target;
                } else {
                    doubling_target=std::min<slong>(2*p,s.max_bits);
                    // A larger precision also asks the radial Mellin rule for
                    // a smaller quadrature error under the same node cap.
                    // A moderate increase can certify the output where a full
                    // doubling exhausts that cap. Preserve every doubling tier.
                    const bool beta_refine=!s.region && s.stratum==3 && s.order>0 &&
                        p>=192 && writing && failure.code=="PRECISION_LIMIT";
                    p=beta_refine ? std::min(p+p/3,doubling_target) : doubling_target;
                }
            }
        }
    } catch(const Failure& failure) {
        return List::create(_["status"]=failure.code,_["reason"]=failure.reason);
    } catch(const std::bad_alloc&) {
        return List::create(_["status"]="RESOURCE_EXHAUSTED",_["reason"]="native memory allocation failed");
    }
}
} // namespace nj
