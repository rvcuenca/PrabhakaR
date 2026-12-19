// Student likelihood, unrestricted location and positive definite scatter.
// Domain 0: 1/2 <= a <= 32. Domain 1: 1/2 <= a < infinity plus the Gaussian.
// This translation unit has no R callbacks. It may be called through the
// pointer ABI below from a checked R bridge or as a standalone library.
#include <gmp.h>
#include <mpfr.h>
#include <flint/arb.h>
#include <flint/arb_hypgeom.h>
#include <flint/arb_mat.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <tuple>
#include <stdexcept>
#include <utility>
#include <vector>

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ != 0)
#error "Student bounds require IEEE binary64 and standard rounding"
#endif
static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==8, "binary64 required");

namespace pn_value {
namespace {
using Clock=std::chrono::steady_clock;
using DV=std::vector<double>;
using LV=std::vector<long double>;
thread_local slong prec=144;
struct Numerical {};
struct Timeout {};
inline void ensure(bool yes) { if (!yes) throw Numerical{}; }
struct Budget {
    Clock::time_point start=Clock::now();
    double seconds;
    explicit Budget(double s): seconds(s) {}
    double elapsed() const { return std::chrono::duration<double>(Clock::now()-start).count(); }
    void poll() const { if(elapsed()>=seconds)throw Timeout{}; }
};

struct Ball {
    arb_t v;
    Ball(){arb_init(v);}
    Ball(double x){arb_init(v);arb_set_d(v,x);}
    Ball(const Ball& x){arb_init(v);arb_set(v,x.v);}
    Ball(Ball&& x) noexcept{arb_init(v);arb_swap(v,x.v);}
    ~Ball(){arb_clear(v);}
    Ball& operator=(const Ball& x){arb_set(v,x.v);return *this;}
    Ball& operator=(Ball&& x) noexcept{arb_swap(v,x.v);return *this;}
    Ball& operator+=(const Ball& x){arb_add(v,v,x.v,prec);return *this;}
    bool finite() const { return arb_is_finite(v); }
    bool positive() const {return finite() && arb_is_positive(v);}
    double down() const {
        ensure(finite());
        arf_t x; arf_init(x); arb_get_lbound_arf(x,v,prec);
        double y=arf_get_d(x,ARF_RND_FLOOR);arf_clear(x);ensure(std::isfinite(y));return y;
    }
    double up() const {
        ensure(finite());
        arf_t x; arf_init(x); arb_get_ubound_arf(x,v,prec);
        double y=arf_get_d(x,ARF_RND_CEIL);arf_clear(x);ensure(std::isfinite(y));return y;
    }
    Ball exact_upper() const {
        ensure(finite()); Ball z; arb_get_ubound_arf(arb_midref(z.v),v,prec); return z;
    }
};
using BV=std::vector<Ball>;
inline Ball read(arb_srcptr p){Ball z; arb_set(z.v,p); return z;}
inline Ball operator+(const Ball& a,const Ball& b){Ball z; arb_add(z.v,a.v,b.v,prec);return z;}
inline Ball operator-(const Ball& a,const Ball& b){Ball z; arb_sub(z.v,a.v,b.v,prec);return z;}
inline Ball operator*(const Ball& a,const Ball& b){Ball z; arb_mul(z.v,a.v,b.v,prec);return z;}
inline Ball operator/(const Ball& a,const Ball& b){Ball z; arb_div(z.v,a.v,b.v,prec);return z;}
inline Ball small(const Ball& a,const Ball& b){Ball z; arb_min(z.v,a.v,b.v,prec);return z;}
inline Ball large(const Ball& a,const Ball& b){Ball z; arb_max(z.v,a.v,b.v,prec);return z;}
inline Ball logr(const Ball& a){ensure(a.positive());Ball z;arb_log(z.v,a.v,prec);return z;}
inline Ball gamlog(const Ball& a){Ball z;arb_lgamma(z.v,a.v,prec);return z;}
inline Ball psi(const Ball& a){Ball z;arb_digamma(z.v,a.v,prec);return z;}
inline Ball root(const Ball& a){Ball z;arb_sqrt(z.v,a.v,prec);return z;}
inline Ball expr(const Ball& a){Ball z;arb_exp(z.v,a.v,prec);return z;}
inline Ball pi(){Ball z;arb_const_pi(z.v,prec);return z;}
struct Matrix {
    arb_mat_t x;
    Matrix(int r,int c){ arb_mat_init(x,r,c); }
    ~Matrix(){arb_mat_clear(x);}
    Matrix(const Matrix&)=delete;
    Matrix& operator=(const Matrix&)=delete;
    arb_ptr ref(int i,int j){return arb_mat_entry(x,i,j);}
    Ball operator()(int i,int j) const{return read(arb_mat_entry(x,i,j));}
    void put(int i,int j,const Ball& z){arb_set(ref(i,j),z.v);}
    Ball logdet_from_cholesky()const{
        Ball result; for (slong j=0;j<arb_mat_nrows(x);j++)result+=logr((*this)(j,j));
        return 2*result;
    }
};

struct Proposal {
    DV mu,V,w;
    Proposal(int n,int d):mu(d),V(d*d),w(n,1.0){}
};
long double median(LV v) {
    auto mid=v.begin()+v.size()/2;
    std::nth_element(v.begin(),mid,v.end());
    if(v.size()%2) return *mid;
    return (*std::max_element(v.begin(),mid)+*mid)/2;
}
struct Design {
    const double *x;
    int n,d;
    LV center,Y;
    long double scale;
    Design(const double* data,int rows,int cols):x(data),n(rows),d(cols),center(d),Y(n*d){
        LV work(n),s2(n);
        for(int j=0;j<d;++j) {
            for(int i=0;i<n;++i)work[i]=x[i+n*j];
            center[j]=median(work);
            for(int i=0;i<n;++i){
                long double u=work[i]-center[j]; Y[i*d+j]=u; s2[i]+=u*u;
            }
        }
        scale=median(s2)/d;
        if(!(scale>0)) scale=*std::max_element(s2.begin(),s2.end())/d;
        ensure(scale>0 && std::isfinite(scale));
    }
    // Numerical trial only. Unverified weights are allowed, but the model
    // and every lower-bound input are independently checked below.
    Proposal propose(double a,bool robust,const Budget& time) const {
        Proposal z(n,d);
        LV mu(d),D(d*d),L(d*d),r(d),w(n,1);
        auto update=[&](long double W) {
            std::fill(mu.begin(),mu.end(),0);
            for(int i=0;i<n;++i)
                for(int j=0;j<d;++j)mu[j]+=w[i]*Y[i*d+j];
            for(int j=0;j<d;++j)mu[j]/=W;
            std::fill(D.begin(),D.end(),0);
            for(int i=0;i<n;++i){
                for(int j=0;j<d;++j)r[j]=Y[i*d+j]-mu[j];
                for(int j=0;j<d;++j){
                    long double s=w[i]*r[j];
                    for(int l=0;l<=j;++l)D[j*d+l]+=s*r[l];
                }
            }
            for(auto& q:D)q/=n;
        };
        if(robust)for(int j=0;j<d;++j)D[j*d+j]=scale;
        else update(n);
        for(int it=0;it<(robust?3000:1500);++it) {
            if(it%16==0) time.poll();
            for(int j=0;j<d;++j)for(int l=0;l<=j;++l){
                long double u=D[j*d+l];
                for(int h=0;h<l;++h)u-=L[j*d+h]*L[l*d+h];
                if(j==l){ensure(u>0);L[j*d+l]=std::sqrt(u);}
                else L[j*d+l]=u/L[l*d+l];
            }
            long double W=0,err=0;
            for(int i=0;i<n;++i){
                long double q=0;
                for(int j=0;j<d;++j){
                    long double y=Y[i*d+j]-mu[j];
                    for(int l=0;l<j;++l)y-=L[j*d+l]*r[l];
                    r[j]=y/L[j*d+j]; q+=r[j]*r[j];
                }
                long double t=(a+d/2.0L)/(a+q/2);
                ensure(t>0 && std::isfinite(t));
                W+=t;
                err=std::max(err,std::abs(t-w[i])/(t+w[i]));
                w[i]=t;
            }
            // Normalized reweighting stabilizes the Cauchy endpoint.
            if(robust){
                for(auto& t:w)t*=n/W;
                W=n;
            }
            update(W);
            if(err<2e-12L)break;
        }
        for(int j=0;j<d;++j){
            z.mu[j]=static_cast<double>(mu[j]+center[j]);
            ensure(std::isfinite(z.mu[j]));
            for(int l=0;l<=j;++l){
                double aij=static_cast<double>(D[j*d+l]);ensure(std::isfinite(aij));
                z.V[j*d+l]=z.V[l*d+j]=aij;
            }
        }
        for(int i=0;i<n;++i){z.w[i]=static_cast<double>(w[i]);ensure(std::isfinite(z.w[i]) && z.w[i]>0);}
        return z;
    }
};

Ball sqnorm(const Matrix& Y,int d,int i){
    Ball z;
    for(int j=0;j<d;++j)arb_addmul(z.v,arb_mat_entry(Y.x,j,i),arb_mat_entry(Y.x,j,i),prec);
    return z;
}
Ball cauchy_gap(const Matrix& Y,int n,int d,const Budget& time){
    // Isometric symmetric vectorization of P_i - I/m. P_i is a
    // normalized outer product of the lifted vector (Y_i,1).
    int m=d+1, h=m*(m+1)/2;
    Ball b=m/2.0,inv_m=Ball(1)/m,s2=root(2);
    Matrix S(h,n),ST(n,h);
    BV sums(h),v(m);
    for(int i=0;i<n;++i){
        if((i&255)==0)time.poll();
        for(int j=0;j<d;++j)v[j]=Y(j,i);
        v[d]=1;
        Ball r=1+sqnorm(Y,d,i);ensure(r.positive());
        Ball ir=1/r;
        int idx=0;
        auto append=[&](const Ball& x){sums[idx]+=x;S.put(idx++,i,x);};
        for(int j=0;j<m;++j)append(ir*v[j]*v[j]-inv_m);
        for(int j=0;j<m;++j)for(int l=0;l<j;++l)append(s2*ir*v[j]*v[l]);
    }
    Ball sig;
    for(const auto& vj:sums){
        Ball ab;arb_abs(ab.v,vj.v);
        Ball u=ab.exact_upper();sig+=u*u;
    }
    Ball g=(b*root(sig)).exact_upper();
    // A Cholesky test on the smaller Gram matrix proves
    // lambda <= n/2 - g - b ||S||_2^2. The full SPD optimization is
    // homogeneous at a=1/2. This is curvature in trace-free directions.
    const int k=std::min(n,h);
    Matrix A(k,k),K(k,k),L(k,k);
    arb_mat_transpose(ST.x,S.x);
    if(h<=n)arb_mat_mul(A.x,S.x,ST.x,prec);
    else arb_mat_mul(A.x,ST.x,S.x,prec);
    ensure(arb_mat_is_finite(A.x));
    time.poll();
    for(int j=0;j<k;++j)for(int l=0;l<=j;++l){
        Ball x=(0-b)*A(j,l);
        if(j==l)x+=n/2.0-g;
        K.put(j,l,x);K.put(l,j,x);
    }
    // At radius 1/2, all ray curvatures remain at least exp(-sqrt(2)/2)
    // times their initial value. Need derivative >= 0 at that radius.
    for(int j=0;j<2;++j){
        Ball lam=j==0 ? Ball(n/64.0) : large(5*g,n*std::ldexp(1.,-96)).exact_upper();
        Ball c=lam*expr((0-s2)/2);
        if(!c.positive() || !arb_le(g.v,(c/2).v))continue;
        for(int i=0;i<k;++i)K.put(i,i,n/2.0-g-b*A(i,i)-lam);
        time.poll();
        if(arb_mat_cho(L.x,K.x,prec) && arb_mat_is_finite(L.x)){
            Ball gap=(g*g/(2*c)).exact_upper();
            ensure(gap.finite() && arb_is_nonnegative(gap.v));return gap;
        }
    }
    throw Numerical{};
}
Ball shape(const Ball& a,const Ball& p){return gamlog(a)-gamlog(a+p);}
Ball constant(int n,const Ball& a,const Ball& p){
    return n*(p*logr(2*pi())+shape(a,p)-a*logr(a));
}
struct Price {double lo,hi;};
struct Point {
    Proposal model;
    double a;
    Price cost;
    Point(Proposal&& p,double aa,Price c):model(std::move(p)),a(aa),cost(c){}
};

Price evaluate(const Design& data,const Proposal& trial,double aa,
               const Budget& time,double cauchy_floor){
    const int n=data.n,d=data.d,m=d+1;
    Ball a=aa,p=d/2.0,k=a+p;
    Ball cn=constant(n,a,p);
    Matrix V(d,d),L(d,d),X(d,n),Y(d,n);
    for(int j=0;j<d;++j){
        for(int l=0;l<d;++l)V.put(j,l,trial.V[j*d+l]);
        for(int i=0;i<n;++i)
            X.put(j,i,Ball(data.x[i+n*j])-trial.mu[j]);
    }
    ensure(arb_mat_cho(L.x,V.x,prec) && arb_mat_is_finite(L.x));
    arb_mat_solve_tril(Y.x,L.x,X.x,0,prec);
    ensure(arb_mat_is_finite(Y.x));
    time.poll();
    Ball val=cn+n/2.0*L.logdet_from_cholesky();
    Ball ld;
    for(int i=0;i<n;++i)ld+=logr(a+sqnorm(Y,d,i)/2);
    val+=k*ld;
    double hi=val.up();
    if(aa==.5){
        Ball gap=cauchy_gap(Y,n,d,time);
        double lo=(val-gap).down();
        ensure(lo<=hi);
        return {lo,hi};
    }

    // Centered augmented design is a unit-determinant congruence of
    // z=(x,1), preserving the determinant and leverage coefficients.
    Matrix Z(m,n),ZT(n,m),M(m,m),C(m,m),R(m,n);
    Ball W;
    for(double v:trial.w){ensure(v>0 && std::isfinite(v));W+=v;}
    ensure(W.positive());
    BV w(n),y0(n),r(n);
    for(int i=0;i<n;++i){
        w[i]=Ball(trial.w[i])*n/W;
        for(int j=0;j<m;++j){
            Ball z=j<d ? X(j,i): Ball(1);
            Z.put(j,i,z);ZT.put(i,j,w[i]*z);
        }
    }
    time.poll();
    arb_mat_mul(M.x,Z.x,ZT.x,prec);
    ensure(arb_mat_cho(C.x,M.x,prec) && arb_mat_is_finite(C.x));
    arb_mat_solve_tril(R.x,C.x,Z.x,0,prec);
    ensure(arb_mat_is_finite(R.x));
    Ball base=n/2.0*(C.logdet_from_cholesky()-m*logr(n));
    Ball risk;
    for(int i=0;i<n;++i){
        y0[i]=n/2.0*sqnorm(R,m,i);
        r[i]=w[i]*y0[i];ensure(r[i].positive());
        Ball u=r[i].exact_upper();
        if(arb_gt(u.v,risk.v))risk=u;
    }
    Ball b=m/2.0,eta;
    if(!arb_lt(risk.v,k.v)){
        // Blend two valid geometry inequalities, including constants,
        // rather than clipping a single invalid tail coefficient.
        ensure((risk-b).positive() && std::isfinite(cauchy_floor));
        eta=small(1,((risk-k)/(risk-b)).exact_upper()+std::ldexp(1.,-60)).exact_upper();
        ensure(eta.positive() && arb_le(eta.v,Ball(1).v));
        base=(1-eta)*base+eta*(cauchy_floor-constant(n,.5,p));
    }
    time.poll();
    Ball low=cn+base;
    for(int i=0;i<n;++i){
        Ball coef=(1-eta)*r[i],rr=coef+eta*b;
        ensure(rr.positive() && arb_lt(rr.v,k.v));
        Ball y=large(.5,(a-.5)*rr/(k-rr));
        low+=k*logr((a-.5)+y)+coef*logr(y0[i])-rr*logr(y);
    }
    double lo=low.down();
    ensure(lo<=hi);
    return {lo,hi};
}

Point endpoint(const Design& data,double a,const Point* c,const Budget& time){
    time.poll();
    double l0=c?c->cost.lo:0.;
    for(int pass=0;pass<2;++pass){
        try {
            Proposal trial=data.propose(a,pass==0,time);
            Price price=evaluate(data,trial,a,time,l0);
            return Point(std::move(trial),a,price);
        } catch(const Numerical&) {time.poll();}
    }
    if(!c) throw Numerical{};
    Proposal backup=c->model;
    std::fill(backup.w.begin(),backup.w.end(),1.);
    Price price=evaluate(data,backup,a,time,l0);
    return Point(std::move(backup),a,price);
}

double slab(int n,int d,double left,double right,double left_floor,double right_floor){
    // After V=2a Omega, profiled J(a)-n*shape(a,p) is concave.
    // Subtract the log-Gamma terms at both ends, use a lower chord,
    // then restore a tangent of the convex log-Gamma difference.
    ensure(.5<=left && left<right);
    Ball l=left,r=right,p=d/2.0;
    Ball L=left_floor-n*shape(l,p),H=right_floor-n*shape(r,p);
    Ball slope=(H-L)/(r-l);
    Ball t,grad;
    double x=left,y=right;
    for(int i=0;i<12;++i){
        double mid=(x+y)/2;
        t=mid;
        grad=n*(psi(t)-psi(t+p));
        if((slope+grad).positive()) y=mid;
        else x=mid;
    }
    return (n*shape(t,p)+small(L+(l-t)*grad,H+(r-t)*grad)).down();
}
double tail(int n,int d,double at,double floor){
    // The matched Gamma(A,rate=A) exponential-moment inequality
    // is valid for every a>=A including the limiting Gaussian.
    Ball A=at,p=d/2.0;
    Ball penalty=n*((A+p)*logr(A+p)-p-A*logr(A)+shape(A,p));
    ensure(penalty.positive());
    return (floor-penalty).down();
}

struct Node{
    double floor; // global endpoint lower bound
    double to_next; // global lower bound on the interval to the next key
};

int optimize(const Design& X,bool extended,int limit,const Budget& time,
             double* out,double* mu,double* omega,double* mesh){
    Point c=endpoint(X,.5,nullptr,time);
    Point best=c;
    std::map<double,Node> cover;
    auto register_point=[&](const Point& v){
        if(v.cost.hi<best.cost.hi) best=v;
        auto p=cover.emplace(v.a,Node{v.cost.lo,std::numeric_limits<double>::infinity()});
        ensure(p.second);
    };
    register_point(c);
    register_point(endpoint(X,32.,&c,time));
    double last=extended?65536.:32.;
    double inf_floor=std::numeric_limits<double>::infinity();
    if(extended){
        register_point(endpoint(X,last,&c,time));
        inf_floor=tail(X.n,X.d,last,cover.rbegin()->second.floor);
    }
    auto score=[&](const auto& l,const auto& r){
        return slab(X.n,X.d,l->first,r->first,l->second.floor,r->second.floor);
    };
    for(auto it=cover.begin();std::next(it)!=cover.end();++it)
        it->second.to_next=score(it,std::next(it));

    while(true){
        auto focus=std::min_element(cover.begin(),cover.end(),
            [](const auto& v,const auto& w){return v.second.to_next<w.second.to_next;});
        ensure(focus!=cover.end() && std::next(focus)!=cover.end());
        double lower=std::min(focus->second.to_next,inf_floor);
        double upper=best.cost.hi;
        ensure(std::isfinite(lower) && lower<=upper);
        // Test the public, outward binary64 values against the exact
        // rational 1/100, never a rounded positive tolerance.
        double gap=(Ball(upper)-lower).up();
        bool closed=arb_le((100*Ball(gap)).v,Ball(1).v);
        ensure(gap>=0.);
        bool overdue=(time.elapsed()>=time.seconds);
        bool abort=false;
        if(!closed && !overdue && lower!=inf_floor && int(cover.size())<limit){
            auto right=std::next(focus);
            double mid=std::sqrt(focus->first*right->first);
            if(focus->first<mid && mid<right->first){
                try{
                    Point v=endpoint(X,mid,&c,time);
                    // Keep the current complete cover while the new
                    // endpoint and both potential children are evaluated.
                    double l=slab(X.n,X.d,focus->first,mid,focus->second.floor,v.cost.lo);
                    double r=slab(X.n,X.d,mid,right->first,v.cost.lo,right->second.floor);
                    double parent=focus->second.to_next;
                    ensure(parent<=v.cost.hi);
                    register_point(v);
                    focus->second.to_next=std::max(parent,l);
                    cover.at(mid).to_next=std::max(parent,r);
                    continue;
                }catch(const Timeout&){overdue=true;}
                catch(const Numerical&){abort=true;}
            }
        }
        ensure(cover.begin()->first==.5 && cover.rbegin()->first==last);
        int idx=0;
        for(const auto& node:cover)mesh[idx++]=node.first;
        std::copy(best.model.mu.begin(),best.model.mu.end(),mu);
        std::copy(best.model.V.begin(),best.model.V.end(),omega); // symmetric
        out[0]=lower;out[1]=upper;out[2]=gap;out[3]=best.a;
        out[5]=idx;out[6]=inf_floor;
        if(overdue)return 2;
        if(abort)return 4;
        return closed?0:1;
    }
}

void solve(double* X, int n,int d,int extended,int bits,int limit,double seconds,
           double* out,double* mu,double* omega,double* mesh,int* status) noexcept {
    const Budget time(seconds);
    *status=3;
    std::fill(out,out+7,std::numeric_limits<double>::quiet_NaN());
    out[5]=0;
    if(n<=d||d<1||(extended!=0&&extended!=1)||bits<100||bits>1024||
       limit<2+extended||limit>1000000||!(seconds>0)||!std::isfinite(seconds))return;
    if(n>1000000||d>64){*status=6;return;}
    int h=(d+1)*(d+2)/2;
    double k=std::min(n,h);
    double balls=(12.*(d+1)+4.*h)*n+6.*k*k;
    // Admission estimate, not a process memory limit. The supervisor
    // remains responsible for an absolute working-set and wall limit.
    if(balls*(96.+bits/8.)+128.*limit>256.*1024*1024){*status=6;return;}
    if(!std::all_of(X,X+n*d,[](double x){return std::isfinite(x);}))return;
    prec=bits;
    try{
        Design data(X,n,d);
        *status=optimize(data,extended==1,limit,time,out,mu,omega,mesh);
    }catch(const Timeout&){*status=2;}
    catch(const Numerical&){*status=4;}
    catch(const std::bad_alloc&){*status=6;}
    catch(...){*status=5;}
    out[4]=time.elapsed();
    if(*status==0 && out[4]>=seconds)*status=2;
}
} // anonymous namespace
} // namespace pn_value

// Checked bridge contract. All caller-provided buffers must have at
// least the required lengths. X[n*d] is column-major; out[7] contains
// lower, upper, outward gap, a, elapsed, count, outer tail lower.
// mu[d], Omega[d*d], mesh[max_nodes]. Only status zero means success.
// 1 open, 2 soft timeout, 3 invalid, 4 unresolved, 5 internal, 6 budget.
extern "C" void pn_student_cert(double *X, int *n, int *d, int *extended,
                                int *bits, int *max_nodes, double *seconds,
                                double *out,double *mu,double *Omega,
                                double *mesh,int *status) noexcept {
    if(!status)return;
    *status=3;
    if(!X||!n||!d||!extended||!bits||!max_nodes||!seconds||!out||!mu||!Omega||!mesh)return;
    pn_value::solve(X,*n,*d,*extended,*bits,*max_nodes,*seconds,out,mu,Omega,mesh,status);
}


#include "prototype.h"
#include "linked_solver.h"
#include "beta_tree.h"

#include "ordinary_tree.h"
#include "secondary_resume.h"
