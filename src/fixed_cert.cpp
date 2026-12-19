// Fixed-shape, free-location/scatter PN global value certificate.
// Inputs and outputs are column-major binary64. FLINT/Arb encloses all proof
// arithmetic. No convergence of a numerical optimizer is assumed here.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <memory>
#include <vector>
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/arb_mat.h>
#include <flint/arb_hypgeom.h>
#include <stdexcept>
#include "fixed_ordinary.h"

namespace pnfix {
struct Refusal {};
struct Timeout {};
inline void demand(bool b) { if (!b) throw Refusal{}; }
struct Ball {
    arb_t a;
    Ball() { arb_init(a); }
    ~Ball() { arb_clear(a); }
    Ball(const Ball &b) {arb_init(a); arb_set(a,b.a);}
    Ball& operator=(const Ball &b) {arb_set(a,b.a); return *this;}
    operator arb_ptr() {return a;}
    operator arb_srcptr() const {return a;}
};
struct Matrix {
    arb_mat_t v;
    Matrix(int r,int c) {arb_mat_init(v,r,c);}
    Matrix(const Matrix&)=delete;
    Matrix& operator=(const Matrix&)=delete;
    ~Matrix() {arb_mat_clear(v);}
    arb_ptr operator()(int i,int j){return arb_mat_entry(v,i,j);}
};
using Vec=std::vector<Ball>;
using Clock=std::chrono::steady_clock;
struct Timer {
    Clock::time_point start;
    double seconds;
    explicit Timer(double s):start(Clock::now()),seconds(s){}
    double age() const {return std::chrono::duration<double>(Clock::now()-start).count();}
    void check() const {if (age() >= seconds) throw Timeout{};}
};
inline void fin(arb_srcptr x){demand(arb_is_finite(x));}
inline void pos(arb_srcptr x){fin(x); demand(arb_is_positive(x));}
inline void bound(arb_ptr y,arb_srcptr x,bool upper,slong bits) {
    fin(x);
    arf_t z;
    arf_init(z);
    if (upper) arb_get_ubound_arf(z,x,bits);
    else arb_get_lbound_arf(z,x,bits);
    arb_set_arf(y,z);
    arf_clear(z);
    fin(y);
}
inline double directed(arb_srcptr x,bool upper,slong bits) {
    Ball y;
    bound(y,x,upper,bits);
    double t=arf_get_d(arb_midref(y.a),upper?ARF_RND_CEIL:ARF_RND_FLOOR);
    demand(std::isfinite(t));
    // Recheck the conversion against the exact directed dyadic endpoint.
    Ball r;
    arb_set_d(r,t);
    demand(upper?arb_ge(r,y):arb_le(r,y));
    return t;
}
inline double midpoint(arb_srcptr x) {
    fin(x);
    double z=arf_get_d(arb_midref(x),ARF_RND_NEAR);
    demand(std::isfinite(z));
    return z;
}

// Mean-one normalized precision. g(u)=E[T^p exp(-uT)], W=-(log g)'.
// The two point evaluations for h use monotonicity at a radius interval.
#include "mellin_fallback.h"
struct Kernel {
    std::unique_ptr<MellinFallback> aux;
    int family;
    slong bits;
    Ball a,delta,alpha,p,k,k1,m,omega,betaK,betaK1,betaMean,logbase,one;
    std::unique_ptr<PNOrd> ord;
    Kernel(int f,const double* s,int d,slong b):family(f),bits(b) {
        arb_set_d(a,s[0]); arb_set_d(delta,s[1]);
        arb_set_d(alpha,f==3?s[2]:1.);
        arb_set_d(p,d/2.0); arb_one(one);
        arb_add(k,a,p,b); arb_add_ui(k1,k,1,b);
        if (f==3) {
            ord.reset(new PNOrd(a,delta,alpha,p,b));
            return;
        }
        Ball u,v;
        arb_lgamma(logbase,k,b); arb_lgamma(u,a,b);
        arb_sub(logbase,logbase,u,b);
        if (f==1) {
            arb_add(u,a,delta,b);
            arb_div(m,a,u,b);
            arb_add(betaK,k,delta,b); arb_add_ui(betaK1,betaK,1,b);
            arb_div(betaMean,k,betaK,b); arb_div(betaMean,betaMean,m,b);
            arb_lgamma(v,u,b); arb_add(logbase,logbase,v,b);
            arb_lgamma(v,betaK,b); arb_sub(logbase,logbase,v,b);
        } else {
            arb_mul(omega,a,delta,b);
            demand(arb_lt(omega,one));
            arb_add(m,a,omega,b);
        }
        pos(m); arb_log(u,m,b); arb_submul(logbase,p,u,b); fin(logbase);
    }
    void eval(arb_ptr y,arb_srcptr u,bool wh) {
        fin(u); demand(arb_is_nonnegative(u) && arb_is_exact(u));
        const slong b=bits;
        Ball v,z,r,D,N;
        if (family==1) {
            arb_div(v,u,m,b); arb_neg(v,v);
            arb_hypgeom_1f1(D,k,betaK,v,0,b);
            pos(D);
            if (wh) {
                arb_hypgeom_1f1(N,k1,betaK1,v,0,b);
                arb_div(y,N,D,b); arb_mul(y,y,betaMean,b);
            } else {
                arb_log(r,D,b); arb_add(y,logbase,r,b); arb_neg(y,y);
            }
        } else if (family==2) {
            // g(u) = exp(logbase) z^k (1-omega + c*k*z), z=m/(m+u).
            arb_add(v,m,u,b); arb_div(z,m,v,b);
            arb_mul(N,delta,k,b); arb_mul(N,N,z,b);
            arb_sub(D,one,omega,b); arb_add(D,D,N,b); pos(D);
            if (wh) {
                arb_div(r,N,D,b); arb_add(y,k,r,b); arb_div(y,y,v,b);
            } else {
                arb_log(r,z,b); arb_log(y,D,b); arb_addmul(y,k,r,b);
                arb_add(y,y,logbase,b); arb_neg(y,y);
            }
        } else {
            if (!(wh?ord->weight(y,u):ord->h(y,u))) {
                if(!aux)aux.reset(new MellinFallback(a,delta,alpha,p,bits));
                demand(aux->eval(y,u,wh));
            }
        }
        if (wh) pos(y); else fin(y);
    }
    // Prove u W(u) > target for every u >= U.
    void tail(arb_ptr U,arb_srcptr target) {
        const slong b=bits;
        demand(arb_gt(k,target)); pos(target);
        if (family==3) {
            demand(ord->tail(U,target));
            pos(U); bound(U,U,true,b); return;
        }
        Ball diff,w,r,t;
        arb_sub(diff,k,target,b);
        if (family==2) {
            // u W >= ku/(m+u).
            arb_mul(t,m,target,b); arb_div(t,t,diff,b);
            arb_add_ui(t,t,1,b); bound(U,t,true,b); pos(U);
            arb_mul(t,U,diff,b); arb_mul(w,m,target,b); demand(arb_gt(t,w));
            return;
        }
        // V=u W for beta satisfies u V' = V(V+1-k-delta)+(k-V)u/m.
        // At V=target, the RHS is increasing in u and positive from U on.
        // V(U)>target therefore excludes any subsequent downward crossing.
        arb_sub(t,betaK,target,b); arb_sub_ui(t,t,1,b);
        arb_mul(t,t,target,b); arb_mul(t,t,m,b); arb_div(t,t,diff,b);
        arb_set_ui(w,40); arb_add_ui(t,t,1,b); arb_max(t,w,t,b);
        bound(U,t,true,b); pos(U);
        arb_add_ui(r,target,1,b); arb_sub(r,r,betaK,b);
        arb_mul(r,r,target,b); arb_mul(t,U,diff,b); arb_div(t,t,m,b); arb_add(r,r,t,b);
        pos(r);
        for (int j=0;j<20;++j) {
            eval(w,U,true); arb_mul(w,U,w,b);
            if (arb_gt(w,target)) return;
            arb_mul_2exp_si(U,U,1);
        }
        throw Refusal{};
    }
};

struct Geometry {
    int n,d;
    slong bits;
    Matrix Z,M,L,WZ,R;
    Vec origin;
    Ball b,ld;
    Geometry(const double* x,int n_,int d_,slong bits_):
        n(n_),d(d_),bits(bits_),Z(n,d+1),M(d+1,d+1),L(d+1,d+1),
        WZ(d+1,n),R(d+1,n),origin(d) {
        for (int j=0;j<d;++j) {
            arb_set_d(origin[j],x[n*j]);
            for (int i=0;i<n;++i) {
                arb_set_d(Z(i,j),x[i+n*j]);
                arb_sub(Z(i,j),Z(i,j),origin[j],bits);
            }
        }
        for (int i=0;i<n;++i) arb_one(Z(i,d));
    }
    // M = sum_i w_i z_i z_i' / n, q_i = z_i' M^-1 z_i / 2.
    // In the fixed-point equations the radius is q_i - 1/(2 mean w).
    void solve(const Vec& weights,Vec& q,bool logdet=false) {
        for (int i=0;i<n;++i) {
            pos(weights[i]);
            for (int j=0;j<=d;++j) arb_mul(WZ(j,i),weights[i],Z(i,j),bits);
        }
        arb_mat_mul(M.v,WZ.v,Z.v,bits);
        for (int j=0;j<=d;++j) for (int k=0;k<=j;++k) {
            arb_div_ui(M(j,k),M(j,k),n,bits);
            if (j!=k) arb_set(M(k,j),M(j,k));
        }
        demand(arb_mat_cho(L.v,M.v,bits));
        arb_inv(b,M(d,d),bits); arb_mul_2exp_si(b,b,-1); pos(b);
        arb_mat_transpose(WZ.v,Z.v);
        arb_mat_solve_tril(R.v,L.v,WZ.v,0,bits);
        for (int i=0;i<n;++i) {
            arb_zero(q[i]);
            for (int j=0;j<=d;++j) arb_addmul(q[i],R(j,i),R(j,i),bits);
            arb_mul_2exp_si(q[i],q[i],-1); pos(q[i]);
        }
        if (logdet) {
            // Schur complement equals Omega(weights).
            Ball a;
            arb_zero(ld);
            for (int j=0;j<=d;++j) {
                pos(L(j,j)); arb_log(a,L(j,j),bits); arb_add(ld,ld,a,bits);
            }
            arb_mul_2exp_si(ld,ld,1);
            arb_log(a,M(d,d),bits); arb_sub(ld,ld,a,bits); fin(ld);
        }
    }
    void model(double* mu,double* V) {
        Ball t,u;
        for (int j=0;j<d;++j) {
            arb_div(t,M(j,d),M(d,d),bits); arb_add(u,t,origin[j],bits);
            mu[j]=midpoint(u);
            for (int k=0;k<=j;++k) {
                arb_mul(u,t,M(k,d),bits); arb_sub(u,M(k,j),u,bits);
                V[j+d*k]=V[k+d*j]=midpoint(u);
            }
        }
    }
};

// Certify the density and a regret bound for the represented binary64 point.
// At a global optimizer star, concavity of h implies
// F(c)-F(star) <= n/2 log(det Om_c/det Om_l) + sum hi_i u_i(c) - np.
inline int price(const double* x,const double* mu,const double* V,int n,int d,
                 slong bits,Kernel& K,const Vec& hi,arb_srcptr ldlo,
                 double* out,const Timer& timer) {
    Matrix A(d,d),L(d,d),Y(d,n),Z(d,n);
    Ball t,u,ld,score,risk,loss,tmp,a,b,v,lo,up;
    for (int j=0;j<d;++j) {
        for (int k=0;k<d;++k) arb_set_d(A(j,k),V[j+k*d]);
        arb_set_d(t,mu[j]);
        for (int i=0;i<n;++i) {
            arb_set_d(Y(j,i),x[i+j*n]);
            arb_sub(Y(j,i),Y(j,i),t,bits);
        }
    }
    demand(arb_mat_cho(L.v,A.v,bits));
    arb_mat_solve_tril(Z.v,L.v,Y.v,0,bits);
    arb_zero(ld);
    for (int j=0;j<d;++j) {
        pos(L(j,j)); arb_log(t,L(j,j),bits); arb_add(ld,ld,t,bits);
    }
    arb_mul_2exp_si(ld,ld,1);
    arb_const_pi(t,bits); arb_mul_2exp_si(t,t,1); arb_log(t,t,bits);
    arb_mul_ui(score,t,d,bits); arb_add(score,score,ld,bits);
    arb_mul_ui(score,score,n,bits); arb_mul_2exp_si(score,score,-1);
    arb_sub(risk,ld,ldlo,bits); arb_sub_ui(risk,risk,d,bits);
    arb_mul_ui(risk,risk,n,bits); arb_mul_2exp_si(risk,risk,-1);
    for (int i=0;i<n;++i) {
        if (!(i%32)) timer.check();
        arb_zero(u);
        for (int j=0;j<d;++j) arb_addmul(u,Z(j,i),Z(j,i),bits);
        arb_mul_2exp_si(u,u,-1); fin(u);
        arb_addmul(risk,hi[i],u,bits);
        bound(a,u,false,bits); if (arb_is_negative(a)) arb_zero(a);
        bound(b,u,true,bits);
        K.eval(t,a,false); K.eval(v,b,false);
        arb_union(tmp,t,v,bits); arb_add(score,score,tmp,bits);
    }
    fin(score); fin(risk); demand(!arb_is_negative(risk));
    arb_sub(loss,score,risk,bits);
    out[0]=directed(loss,false,bits);
    out[1]=directed(score,true,bits);
    demand(out[0]<=out[1]);
    arb_set_d(lo,out[0]); arb_set_d(up,out[1]);
    arb_sub(tmp,up,lo,bits); out[2]=directed(tmp,true,bits);
    arb_set_d(tmp,out[2]); arb_mul_ui(tmp,tmp,100,bits);
    return arb_le(tmp,K.one)?0:1;
}

inline int run(const double *x,int n,int d,int f,const double *s,slong bits,
               int maxiter,const Timer &timer,double *out,double *mu,double *V,
               double *wl,double *wh) {
    if (d<1 || n<=d || f<1 || f>3 || bits<96 || bits>2048 ||
        maxiter<1 || maxiter>100000 || !(timer.seconds>0) ||
        !std::isfinite(timer.seconds)) return 3;
    if (d>64 || n>100000 || n*(d+1)>200000) return 6;
    if (!(s[0]>.5 && s[1]>0) || !std::isfinite(s[0]) || !std::isfinite(s[1]) ||
        (f==3 && !(s[2]>0 && s[2]<1))) return 3;
    if (f==2) {
        Ball a,c,t;
        arb_set_d(a,s[0]); arb_set_d(c,s[1]); arb_mul(t,a,c,128);
        arb_one(a); if (!arb_lt(t,a)) return 3;
    }
    for (int i=0;i<n*d;++i) if (!std::isfinite(x[i])) return 3;
    // Use a common effective proof precision including PNOrd.
    if (f==3 && bits<384) bits=384;
    out[5]=double(bits);
    Kernel K(f,s,d,bits);
    Geometry G(x,n,d,bits);
    Vec lo(n),hi(n),ql(n),qh(n),c(n);
    Ball fmax,t,eps,thresh,target,w0,zero,bl,bh,ux,uy,xw,yw,limit;
    for (auto& ci:c) arb_one(ci);
    // Verify an anchor c with all leverages c_i q_i(c) strictly below k.
    // The sum of the leverages on an affine r-flat is at most n(r+1)/2
    // by projecting the whitened tight frame onto the lifted span.
    // The complement therefore carries at least n(d-r)/2. Since each
    // c_i q_i(c) < p+a, (n-m_H)(p+a) > n(d-r)/2, proving attainment.
    bool anchored=false;
    for (int j=0;j<=256;++j) {
        timer.check();
        G.solve(c,ql);
        arb_zero(fmax);
        for (int i=0;i<n;++i) {
            arb_mul(t,c[i],ql[i],bits); bound(t,t,true,bits);
            if (arb_gt(t,fmax)) arb_set(fmax,t);
        }
        if (arb_lt(fmax,K.k)) {anchored=true; break;}
        for (int i=0;i<n;++i) {
            arb_set_d(t,(d+1)*.5);
            arb_div(t,t,ql[i],bits); arb_get_mid_arb(c[i],t);
        }
    }
    demand(anchored);
    arb_add(t,fmax,K.k,bits); arb_mul_2exp_si(t,t,-1);
    bound(target,t,true,bits); demand(arb_lt(target,K.k));
    K.tail(thresh,target);
    K.eval(w0,zero,true); bound(w0,w0,true,bits); pos(w0);
    for (int i=0;i<n;++i) {
        arb_div(t,ql[i],thresh,bits); bound(t,t,false,bits);
        if (!i || arb_lt(t,eps)) arb_set(eps,t);
    }
    pos(eps); out[6]=directed(eps,false,bits);
    demand(out[6]>0); arb_set_d(eps,out[6]);
    for (int i=0;i<n;++i) {
        arb_mul(t,c[i],eps,bits); bound(lo[i],t,false,bits);
        arb_set(hi[i],w0); pos(lo[i]); demand(arb_le(lo[i],hi[i]));
    }
    // Minimum ratio exclusion: if w_i/c_i=t<=eps is smallest then
    // u_i(w)<=q_i(c)/t, hence w_i>=W(q_i(c)/t)>t*c_i, impossible.
    arb_set_d(limit,1.0+std::min(1e-6,0.003/(double(n)*d)));
    for (int j=1;j<=maxiter;++j) {
        timer.check();
        G.solve(lo,ql); arb_set(bl,G.b);
        G.solve(hi,qh); arb_set(bh,G.b);
        bool done=true;
        for (int i=0;i<n;++i) {
            if (!(i%32)) timer.check();
            // Loewner monotonicity of inverses and decreasing W.
            arb_sub(ux,ql[i],bh,bits); bound(ux,ux,true,bits);
            arb_sub(uy,qh[i],bl,bits); bound(uy,uy,false,bits);
            if (arb_is_negative(uy)) arb_zero(uy);
            demand(arb_ge(ux,uy));
            K.eval(xw,ux,true); K.eval(yw,uy,true);
            bound(xw,xw,false,bits); bound(yw,yw,true,bits);
            if (arb_gt(xw,lo[i])) arb_set(lo[i],xw);
            if (arb_lt(yw,hi[i])) arb_set(hi[i],yw);
            demand(arb_le(lo[i],hi[i]));
            arb_mul(t,lo[i],limit,bits);
            if (!arb_le(hi[i],t)) done=false;
        }
        out[3]=double(j);
        if (done) break;
    }
    timer.check();
    // Round the final weight box outwards and price that exact exported box.
    for (int i=0;i<n;++i) {
        wl[i]=directed(lo[i],false,bits); wh[i]=directed(hi[i],true,bits);
        demand(wl[i]>0 && wl[i]<=wh[i]);
        arb_set_d(lo[i],wl[i]); arb_set_d(hi[i],wh[i]);
        arb_add(t,lo[i],hi[i],bits); arb_mul_2exp_si(c[i],t,-1);
    }
    G.solve(c,ql);
    G.model(mu,V);
    G.solve(lo,ql,true);
    return price(x,mu,V,n,d,bits,K,hi,G.ld,out,timer);
}
} // namespace pnfix

// Preconditions of this private ABI: valid buffers, X of length n*d,
// shape[3], out[7], mu[d], Omega[d*d], wl[n], wh[n].
extern "C" void pn_fixed_cert(double *X,int *n,int *d,int *family,double *shape,
        int *bits,int *maxiter,double *seconds,double *out,double *mu,double *Omega,
        double *wl,double *wh,int *status) noexcept {
    pnfix::Timer timer(*seconds);
    for (int j=0;j<7;++j) out[j]=0;
    try {
        *status=pnfix::run(X,*n,*d,*family,shape,*bits,*maxiter,timer,out,mu,Omega,wl,wh);
        if (*status<=1) timer.check();
    } catch (const pnfix::Timeout&) {*status=2;}
      catch (const pnfix::Refusal&) {*status=4;}
      catch (const std::range_error&) {*status=4;}
      catch (const std::bad_alloc&) {*status=6;}
      catch (...) {*status=5;}
    out[4]=timer.age();
}
#include "moving_box.h"
// The selected raw weights are only proposals for the represented geometry.
extern "C" int pn_beta_price(double* x,int n,int d,int bits,double* out,
                            double* w,double* mu,double* omega) noexcept {
    using namespace pnfix;
    try{
        Timer timer(1e8);
        cell::pr=bits;
        double s[3]={out[3],out[4],1};
        Kernel K(1,s,d,bits);
        Geometry G(x,n,d,bits);
        Vec t(n),q(n),hi(n,cell::real(d+1));
        for(int i=0;i<n;++i){
            demand(std::isfinite(w[i])&&w[i]>0);
            t[i]=cell::divi(cell::real(w[i]),K.m);
        }
        G.solve(t,q,true);G.model(mu,omega);
        double price_out[7]={};
        price(x,mu,omega,n,d,bits,K,hi,G.ld,price_out,timer);
        out[1]=price_out[1];demand(out[0]<=out[1]);
        out[2]=cell::up(cell::sub(cell::real(out[1]),cell::real(out[0])));
        return arb_le(cell::mul(cell::real(out[2]),cell::real(100)),cell::real(1))?0:1;
    }catch(...){return 4;}
}

#include "ordinary_vertex.h"

#include "bridge37.h"
#include "stationary38.h"
