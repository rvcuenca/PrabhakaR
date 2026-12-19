#include <Rcpp.h>
// Fast numerical proposals only. No interval or global accuracy claim.
// M(z) = E[T^z], b=alpha*a+delta, m=log E[S].
// log M(z) = log Gamma(a+z) - log Gamma(a) + log Gamma(b)
//            - log Gamma(b+alpha*z) - z*m.
// Invert Gamma(s)*M(d/2-s) and its derivatives on vertical lines.

#include <Rcpp.h>
#include <complex>
#include <vector>
#include <algorithm>
#include <cmath>
namespace pn26num {
using C = std::complex<double>;
constexpr double pi = 3.14159265358979323846;
struct Jet { C val, der; };
// 9-coefficient Lanczos approximation and its analytic derivative.
// All calls have positive real part.
inline Jet lg(C z) {
    static const double k[] = {
      0.99999999999980993,676.5203681218851,-1259.1392167224028,
      771.32342877765313,-176.61502916214059,12.507343278686905,
      -0.13857109526572012,9.9843695780195716e-6,1.5056327351493116e-7};
    const bool shift=z.real()<0.5;
    const C u = shift ? z : z-1.0;
    C p=k[0], q=0.0;
    for(int j=8; j>=1; --j) {
        const C den=u+double(j), inv=std::conj(den)*(1.0/std::norm(den));
        C t=k[j]*inv;
        p+=t; q-=t*inv;
    }
    const C t=u+7.5, l=std::log(t);
    Jet y{0.91893853320467274+(u+0.5)*l-t+std::log(p), l-7.0/t+q/p};
    if (shift) {y.val-=std::log(z); y.der-=1.0/z;}
    return y;
}
struct F { C l, da, dal, dd; };
struct Law {
    double h,a,al,b,m,ma,mf,md,ca,cb,pa,pb;
    Law(int d,double a_, double al_,double delta):
       h(d*0.5),a(a_),al(al_),b(a_*al_+delta) {
       ca=std::lgamma(a); cb=std::lgamma(b);
       m=std::log(a)+cb-std::lgamma(b+al);
       pa=lg(a).der.real(); pb=lg(b).der.real();
       double p=lg(b+al).der.real();
       md=pb-p; ma=1.0/a+al*md; mf=a*md-p;
    }
    F moment(C z) const {
       const auto x=lg(a+z), y=lg(b+al*z);
       C r=pb-y.der;
       return {x.val-ca+cb-y.val-z*m, x.der-pa+al*r-z*ma,
               a*r-z*(y.der+mf), r-z*md};
    }
};
struct Line {
    double c,k,slope;
    std::vector<int> rows;
    Line(double c_,const Law& L):c(c_) {
        double z=L.h-c;
        k=lg(c).val.real()+L.moment(z).l.real();
        slope=lg(c).der.real()-lg(L.a+z).der.real()+L.al*lg(L.b+L.al*z).der.real()+L.m;
    }
};
}
// [[Rcpp::export]]
Rcpp::NumericMatrix pn26_radial(Rcpp::NumericVector u,int d,double a,double alpha,double delta) {
    using namespace pn26num;
    if (!(d>=1 && d<=64 && a>=0.49 && a<=33 && alpha>=0.12 && alpha<=1.000001 &&
          delta>=0.03 && delta<=33)) Rcpp::stop("Proposal kernel was called outside its numerical range.");
    int n=u.size();
    Rcpp::NumericMatrix y(n,5);
    std::fill(y.begin(),y.end(),NA_REAL);
    const Law L(d,a,alpha,delta);
    const double A=a+L.h;
    std::vector<Line> lines;
    double c=std::min(A/2,2.0);
    lines.emplace_back(c,L);
    while(A-c>0.56) {
        c=std::min(A-0.45,c+std::min(2.6*std::sqrt(c),0.72*(A-c)));
        lines.emplace_back(c,L);
    }
    std::vector<double> lu(n);
    std::vector<int> small;
    for (int i=0;i<n;++i) {
        if (!std::isfinite(u[i]) || u[i]<0 || u[i]>1e14) continue;
        if (u[i]<=0.4*a/A) {small.push_back(i); continue;}
        lu[i]=std::log(u[i]);
        double best=1e300;
        int id=0;
        for (int j=0;j<(int)lines.size();++j) {
            const auto &v=lines[j];
            double z=v.k-v.c*lu[i];
            if (z<best) {best=z;id=j;}
        }
        lines[id].rows.push_back(i);
    }
    if (!small.empty()) {
        // Small arguments. Evaluate g and -g' together by Horner.
        F M[18];
        for(int k=0;k<=17;++k) M[k]=L.moment(L.h+k);
        const double h0=M[0].l.real();
        for(auto& v:M) v.l=std::exp(v.l.real()-h0);
        for(int i:small) {
            double z=0,w=0,ta=0,tf=0,td=0;
            for(int k=16;k>=0;--k) {
                double p=M[k].l.real(), r=-u[i]/(k+1.0);
                z=p+r*z; w=M[k+1].l.real()+r*w;
                ta=p*M[k].da.real()+r*ta;
                tf=p*M[k].dal.real()+r*tf;
                td=p*M[k].dd.real()+r*td;
            }
            if (!(z>0 && w>0)) continue;
            y(i,0)=h0+std::log(z); y(i,1)=w/z;
            y(i,2)=ta/z; y(i,3)=tf/z; y(i,4)=td/z;
        }
    }
    for(const auto& v:lines) {
        if(v.rows.empty()) continue;
        double far=0.0;
        for (int i:v.rows) far=std::max(far,std::abs(lu[i]-v.slope));
        const double span=std::min(v.c,A-v.c);
        const double dt=std::min(1.0,2*pi/(39.0/span+far+0.5));
        std::vector<F> table;
        bool done=false;
        for(int j=0;j<=900;++j) {
            C s(v.c,dt*j);
            F f=L.moment(L.h-s);
            f.l=std::exp(lg(s).val+f.l-v.k);
            if(j==0) f.l*=0.5;
            f.da*=f.l; f.dal*=f.l; f.dd*=f.l;
            table.push_back(f);
            if(j>8 && std::norm(f.l)<1e-38) {done=true;break;}
        }
        if(!done) continue;
        for(int i:v.rows) {
            double t=-dt*lu[i];
            C phase(1.,0.), unit(std::cos(t),std::sin(t));
            double z=0,w=0,ta=0,tf=0,td=0;
            int j=0;
            for(const auto &f:table) {
                C b=phase*f.l;
                z+=b.real(); w+=b.imag()*j;
                ta+=(phase*f.da).real(); tf+=(phase*f.dal).real();
                td+=(phase*f.dd).real();
                phase*=unit; ++j;
            }
            double post=(v.c-dt*w/z)/u[i];
            if(!(z*dt>1e-6 && post>0.0 && std::isfinite(post))) continue;
            y(i,0)=v.k-v.c*lu[i]+std::log(z*dt/pi); y(i,1)=post;
            y(i,2)=ta/z; y(i,3)=tf/z; y(i,4)=td/z;
        }
    }
    return y;
}
