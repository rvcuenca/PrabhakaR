// Heuristic proposals only. All decisions are made separately on exact
// coordinates and outward enclosures. No RNG, global state or data keys.
#include <Rcpp.h>
#include <array>
#include <algorithm>
#include <cmath>
#include <vector>

namespace pn_line_search {
using Vec = std::array<double,3>;
struct Point {
    Vec v;
    double score;
};
constexpr int scale = 1 << 26;
constexpr double invalid = -1e100;
struct Search {
    Rcpp::NumericVector x;
    Rcpp::IntegerVector w;
    int n=0, m=0;
    double A, s, boundary, mu=0, V=0;
    Search(Rcpp::NumericVector X,Rcpp::IntegerVector W) : x(X), w(W) {
        if(w.size()!=x.size() || x.size()<2 || x.size()>1000)
            Rcpp::stop("invalid proposal lengths");
        for(int i=0;i<x.size();++i){
            if(!std::isfinite(x[i]) || x[i]<0 || x[i]>1 ||
               w[i]<1 || w[i]>1000) Rcpp::stop("invalid proposal data");
            n+=w[i]; m=std::max(m,w[i]); mu+=w[i]*x[i];
        }
        A=double(m)/(2*(n-m)); s=A+0.5; mu/=n;
        boundary=invalid;
        for(int i=0;i<x.size();++i) {
            V+=w[i]*(x[i]-mu)*(x[i]-mu)/n;
            if(w[i]!=m) continue;
            double b=0;
            for(int j=0;j<x.size();++j) if(j!=i)
                b+=w[j]*(std::log(2.0)-2*std::log(std::abs(x[j]-x[i])));
            boundary=std::max(boundary,b/(2*(n-m)));
        }
    }
    // Uncertified average log ratio. For beta, truncate the transformed
    // positive series. Search is allowed to miss a valid witness.
    double eval(Vec u,int family) const {
        double v=std::exp(u[1]), z=std::exp(u[2]);
        if(!(u[0]>=0 && u[0]<=1 && v>=1.0/scale && v<=8 &&
             z>=1.0/scale && z<=(family==1 ? 1-1.0/scale : 8))) return invalid;
        double g=-0.5*u[1]-boundary;
        if(family!=1){
            double h=std::lgamma(s+z)-std::lgamma(A+z)+std::lgamma(A)-std::lgamma(s);
            g+=(family==2 ? h : std::lgamma(A+z)-std::lgamma(s+z));
        }
        for(int i=0;i<x.size();++i){
            const double q=(x[i]-u[0])*(x[i]-u[0])/(2*v);
            double row;
            if(family==1) row=-s*std::log1p(q)+std::log(1-z+z*s/(A*(1+q)));
            else if(family==2) row=-(s+z)*std::log1p(q);
            else {
                if(q>300) return invalid;
                double term=1, sum=1;
                for(int j=0;j<384;++j) {
                    term*=(z+j)*q/((s+z+j)*(j+1));
                    sum+=term;
                    if(j>q && term<1e-14*sum) break;
                }
                row=std::log(sum)-q;
            }
            g+=w[i]*row/n;
        }
        return std::isfinite(g) ? g : invalid;
    }
    Point solve(double center,double variance,int f,int steps) const {
        const auto value=[&](Vec v){return Point{v,eval(v,f)};};
        const auto better=[](const Point& a,const Point& b){return a.score>b.score;};
        double raw=variance*(f==3 ? A/(A+0.3) : A+0.3);
        Vec init={center,std::log(std::max(raw,2.0/scale)),std::log(f==1?0.55:0.30)};
        std::array<Point,4> P;
        P[0]=value(init);
        for(int i=0;i<3;++i){
            Vec v=init;
            v[i]+=i ? 0.5 : (center<0.5 ? 1 : -1)*std::sqrt(variance)/2;
            P[i+1]=value(v);
        }
        for(int k=0;k<steps;++k) {
            std::sort(P.begin(),P.end(),better);
            if(P[0].score>0.0001 || P[0].score-P[3].score<1e-13) break;
            Vec c;
            for(int j=0;j<3;++j) c[j]=(P[0].v[j]+P[1].v[j]+P[2].v[j])/3;
            auto trial=[&](double factor) {
                Vec v;
                for(int j=0;j<3;++j) v[j]=c[j]+factor*(c[j]-P[3].v[j]);
                return value(v);
            };
            Point r=trial(1);
            if(better(r,P[0])) {
                Point t=trial(2);
                P[3]=better(t,r)?t:r;
            } else if(better(r,P[2])) P[3]=r;
            else {
                bool outer=better(r,P[3]);
                Point t=trial(outer ? 0.5 : -0.5);
                if(better(t,outer?r:P[3])) P[3]=t;
                else for(int i=1;i<4;++i) {
                    Vec v;
                    for(int j=0;j<3;++j) v[j]=(P[0].v[j]+P[i].v[j])/2;
                    P[i]=value(v);
                }
            }
        }
        return *std::min_element(P.begin(),P.end(),better);
    }
};
} // namespace pn_line_search

// [[Rcpp::export(rng = false)]]
Rcpp::IntegerVector pms_line_trials(Rcpp::NumericVector x, Rcpp::IntegerVector freq,
                                    int steps, int centers) {
    using namespace pn_line_search;
    if(steps<0 || steps>160 || centers<0 || centers>8)
        Rcpp::stop("invalid proposal budget");
    Search data(x,freq);
    if(!(data.V>0 && std::isfinite(data.boundary))) return Rcpp::IntegerVector(0);
    std::vector<int> idx;
    for(int i=0;i<x.size();++i) idx.push_back(i);
    std::stable_sort(idx.begin(),idx.end(),[&](int i,int j) {return freq[i]>freq[j];});
    for(int f=1;f<=3;++f) {
        for(int i=0;i<std::min(centers,1+int(x.size()));++i) {
            Rcpp::checkUserInterrupt();
            double c=data.mu, v=data.V;
            if(i>0) {
                int h=idx[i-1];
                c=x[h];
                double gap=1;
                if(h>0) gap=std::min(gap,c-x[h-1]);
                if(h+1<x.size()) gap=std::min(gap,x[h+1]-c);
                v=std::min(data.V,gap*gap);
            }
            auto a=data.solve(c,v,f,steps);
            if(a.score>1e-8) {
                int u=int(std::lround(a.v[0]*scale));
                int raw=int(std::lround(std::exp(a.v[1])*scale));
                int z=int(std::lround(std::exp(a.v[2])*scale));
                Vec b={double(u)/scale,std::log(double(raw)/scale),std::log(double(z)/scale)};
                if(data.eval(b,f)>1e-9)
                    return Rcpp::IntegerVector::create(f,u,raw,z);
            }
        }
    }
    return Rcpp::IntegerVector(0);
}
