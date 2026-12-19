// Arbitrary-precision fallback for the five-family total-value problem.
// The R layer alone decides comparisons, with exact fractions.
#include <Rcpp.h>
#include <cmath>
#include <cfenv>
#include <cfloat>
#include <limits>
#include <algorithm>
#include <vector>
#include <stdexcept>
#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <flint/arb_hypgeom.h>
#include <flint/acb.h>
#include <flint/fmpq.h>

namespace pn32 {
using namespace Rcpp;
struct Miss {};
static thread_local slong pr = 160;
struct B {
    arb_t a;
    B(){arb_init(a);}
    B(double x){arb_init(a); arb_set_d(a,x);}
    B(const B& b){arb_init(a);arb_set(a,b.a);}
    ~B(){arb_clear(a);}
    B& operator=(const B& b){arb_set(a,b.a);return *this;}
    operator arb_ptr(){return a;}
    operator arb_srcptr() const{return a;}
};
void fin(const B& x){if(!arb_is_finite(x)) throw Miss();}
void pos(const B& x){fin(x); if(!arb_is_positive(x)) throw Miss();}
B operator+(const B& x,const B& y){B b;arb_add(b,x,y,pr);return b;}
B operator-(const B& x,const B& y){B b;arb_sub(b,x,y,pr);return b;}
B operator-(const B& x){B b;arb_neg(b,x);return b;}
B operator*(const B& x,const B& y){B b;arb_mul(b,x,y,pr);return b;}
B operator/(const B& x,const B& y){B b;arb_div(b,x,y,pr);return b;}
B logb(const B& x){pos(x);B b;arb_log(b,x,pr);fin(b);return b;}
B expb(const B& x){B b;arb_exp(b,x,pr);fin(b);return b;}
B powb(const B& x,const B& y){pos(x);B b;arb_pow(b,x,y,pr);fin(b);return b;}
B lgb(const B& x){pos(x);B b;arb_hypgeom_lgamma(b,x,pr);fin(b);return b;}
B pib(){B b;arb_const_pi(b,pr);return b;}
B hull(const B& x,const B& y){B b;arb_union(b,x,y,pr);fin(b);return b;}
B sqp(const B& x){B b;arb_sqrtpos(b,x,pr);fin(b);return b;}
B edge(const B& x,bool up){
    fin(x); arf_t a;arf_init(a);
    if(up)arb_get_ubound_arf(a,x,pr);else arb_get_lbound_arf(a,x,pr);
    B b;arb_set_arf(b,a);arf_clear(a);fin(b);return b;
}
B rational(std::string s){
    fmpq_t v; fmpq_init(v);
    if (fmpq_set_str(v,s.c_str(),10)!=0 || fmpz_is_zero(fmpq_denref(v))) {
        fmpq_clear(v);stop("Invalid exact coordinate.");
    }
    fmpq_canonicalise(v); B b;arb_set_fmpq(b,v,pr);fmpq_clear(v);fin(b);return b;
}
std::string endpt(const B& x,bool up){
    B b=edge(x,up);
    fmpq_t v;fmpq_init(v);
    arf_get_fmpq(v,arb_midref(b.a));
    char *s=fmpq_get_str(NULL,10,v);std::string a(s);
    flint_free(s);fmpq_clear(v);return a;
}
struct Mat {
    arb_mat_t m;
    Mat(int d){arb_mat_init(m,d,d);}
    ~Mat(){arb_mat_clear(m);}
    Mat(const Mat&)=delete;
    Mat& operator=(const Mat&)=delete;
    arb_ptr at(int i,int j){return arb_mat_entry(m,i,j);}
    B det(){B b;arb_mat_det(b,m,pr);pos(b);return b;}
};
#include "radial_complete.h"

struct Shape {
    int f,d;
    B a,v,de,al,k;
    Shape(int f_,int d_,const std::vector<B>& x):f(f_),d(d_),a(x.at(0)),v(0),de(1),al(1),k(a+B(.5*d)){
        if(f==2)v=x.at(1);
        if(f>=3)de=x.at(1);
        if(f==4)al=x.at(2);
    }
    // Every fixed valid level is tried again as the box contracts.
    B logA(const B& r,int lev) const {
        bool have=false; B best;
        for(int j=0;j<=(f<=2?0:lev);++j){
            try{
                B a0=radial(f,a,v,de,al,r,d,j).first;
                if(!have||mag_cmp(arb_radref(a0.a),arb_radref(best.a))<0)best=a0;
                have=true;
            }catch(const Miss&){}
        }
        if(!have)throw Miss();
        return best;
    }
    B dualLower(const B& w,int lev) const {
        B best; bool have=false;
        auto trial=[&](B x){
            try{
                B b=w+x; pos(b);
                B z=edge(k*logb(b)-logA(w/b,lev)-x,false);
                if(!have||arb_gt(z,best))best=z;
                have=true;
            }catch(const Miss&){}
        };
        // Extra probe at x=k is exact for a vanishing weight.
        trial(k);
        for(int s=2;s<=lev+2;++s)
            for(int j=1;j<s;++j)trial(B(j)/B(s-j));
        if(!have)throw Miss();
        return best;
    }
};
std::vector<B> readvec(CharacterVector y){
    std::vector<B> ans; ans.reserve(y.size());
    for(int i=0;i<y.size();++i)ans.push_back(rational(as<std::string>(y[i])));
    return ans;
}
#include "compact33.h"
#include "univar34.h"
#include "pin34.h"
#include "betavertex34.h"
#include "betabox34.h"
#include "floors34.h"
#include "regret34.h"
#include "contract34.h"
#include "closed35.h"
#include "ordinary35.h"
#include "enclose35.h"
#include "tangent35.h"
#include "joint35.h"
#include "project35.h"
#include "cubic35.h"
#include "physical36.h"
#include "packet37.h"
List run(List req){
    int bits=as<int>(req["bits"]), lev=as<int>(req["level"]);
    if(bits<64 || lev<0 || lev>INT_MAX-3)stop("Unrepresentable precision or grid.");
    pr=bits;
    int n=as<int>(req["n"]),d=as<int>(req["d"]),D=d+1;
    if(n<1||n>1000||d<1||d>8)stop("Dimension error.");
    if(req.containsElementNamed("packet37"))return packet37::run(req,n,d);
    if(req.containsElementNamed("physical36"))return phys36::run(req,n,d);
    if(req.containsElementNamed("pin34"))return pin34(req,n,d);
    if(req.containsElementNamed("betabox34"))return betabox34(req,n,d);
    if(req.containsElementNamed("vertex34"))return vertex34(req,n,d);
    if(req.containsElementNamed("floors34"))return floors34(req,n,d);
    if(req.containsElementNamed("regret34"))return regret34(req,n,d);
    if(req.containsElementNamed("contract34"))return contract34(req,n,d);
    if(req.containsElementNamed("joint35"))return joint35(req,n,d);
    if(req.containsElementNamed("project35"))return project35(req,n,d);
    if(req.containsElementNamed("cubic35"))return cubic35run(req,n,d,lev);
    int f=as<int>(req["family"]);
    if(req.containsElementNamed("univar34"))return univar34(req,n,d);
    const B half(.5), one(1), p(.5*d), nh(.5*n);
    B base=B(n)*p*(one+logb(B(2)*pib()));
    if(f==0){
        B G=base+nh*logb(rational(as<std::string>(req["detS"])));
        B lb=G-nh*logb(rational(as<std::string>(req["R"])));
        if(req.containsElementNamed("balance")){
            List options=req["balance"];
            for(int j=0;j<options.size();++j) {
                List opt=options[j];
                auto w=readvec(opt["b"]),h=readvec(opt["h"]);
                if(w.size()!=size_t(n)||h.size()!=w.size())stop("Invalid anchor.");
                B t=logb(rational(as<std::string>(opt["det"])));
                B err=rational(as<std::string>(opt["positive"]));
                for(int i=0;i<n;++i)t=t-h[i]*logb(w[i]);
                t=t-err*B(as<int>(req["M"]))*logb(B(2));
                lb=max32_radial(lb,G+nh*t);
            }
        }
        return List::create(_["gl"]=endpt(G,false),_["gu"]=endpt(G,true),
                            _["floor"]=endpt(lb,false));
    }
    if(f<1||f>4)stop("Bad family.");
    const int h=(f==1?1:(f==4?3:2));
    auto lo=readvec(req["lo"]),hi=readvec(req["hi"]);
    if(hi.size()!=lo.size()||lo.size()<static_cast<size_t>(h))stop("Incomplete chart.");
    std::vector<B> z(lo.size()), mid(lo.size());
    for(size_t i=0;i<lo.size();++i){
        z[i]=hull(lo[i],hi[i]); mid[i]=(lo[i]+hi[i])*half;
    }
    if(req.containsElementNamed("chart33"))return cell33(req,n,d,f,h,lev,lo,hi,z,mid);
    if(req.containsElementNamed("probe")){
        B r=rational(as<std::string>(req["probe"]));
        B A=Shape(f,d,z).logA(r,lev);
        return List::create(_["low"]=endpt(A,false),_["high"]=endpt(A,true));
    }
    LogicalMatrix F=req["tight"]; int m=F.ncol();
    IntegerVector I=req["basis"];
    auto Q=readvec(req["coord"]);
    if(F.nrow()!=n||I.size()!=D||Q.size()!=size_t(n*D)||lo.size()!=size_t(h+n+m))
        stop("Nonconformable chart.");
    for(int j=0;j<D;++j)if(I[j]<1||I[j]>n)stop("Invalid basis.");
    B det2=rational(as<std::string>(req["det2"]));
    B ld=logb(det2)-B(d)*logb(B(n));
    List ans=List::create(_["lb"]=CharacterVector::create(NA_STRING),_["ub"]=CharacterVector::create(NA_STRING));
    try {
        // Centre weights give an actual rational fitted geometry.
        Shape th(f,d,mid);
        std::vector<B> v(n);
        B sum;Mat M(D),inv(D);
        for(int i=0;i<n;++i){
            v[i]=mid[h+i];
            for(int j=0;j<m;++j)if(!F(i,j))v[i]=v[i]*mid[h+n+j];
            sum=sum+v[i];
            for(int j=0;j<D;++j)for(int l=0;l<D;++l)
                arb_addmul(M.at(j,l),v[i]*Q[D*i+j],Q[D*i+l],pr);
        }
        pos(sum);
        B logdet=ld+B(d)*logb(B(D))+logb(M.det())-logb(sum);
        if(!arb_mat_inv(inv.m,M.m,pr))throw Miss();
        B J=base-B(n)*p+nh*logdet;
        for(int i=0;i<n;++i){
            B q;
            for(int j=0;j<D;++j)for(int l=0;l<D;++l)
                arb_addmul(q,inv.at(j,l),Q[D*i+j]*Q[D*i+l],pr);
            B u=(nh/B(D))*(q-one/sum);
            B r=one/(one+u);pos(r);
            J=J-th.k*logb(r)-th.logA(r,lev);
        }
        ans["ub"]=endpt(J,true);
    }catch(const Miss&){}
    try {
        Shape th(f,d,z);
        B tiny(1);int power=as<int>(req["M"]);
        if(power<1)stop("Invalid cutoff.");
        arb_mul_2exp_si(tiny,tiny,-power);
        B sum, logS, dual, penalty;
        Mat H(D);
        std::vector<B> u(D);
        for(int j=0;j<m;++j){
            int outside=0; for(int i=0;i<n;++i)if(!F(i,j))++outside;
            penalty=penalty-(lo[0]-half)*B(outside)*logb(hi[h+n+j]);
        }
        for(int i=0;i<n;++i){
            B s=max32_radial(tiny,z[h+i]),v=s;
            logS=logS-logb(max32_radial(tiny,hi[h+i]));
            for(int j=0;j<m;++j)if(!F(i,j))v=v*z[h+n+j];
            sum=sum+v;
            for(int j=0;j<D;++j){
                u[j]=Q[D*i+j];
                if(arb_is_zero(u[j])) continue;
                for(int l=0;l<m;++l)
                    if(!F(i,l)&&F(I[j]-1,l))u[j]=u[j]*sqp(z[h+n+l]);
            }
            for(int j=0;j<D;++j)for(int l=0;l<D;++l)
                arb_addmul(H.at(j,l),s*u[j],u[l],pr);
            dual=dual+th.dualLower(B(D)*v,lev);
        }
        B ratio=ld+logb(H.det())-logb(edge(sum,true));
        B L=base+nh*ratio-B(n)*th.a*logb(B(D))+
            (lo[0]+p)*logS+penalty+dual;
        ans["lb"]=endpt(L,false);
    }catch(const Miss&){}
    return ans;
}
}
// [[Rcpp::export(rng = false)]]
Rcpp::List native_complete32(Rcpp::List req){
    try {return pn32::run(req);}
    catch(const pn32::Miss&) {Rcpp::stop("Indeterminate base enclosure.");}
    return Rcpp::List::create();
}
