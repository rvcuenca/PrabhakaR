// Raw beta stationary enclosure and global determinant verifier
#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <flint/arb_hypgeom.h>
#include <vector>
#include <algorithm>
#include <cmath>
#include <cfenv>
#include <limits>
#include <stdexcept>
#include <cfloat>
#ifdef __FAST_MATH__
#error "No fast math"
#endif
namespace bv {
static_assert(std::numeric_limits<double>::is_iec559 && FLT_EVAL_METHOD==0);
inline void chk(bool x,int code){ if(!x) throw code; }
using V=std::vector<double>;
using std::min;using std::max;
struct I{
 double l,h;
 I(double x=0):l(x),h(x){}
 I(double x,double y):l(x),h(y){}
};
inline double up(double a){chk(std::abs(a)<1.e200,39);return a+std::abs(a)*1.e-15+1.e-290;}
inline double dn(double a){chk(std::abs(a)<1.e200,40);return a-std::abs(a)*1.e-15-1.e-290;}
inline I operator+(I a,I b){ return {dn(a.l+b.l),up(a.h+b.h)};}
inline I operator-(I a,I b){ return {dn(a.l-b.h),up(a.h-b.l)};}
inline I operator*(I a,I b){
 const double ll=a.l*b.l,lh=a.l*b.h,hl=a.h*b.l,hh=a.h*b.h;
 return {dn(min(min(ll,lh),min(hl,hh))),up(max(max(ll,lh),max(hl,hh)))};
}
inline I operator/(I a,I b){chk(b.l>0,10);return a*I(dn(1/b.h),up(1/b.l));}
constexpr int DIM=9;
struct Ball{
 arb_t t;
 Ball(double x=0){arb_init(t);arb_set_d(t,x);}
 Ball(const Ball& x){arb_init(t);arb_set(t,x.t);}
 ~Ball(){arb_clear(t);}
 Ball& operator=(const Ball& x){arb_set(t,x.t);return *this;}
 operator arb_ptr(){return t;}
 operator arb_srcptr()const{return t;}
 double get(bool upper)const{
  chk(arb_is_finite(t),11); arf_t q;arf_init(q);
  if(upper)arb_get_ubound_arf(q,t,96);else arb_get_lbound_arf(q,t,96);
  double y=arf_get_d(q,upper?ARF_RND_CEIL:ARF_RND_FLOOR);
  arf_clear(q);chk(std::isfinite(y),12);return y;
 }
};
using B=Ball;
struct Mat{
 arb_mat_t t;
 Mat(int n,int m){arb_mat_init(t,n,m);}
 ~Mat(){arb_mat_clear(t);}
 arb_ptr operator()(int i,int j){return arb_mat_entry(t,i,j);}
};
using VB=std::vector<B>;
struct Solver{
 int n,d,m,pr;
 std::vector<I> Z;
 Mat A,G,C,K;

 V v;
 double cut,eps,vm;
 Solver(double*x,int nn,int dd,int bits,const double*tyler):
 n(nn),d(dd),m(d+1),pr(bits),Z(n*m),A(n,m),G(m,m),C(m,m),K(m,n),v(tyler,tyler+n){
  chk(std::fegetround()==FE_TONEAREST,41);
  volatile double tiny=std::numeric_limits<double>::min();
  volatile double sub=tiny*0.5;
  chk(sub>0 && sub*2==tiny,42);
  for(int i=0;i<n;i++){
   for(int j=0;j<d;j++){
    const double h=x[i*d+j],o=x[j];
    chk(std::isfinite(h)&&std::abs(h)<1e25,13);
    Z[i*m+j]=I(h)-I(o);
    arb_sub(A(i,j),B(h),B(o),pr);
   }
   Z[i*m+d]=1;arb_one(A(i,d));chk(v[i]>1e-25&&v[i]<1e5,14);
  }
  B ld,b;VB q;
  exact(v,ld,b,q);
  vm=*std::max_element(v.begin(),v.end());
  eps=1e10;cut=0;
  for(int i=0;i<n;i++){
   eps=min(eps,q[i].get(false));
   for(int j=0;j<n;j++)if(i!=j){
    B h,t,u;for(int r=0;r<m;r++)arb_addmul(h,K(r,i),K(r,j),pr);
    arb_mul(h,h,h,pr);arb_mul_2exp_si(t,q[j],1);arb_add_ui(t,t,n,pr);
    arb_div(h,h,t,pr);arb_mul_2exp_si(h,h,-1);arb_sub(u,q[i],h,pr);eps=min(eps,u.get(false));arb_mul(u,u,B(v[i]),pr);
    cut=max(cut,u.get(true));
   }
  }
  chk(cut>0&&cut<m*.5&&eps>0,15);
 }
 // Exact data, approximate weight proposal. Return Schur log det, b and q.
 void exact(const V&w,B&ld,B&b,VB&q){
  arb_mat_zero(G.t);
  for(int i=0;i<n;i++){
   chk(w[i]>0&&w[i]<1e10,16);
   B t(w[i]),y;
   for(int j=0;j<m;j++){
    arb_mul(y,A(i,j),t,pr);
    for(int r=0;r<=j;r++)arb_addmul(G(j,r),y,A(i,r),pr);
   }
  }
  for(int j=0;j<m;j++)for(int r=0;r<=j;r++){
   arb_div_ui(G(j,r),G(j,r),n,pr);if(j!=r) arb_set(G(r,j),G(j,r));
  }
  chk(arb_mat_cho(C.t,G.t,pr),17);arb_zero(ld);B t;
  for(int j=0;j<m;j++){arb_log(t,C(j,j),pr);arb_add(ld,ld,t,pr);}
  arb_mul_2exp_si(ld,ld,1);arb_log(t,G(d,d),pr);arb_sub(ld,ld,t,pr);
  arb_inv(b,G(d,d),pr);arb_mul_2exp_si(b,b,-1);
  arb_mat_transpose(K.t,A.t);arb_mat_solve_tril(K.t,C.t,K.t,0,pr);
  q.resize(n);
  for(int i=0;i<n;i++){
   arb_zero(q[i]);for(int r=0;r<m;r++)arb_addmul(q[i],K(r,i),K(r,i),pr);
   arb_mul_2exp_si(q[i],q[i],-1);
   chk(arb_is_positive(q[i])&&arb_is_finite(q[i]),18);
  }
 }
 // Directed elimination of the moment matrix (no square roots).
 I proj(const V&w,V&q,bool upper){
  try{return projfast(w,q,upper);}
  catch(int code){
   if(code!=20 && code!=21 && code!=10)throw;
   B ld,b;VB yy;exact(w,ld,b,yy);
   for(int i=0;i<n;i++){
    q[i]=yy[i].get(upper);
    chk(q[i]>0.&&q[i]<1e100,21);
   }
   return I(b.get(false),b.get(true));
  }
 }
 I projfast(const V&w,V&q,bool upper){
  I H[DIM][DIM],L[DIM][DIM],J[DIM],Y[DIM];
  for(int i=0;i<n;i++){
   const I *z=&Z[i*m];const double t=w[i];
   chk(t>0&&t<10,19);
   for(int j=0;j<m;j++){
    const I y(dn(t*z[j].l),up(t*z[j].h));
    for(int r=0;r<=j;r++) H[j][r]=H[j][r]+y*z[r];
   }
  }
  I b=I(n*.5)/H[d][d];
  for(int j=0;j<m;j++){
   chk(H[j][j].l>1.e-100&&H[j][j].h<1e100,20);
   J[j]=I(1)/H[j][j];
   for(int r=j+1;r<m;r++){
    L[r][j]=H[r][j]*J[j];
    for(int s=j+1;s<=r;s++) H[r][s]=H[r][s]-L[r][j]*H[s][j];
   }
  }
  for(int i=0;i<n;i++){
   I p;
   for(int j=0;j<m;j++){
    I t=Z[i*m+j];for(int r=0;r<j;r++)t=t-L[j][r]*Y[r];
    Y[j]=t;p=p+t*t*J[j];
   }
   p=p*(.5*n);q[i]=upper?p.h:p.l;
   chk(p.l>0&&p.h<1e100,21);
  }
  return b;
 }
 double a,del,p,k;
 B ca,cb,ck,cd,cbeta;
 // Positive recursion for R_K=1-W_K. Inflation covers roundoff in all
 // operations including forming K from a+p+j. See beta-proof.md.
 I W(double u){
  chk(u>=0&&u<=1e100,22);
  for(int N=8;N<=2048;N*=2){
   double l=del/(k+del+N),r=1;
   for(int j=N-1;j>0;--j){
    double hl=del+u*l,hr=del+u*r;
    l=hl/(k+j+hl);r=hr/(k+j+hr);
   }
   double lo=k/(k+del+u*r),hi=k/(k+del+u*l);
   if(hi-lo<=lo*1e-9||N==2048){
    chk(lo>0&&hi>0&&lo<2&&hi<2,23);
    return {lo*(1-1.e-10),hi*(1+1.e-10)};
   }
  }
  throw 24;
 }
 void kernel(double av,double de){
  a=av;del=de;p=d/2.;k=p+a;chk(a>=.5&&a<=32&&del>=.03125&&del<=32,25);
  ca=B(a);cd=B(del);arb_add(ck,ca,B(p),pr);arb_add(cb,ck,cd,pr);
  B h,y;arb_add(h,ca,cd,pr);arb_lgamma(cbeta,ca,pr);arb_lgamma(y,h,pr);arb_sub(cbeta,cbeta,y,pr);
  arb_lgamma(y,ck,pr);arb_sub(cbeta,cbeta,y,pr);arb_lgamma(y,cb,pr);arb_add(cbeta,cbeta,y,pr);
  arb_const_pi(h,pr);arb_mul_2exp_si(h,h,1);arb_log(h,h,pr);arb_addmul(cbeta,h,B(p),pr);
 }
 // Exact Kummer price at q−b. Constant held separately.
 B cost(const B& u){
  B s,t;arb_neg(t,u);arb_hypgeom_1f1(s,ck,cb,t,0,pr);
  chk(arb_is_positive(s)&&arb_is_finite(s),26);arb_log(s,s,pr);arb_neg(s,s);return s;
 }
 B price(const V&w,VB*qr=nullptr,B*bc=nullptr,B*ldc=nullptr){
  B ld,b,r,u;VB q;
  exact(w,ld,b,q);
  arb_mul_2exp_si(r,ld,-1);arb_add(r,r,cbeta,pr);arb_mul_ui(r,r,n,pr);
  for(int i=0;i<n;i++){arb_sub(u,q[i],b,pr);B t=cost(u);arb_add(r,r,t,pr);}
  if(qr)*qr=q;
  if(bc)*bc=b;
  if(ldc)*ldc=ld;
  return r;
 }
 // Optional finite stationary-box cover at a fixed beta vertex. A box
 // is empty only on a verified interval contradiction. If the work cap
 // expires with unresolved boxes, retain the original lower bound.
 void contract(const V& lo,const V& hi,double bmin,double bmax,double goal,
               double *out,double *weights){
  using Node=std::pair<V,V>;
  std::vector<Node> stack;
  stack.emplace_back(lo,hi);
  V ql(n),qh(n),w(n);
  double floor=INFINITY;
  int nodes=0;
  while(!stack.empty()){
   if(++nodes>511)return;
   Node box=std::move(stack.back());stack.pop_back();
   V& l=box.first; V& h=box.second;
   int axis=0; double width=1;
   bool reject=false;
   for(int iter=0;iter<96;++iter){
    const I bl=proj(l,ql,true),bh=proj(h,qh,false);
    const double L=max(bmin,bh.l),H=min(bmax,bl.h);
    if(L>H){reject=true;break;}
    const double old=width;
    width=0;
    for(int i=0;i<n;++i){
     const double x=max(0.,up(ql[i]-L)),y=max(0.,dn(qh[i]-H));
     if(x<y){reject=true;break;}
     l[i]=max(l[i],W(x).l);h[i]=min(h[i],W(y).h);
     if(l[i]>h[i]){reject=true;break;}
     chk(l[i]>0,43);
     const double r=((I(h[i])-l[i])/(I(h[i])+l[i])).h;
     if(r>width){width=r;axis=i;}
    }
    if(reject||width<=goal||(iter>4&&width>old*.99))break;
   }
   if(reject)continue;
   const double mid=std::sqrt(l[axis]*h[axis]);
   if(width>goal&&l[axis]<mid&&mid<h[axis]){
    stack.emplace_back(l,h);stack.back().second[axis]=mid;
    l[axis]=mid;stack.push_back(std::move(box));
    continue;
   }
   double rho=0;
   for(int i=0;i<n;++i){
    w[i]=(h[i]+l[i])*.5;
    rho=max(rho,max((I(1)-I(l[i])/w[i]).h,(I(h[i])/w[i]-1).h));
   }
   if(!(rho>0&&rho<1))return;
   B y=price(w),risk,x;
   arb_sub(x,B(1),B(rho),pr);arb_log(x,x,pr);arb_add(x,x,B(rho),pr);
   arb_mul(risk,x,B(-.5*n*m),pr);arb_sub(x,y,risk,pr);
   floor=min(floor,x.get(false));
   const double ub=y.get(true);
   if(ub<out[1]){out[1]=ub;std::copy(w.begin(),w.end(),weights);}
  }
  if(std::isfinite(floor))out[0]=max(out[0],floor);
 }
 // Low delta, all stationary solutions via leverage seed + crossing.
 int stationary(double *out,double *weights,int it,double tol,bool branch=false){
  V l(n),h(n),ql(n),qh(n),w(n);
  I ki=I(a)+p;
  double c=(ki/(ki+del)).h;
  I b0=I(.5)/c;
  double U=max(32.,2*(k+del));
  // Verify shifted crossing at the proved b0, or at
  // (a+δ−1)/(2a) when δ>1. Monotone crossing at r=cut<k.
  b0=I(max(b0.l,((I(a)+del-1)/(2*a)).l));
  while(((I(U)+b0)*W(U)).l<=cut&&U<1e8)U*=2;
  chk(((I(U)+b0)*W(U)).l>cut,27);
  double seed=min((I(eps)/(I(U)+b0)).l,(I(a)/((ki+del)*(I(1)+vm))).l);
  for(int i=0;i<n;i++){l[i]=dn(seed*v[i]);h[i]=c;}
  double width=1;
  int j=0;
  const double maxrho=std::sqrt(tol/(n*m));
  for(;j<it&&width>maxrho;j++){
   I bl=proj(l,ql,true),bh=proj(h,qh,false);
   double L=max(b0.l,bh.l),H=min(bl.h,((ki+del)/(2*a)).h);
   const double old=width;
   width=0;
   for(int i=0;i<n;i++){
    double x=max(0.,up(ql[i]-L)),y=max(0.,dn(qh[i]-H));
    chk(x>=y,28);
    l[i]=max(l[i],W(x).l);h[i]=min(h[i],W(y).h);
    chk(l[i]>0&&l[i]<=h[i],29);
    width=max(width,((I(h[i])-l[i])/(I(h[i])+l[i])).h);
   }
   if(branch&&j>64&&width>=old*.9999)break;
  }
  double rho=0;
  for(int i=0;i<n;i++){
   weights[i]=w[i]=(h[i]+l[i])*.5;
   rho=max(rho,max((I(1)-I(l[i])/w[i]).h,(I(h[i])/w[i]-1).h));
  }
  chk(rho<1&&rho>0,30);
  B price0=price(w),risk,x;
  arb_sub(x,B(1),B(rho),pr);arb_log(x,x,pr);arb_add(x,x,B(rho),pr);
  arb_mul(risk,x,B(-.5*n*m),pr);arb_sub(x,price0,risk,pr);
  out[0]=x.get(false);out[1]=price0.get(true);out[2]=j;out[3]=rho;out[4]=seed;
  if(branch&&width>maxrho)contract(l,h,b0.l,((ki+del)/(2*a)).h,max(maxrho,1.e-3),out,weights);
  return 1;
 }
 // A candidate determinant minorant evaluated where geometry is stationary.
 // All clipping losses include a separately verified finite radius bound.
 int determinant(double *out,double *weights){
  V w(n,a/(a+del)),q(n);
  for(int j=0;j<320;j++){
   double b=proj(w,q,true).l,err=0;
   for(int i=0;i<n;i++){
    I e=W(max(0.,q[i]-b));double next=(e.h+e.l)/2;
    err=max(err,std::abs(next/w[i]-1));w[i]=next;
   }
   if(err<1.e-7)break;
  }
  std::copy(w.begin(),w.end(),weights);
  out[1]=price(w).get(true);
  double b=proj(w,q,true).l;
  if(a==.5){
   double low=0,high=1;
   for(int j=0;j<20&&high*W(high).l<p;j++)high*=2;
   for(int j=0;j<40;j++){
    double u=.5*(low+high);
    if(u*W(u).l<p)low=u;else high=u;
   }
   b=high/(2*p);
  }
  V z=(a==.5?v:w);
  if(a>.5){
   for(int j=0;j<300;j++){
    proj(z,q,true);double c=1;
    for(int i=0;i<n;i++){
     double u=min(1.,(k-1.e-6)/(z[i]*q[i]));z[i]*=u;c=min(c,u);
    }
    if(c>=1.)break;
   }
  }
  // u W(u) >= ku/(k+δ+u) by the positive R recursion.
  // Need U K/(K+δ+U)>cut. All stationary radii <=max q(v)/seed.
  I ki=I(a)+p;double U=((ki+del)*cut/(ki-cut)).h;
  U=up(U*8+1);chk((ki*U/(ki+del+U)).l>cut,33);
  double seed=min((I(eps)/U).l,(I(a)/((ki+del)*(I(1)+vm))).l);
  proj(v,q,true);
  double rm=(I(*std::max_element(q.begin(),q.end()))/seed).h;
  chk(rm<1.e40&&rm>0&&b>=1.e-6&&b<=1.e6,34);
  B ld,g,c,y;VB fq;
  exact(z,ld,g,fq);
  arb_div(g,B(b),g,pr);arb_log(g,g,pr);
  arb_add(c,ld,g,pr);arb_mul_2exp_si(c,c,-1);arb_add(c,c,cbeta,pr);arb_mul_ui(c,c,n,pr);
  double clipped=0;
  for(int i=0;i<n;i++){
   B ri,ci;arb_mul(ri,fq[i],B(z[i]),pr);
   // Determine the root of shifted radial score for r strictly below k.
   double r=min(ri.get(false),k-1.e-9);
   chk(r>0&&arb_lt(B(r),ck),35);
   clipped=max(clipped,ri.get(true)-r);
   double u0=max(0.,fq[i].get(false)-b);
   double l=0,h=max(1.,u0*2);
   auto Vscore=[&](double u){return (I(u)+b)*W(u);};
   // Match the clipped slope to the tilted mean at a chosen radius.
   for(int j=0;j<60&&Vscore(h).l<r;j++) h*=2;
   for(int j=0;j<48;j++){
    double mid=(l+h)*.5;
    I a0=Vscore(mid);
    if(a0.l>r)h=mid;
    else if(a0.h<r)l=mid;
    else {if(a0.h<k)l=mid;break;}
    if(h-l<=1.e-8*(b+l))break;
   }
   I vs=Vscore(l);chk(vs.h<k+1.e-5,36);
   if(l==0&&vs.l>=r){
    // At 0 and r <= b W(0), the lower tangent of slope r suffices.
    vs=I(r);
   }
   // If l=0 and bW0 is just above k but slope undecided, use
   // a smaller certified slope at zero. Otherwise use the exact slope.
   if(l==0&&vs.l<r)vs=I(vs.l);
   chk(arb_lt(B(vs.h),ck)&&vs.l>0&&vs.l<=vs.h,37);
   // f(u)>=f(l)+r_l*log((u+b)/(l+b)) for v(l)<k.
   // log ratio lies in [-120,120] when l<=1e40, rm<=1e40.
   chk(l>=0&&l<1.e40,38);
   arb_log(y,fq[i],pr);arb_mul(ci,ri,y,pr);
   arb_add(y,B(l),B(b),pr);arb_log(y,y,pr);arb_submul(ci,ri,y,pr);
   double diff=max((I(ri.get(true))-vs.l).h,(I(vs.h)-ri.get(false)).h);
   arb_submul(ci,B(120),B(diff),pr);
   B h0=cost(B(l));arb_add(ci,ci,h0,pr);arb_add(c,c,ci,pr);
  }
  out[0]=c.get(false);out[2]=-1;out[3]=clipped;out[4]=rm;
  return 2;
 }
};
}
