#ifndef PND_CONTRACT_H
#define PND_CONTRACT_H
// Include after PrabhakaR 9027 beta_vertex.h. Uses its checked I arithmetic.
namespace bv {
namespace wt {
struct Leverage {
 int n,m;
 const std::vector<I>& z;
 V q,y,err;
 Leverage(int n,int d,const std::vector<I>& z):n(n),m(d+1),z(z),q(n),y(n*m),err(n){}
 // Y = LDL-whitened rows of Z using weights w; q_i = n |Y_i|^2/2.
 void form(const V&w,bool upper){
  I H[DIM][DIM],L[DIM][DIM],J[DIM],R[DIM],Y[DIM];
  for(int i=0;i<n;++i){
   const I *a=z.data()+m*i;
   for(int j=0;j<m;++j){
    const I v=a[j]*I(w[i]);
    for(int r=0;r<=j;++r)H[j][r]=H[j][r]+v*a[r];
   }
  }
  for(int j=0;j<m;++j){
   chk(H[j][j].l>1.e-80&&H[j][j].h<1e80,71);
   J[j]=I(1)/H[j][j];
   for(int r=j+1;r<m;++r){
    L[r][j]=H[r][j]*J[j];
    for(int s=j+1;s<=r;++s)H[r][s]=H[r][s]-L[r][j]*H[s][j];
   }
   double l=std::sqrt(J[j].l)*(1-1e-13),h=std::sqrt(J[j].h)*(1+1e-13);
   chk(l>0&&h>l&&(I(l)*l).h<=J[j].l&&(I(h)*h).l>=J[j].h,72);
   R[j]=I(l,h);
  }
  for(int i=0;i<n;++i){
   I p;
   double e=0;
   for(int j=0;j<m;++j){
    I t=z[i*m+j];
    for(int r=0;r<j;++r)t=t-L[j][r]*Y[r];
    Y[j]=t;p=p+t*t*J[j];
    I a=t*R[j];
    chk(a.l>=-1e30&&a.h<=1e30&&a.l<=a.h,73);
    y[i*m+j]=a.l;
    e=max(e,up(a.h-a.l));
   }
   p=p*(.5*n);q[i]=upper?p.h:p.l;
   chk(p.l>0&&p.h<1e80,74);
   err[i]=e;
  }
 }
 // Lower bound for C_ij(w) = n/2 <Y_i,Y_j>^2.
 double cross(int i,int j) const {
  const double *a=y.data()+i*m,*b=y.data()+j*m;
  double p=0,s=0;
  for(int r=0;r<m;++r){p+=a[r]*b[r];s+=std::abs(a[r])+std::abs(b[r]);}
  const double e=max(err[i],err[j]);
  const double v=std::abs(p)-2*(e*(s+m*e)+1.e-13*s*s+1.e-220);
  if(v<=0)return 0;
  return max(0.,v*v*(.5*n)*(1-1e-13)-1.e-220);
 }
};
struct Radius {
 int n,d;
 Leverage A,B;
 V g,r;
 Radius(int n,int d,const std::vector<I>&z):n(n),d(d),A(n,d,z),B(n,d,z),g(n),r(n){}
 void limits(const V&l,const V&h,double mean_lower,double mean_upper,V&low,V&high){
  A.form(l,true);B.form(h,false);
  I sl,sh;
  for(int i=0;i<n;++i){
   sl=sl+I(l[i]);sh=sh+I(h[i]);
   g[i]=max(0.,dn(h[i]-l[i]));r[i]=max(0.,dn(l[i]/h[i]));
  }
  const I x(max(sl.l,(I(n)*mean_lower).l)),z(min(sh.h,(I(n)*mean_upper).h));
  chk(x.l>0&&z.h>=x.l,75);
  const I c=n*.5,mid=(x+z)*.5,ml=c/(x*z),mu=c/(mid*mid);
  const I bl=c/x,bh=c/z;
  const I low0=ml*(sl-x)-bl,high0=mu*(sh-mid)-c/mid;
  const bool extra=sl.h<x.l;
  constexpr int ne=6;
  I lam[ne],offset[ne];
  if(extra)for(int j=0;j<ne;++j){
   lam[j]=(c/(x*x))*double(1<<(2*j));
   offset[j]=lam[j]*(sh-x)-bl;
  }
  // Both sums are nonnegative. Inflate by much more than the
  // worst-case relative accumulation error for n <= 2048.
  for(int i=0;i<n;++i){
   double u=0,t=0,ue[ne]={};
   for(int j=0;j<n;++j){
    double a=A.cross(i,j)*r[j];
    u+=min(mu.l,a)*g[j];
    if(extra)for(int k=0;k<ne;++k)ue[k]+=min(lam[k].l,a)*g[j];
    t+=min(ml.l,B.cross(i,j))*g[j];
   }
   const double gain_u=max(0.,u*(1.-1.e-11)-1.e-200);
   const double gain_t=max(0.,t*(1.-1.e-11)-1.e-200);
   high[i]=min((I(A.q[i])-bh).h,(I(A.q[i])+high0-gain_u).h);
   if(extra)for(int j=0;j<ne;++j)
    high[i]=min(high[i],(I(A.q[i])+offset[j]-max(0.,ue[j]*(1.-1.e-11)-1.e-200)).h);
   low[i]=max(0.,max((I(B.q[i])-bl).l,(I(B.q[i])+low0+gain_t).l));
   chk(high[i]>=low[i]&&high[i]<1.e90,76);
  }
 }
};
}
template<class Wt>
int contract(int n,int d,const std::vector<I>&Z,V&l,V&h,double mean_lower,double mean_upper,
             Wt&& W,int it=260,double tol=.002){
 chk(n>0&&n<=2048&&d>0&&d<DIM&&n>d+1&&int(Z.size())==n*(d+1),77);
 chk(int(l.size())==n&&int(h.size())==n&&mean_lower>0&&mean_lower<=mean_upper&&
     mean_upper<1e40&&it>=1&&it<=100000&&tol>=0&&tol<1,78);
 chk(std::fegetround()==FE_TONEAREST,79);
 volatile double tiny=std::numeric_limits<double>::min();
 volatile double sub=tiny*0.5; chk(sub>0&&sub*2==tiny,80);
 for(auto z:Z)chk(z.l<=z.h&&z.l>=-1e30&&z.h<=1e30,81);
 for(int i=0;i<n;++i)chk(l[i]>0&&h[i]>=l[i]&&h[i]<1e40,82);
 wt::Radius R(n,d,Z);V low(n),high(n);
 for(int step=1;step<=it;++step){
  R.limits(l,h,mean_lower,mean_upper,low,high);
  double rho=0;
  for(int i=0;i<n;++i){
   const I a=W(high[i]),b=W(low[i]);
   chk(a.l<=a.h&&b.l<=b.h&&std::isfinite(a.l)&&std::isfinite(a.h)&&
       std::isfinite(b.l)&&std::isfinite(b.h)&&a.l<=b.h&&a.h>0&&b.h>0,83);
   l[i]=max(l[i],a.l);h[i]=min(h[i],b.h);
   chk(l[i]<=h[i],84);
   rho=max(rho,(h[i]-l[i])/(h[i]+l[i]));
  }
  if(rho<tol)return step;
 }
 return it;
}
}
#endif
