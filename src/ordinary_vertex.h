// Certified ordinary-family vertex bounds over all location and scatter.
// Build with the original PrabhakaR 9027 source on the include path.

#include "beta_vertex.h"
#include <flint/fmpq.h>
#include <cstring>
#include <cstdio>
#if 1
#include "contract.h"
#endif
namespace vx {
using namespace pnfix;
using namespace pnfix::cell;
using bv::I; using bv::V; using bv::chk;
using Z=MellinFallback::Z;
B expb(const B& x){B t;arb_exp(t,x,pr);fin(t);return t;}
B powb(const B& x,const B& y){B t;arb_pow(t,x,y,pr);fin(t);return t;}
B absc(const Z& z){B t;acb_abs(t,z.x,pr);fin(t);return t;}
I interval(const B& b){return {down(b),up(b)};}
B ball(I t){B y;arb_union(y,real(t.l),real(t.h),pr);fin(y);return y;}
struct Node{Z wt,A;};
constexpr int DEG=24;
struct Poly{
  double xc,radius;
  I co[2][DEG],err[2];
  double cf[2][DEG],allow[2];
  bool ready=false;
};
struct Radial {
  B a,de,al,p,k,b,m,beta,c,h,C,scale,logfactor;
  B one=real(1),two=real(2),zero=real(0),half=real(.5);
  B negk,err,rise[2][DEG+1];
  I ki,sc,top;
  std::vector<Node> nodes;
  int blocks;
  std::vector<Poly> poly;
  // For |Im t| shifts with corresponding real part r of c+it,
  // |f(t+i(c-r))| <= A(r) exp(-t^2/2). Both j=0 and 1.
  B strip(B r){
    B v=divi(r,c);
    B z=plus(sub(sq(r),sq(c)),mul(sub(one,mul(two,de)),loga(v)));
    z=sub(z,mul(mul(two,mul(al,plus(k,one))),vmin(zero,loga(v))));
    B w=vmax(sq(r),sub(plus(k,two),mul(two,de)));
    B penalty=mul(half,plus(mul(w,loga(divi(w,sq(r)))),sub(sq(r),w)));
    return plus(z,penalty);
  }
  Radial(B aa,B dd,B al_,int d,bool tight=false):a(aa),de(dd),al(al_),p(real(d*.5)){
    chk(arb_ge(a,half)&&arb_le(a,real(64))&&arb_is_positive(de)&&
        arb_le(de,real(512))&&arb_is_positive(al)&&arb_le(al,one),52);
    k=plus(a,p);negk=sub(zero,k);b=plus(mul(a,al),de);
    beta=plus(b,mul(al,p));
    m=mul(a,expb(sub(lg(b),lg(plus(b,al)))));
    double c2=std::max(midpoint(beta),.5*midpoint(plus(k,two)));
    c=real(std::sqrt(c2));C=powb(sq(c),al);
    scale=mul(C,m);sc=interval(scale);ki=interval(k);top=ki/interval(a);
    // log g0 = logfactor + log J0 - k log(1+u/scale)
    logfactor=plus(sub(plus(lg(k),lg(b)),plus(lg(a),mul(p,loga(m)))),
       plus(plus(sq(c),mul(sub(one,mul(two,beta)),loga(c))),loga(divi(real(4),pi2()))));
    B lower=mul(half,c),upper=plus(c,lower);
    B edge=vmax(strip(lower),strip(upper)),center=strip(c);
    double acc=(tight?36.:22.)+std::max(0.,c2-midpoint(de));
    double step=3.14*midpoint(c)/(acc+std::max(0.,up(edge)));
    h=real(step);
    double nterms=std::ceil(std::sqrt(2.*(acc+std::max(0.,up(center))))/step);
    chk(nterms>0&&nterms<2000,53);
    int count=static_cast<int>(nterms);
    B T=mul(h,real(count));
    B expm1;
    arb_expm1(expm1,divi(mul(pi2(),lower),h),pr);
    B alias=divi(mul(real(3),expb(edge)),expm1);
    B trunc=divi(expb(sub(center,mul(half,sq(T)))),T);
    err=high(plus(alias,trunc));
    nodes.resize(count+1);
    for(int i=0;i<=count;++i){
      B t=mul(real(i),h);
      Z w,L,Q,f;
      acb_set_arb_arb(w,one,divi(t,c));
      acb_log(L,w,pr);
      acb_mul_arb(Q,L,mul(two,al),pr);
      acb_exp(nodes[i].A,Q,pr);
      acb_mul_arb(Q,L,sub(one,mul(two,de)),pr);
      acb_set_arb_arb(f,sub(zero,sq(t)),mul(two,mul(c,t)));
      acb_add(f,f,Q,pr); acb_exp(f,f,pr);
      acb_mul_arb(nodes[i].wt,f,i?h:mul(half,h),pr);
    }
    for(int j=0;j<2;++j){
      rise[j][0]=one;
      for(int i=1;i<=DEG;++i)rise[j][i]=divi(mul(rise[j][i-1],plus(k,real(j+i-1))),real(i));
    }
    double r=midpoint(al),ak=midpoint(k);
    double x0=0;
    do{
      int count;
      if(r<=.43&&ak<=7)count=2;
      else if(r<=.53&&ak<=12)count=4;
      else if(r<=.65&&ak<=14)count=x0<.75?4:8;
      else if(r<=.65)count=8;
      else if(ak<=11)count=x0<.5?4:(x0<.875?8:(x0<.9375?16:32));
      else count=x0<.5?8:16;
      if(tight)count=std::max(count,ak>=8?32:8);
      chk(count>=2&&count<=32&&!(count&(count-1)),67);
      Poly y{};y.radius=.5/count;y.xc=x0+y.radius;
      poly.push_back(y);
      x0+=2*y.radius;
    }while(x0<1.);
    chk(x0==1.,68);blocks=static_cast<int>(poly.size());
  }
  void prepare(Poly& z){
    B xx=real(z.xc), width=real(z.radius);
    B coeff[DEG+1],rem[2];
    Z Q,D,t,cur,cur1,L;
    for(const auto& node:nodes) {
      // Q=A+(1-A)x, D=(A-1)/Q
      acb_sub_ui(D,node.A.x,1,pr);
      acb_mul_arb(t,D,xx,pr);
      acb_sub(Q,node.A.x,t,pr);
      acb_log(L,Q,pr);acb_mul_arb(t,L,negk,pr);acb_exp(cur,t,pr);
      acb_mul(cur,cur,node.wt.x,pr);acb_div(D,D,Q,pr);acb_div(cur1,cur,Q,pr);
      B ratio=mul(width,absc(D));
      B mag0=absc(cur),mag1=absc(cur1);
      B fac=powb(ratio,real(DEG));
      for(int j=0;j<=1;++j){
        B r=mul(ratio,divi(plus(k,real(DEG+j)),real(DEG+1)));
        B M;
        if(arb_lt(r,one))M=divi(mul(j?mag1:mag0,fac),sub(one,r));
        else{
          // Lagrange integral remainder via |Q| >= cos(arg(1+it/c)).
          B lowQ=divi(c,powb(plus(sq(c),sq(mul(real(&node-&nodes.front()),h))),half));
          lowQ=vmax(lowQ,mul(absc(Q),sub(one,ratio)));
          M=mul(mul(j?mag1:mag0,fac),powb(divi(absc(Q),lowQ),plus(k,real(DEG+j))));
        }
        rem[j]=plus(rem[j],M);
      }
      for(int i=0;i<=DEG;++i){
        arb_add(coeff[i],coeff[i],acb_realref(cur.x),pr);
        acb_mul(cur,cur,D,pr);
      }
    }
    for(int j=0;j<2;++j){
      for(int i=0;i<DEG;++i){
        // 1/Q = 1 - (1-xc)D at the expansion point.
        B t=j?sub(coeff[i],mul(sub(one,xx),coeff[i+1])):coeff[i];
        z.co[j][i]=interval(mul(t,rise[j][i]));
      }
      double e=up(plus(err,mul(rem[j],rise[j][DEG])));
      z.err[j]=I(-e,e);
      // Horner rounding, coefficient uncertainty and a bounded argument error.
      I sum(0),unc(0),dop(0),rad(z.radius);
      for(int i=DEG-1;i>=0;--i) {
        double l=z.co[j][i].l,r=z.co[j][i].h;
        chk(std::isfinite(l)&&std::isfinite(r)&&l<=r,65);
        z.cf[j][i]=l;
        dop=dop*rad+sum;sum=sum*rad+std::abs(l);
        unc=unc*rad+(I(r)-l);
      }
      z.allow[j]=(I(e)+unc+sum*1.e-13+dop*1.e-12+1.e-200).h;
    }
    z.ready=true;
  }
  void eval(I u,I& g0,I& g1,bool full=false) {
    I x=u/(sc+u);
    chk(x.l<=1.&&x.h>=0.&&x.l<=x.h,69);
    int id=0;
    while(id+1<blocks&&poly[id].xc+poly[id].radius<x.l)++id;
    Poly& z=poly[id];
    if(!z.ready)prepare(z);
    // If x straddles a block edge, split the interval there.
    auto subeval=[&](Poly& y,int j){
      I v=I(std::max(x.l,y.xc-y.radius),std::min(x.h,y.xc+y.radius))-y.xc;
      if(!full && v.l<=v.h && v.h-v.l<5.e-13){
        double t=std::max(-y.radius,std::min(y.radius,v.l));
        double s=y.cf[j][DEG-1];
        for(int i=DEG-2;i>=0;--i)s=s*t+y.cf[j][i];
        return I(bv::dn(s-y.allow[j]),bv::up(s+y.allow[j]));
      }
      I s=y.co[j][DEG-1];
      for(int i=DEG-2;i>=0;--i)s=s*v+y.co[j][i];
      return s+y.err[j];
    };
    g0=subeval(z,0);g1=subeval(z,1);
    if(x.h>z.xc+z.radius){
      for(int b=id+1;b<blocks&&x.h>=poly[b].xc-poly[b].radius;++b){
        Poly& y=poly[b];if(!y.ready)prepare(y);
        I l=subeval(y,0),r=subeval(y,1);
        g0={std::min(g0.l,l.l),std::max(g0.h,l.h)};
        g1={std::min(g1.l,r.l),std::max(g1.h,r.h)};
      }
    }
  }
  double upper_mean() {
    // (u+a)W(u) = k (x + a(1-x)/scale) J1(x)/J0(x).
    // Compare J1 and J0 before taking ratios, cancelling common terms.
    I ar=interval(a)/sc;
    double maxv=0.;
    for(int b=0;b<blocks;++b) {
      Poly& y=poly[b];if(!y.ready)prepare(y);
      I A=I(y.xc)+(1.-y.xc)*ar,D=I(1)-ar;
      I rad(-y.radius,y.radius);
      I diff=D*y.co[1][DEG-1],den(0);
      for(int i=DEG-1;i>=0;--i){
        diff=diff*rad+(A*y.co[1][i]-y.co[0][i]);
        if(i>0)diff=diff+D*y.co[1][i-1];
        den=den*rad+y.co[0][i];
      }
      diff=diff+(A+D*rad)*y.err[1]-y.err[0];den=den+y.err[0];
      if(den.l<=0.)return 1.e100;
      maxv=std::max(maxv,(diff/den).h);
    }
    return (I(1)+(ki/interval(a))*maxv).h;
  }
  I W(double u) {
    chk(u>=0&&u<=1e100,54);
    I g0,g1;eval(I(u),g0,g1);
    I lower=ki/(ki+u),upper=top;
    if(!(g0.l>0&&g1.l>0))return {lower.l,upper.h};
    I w=(ki/(sc+u))*(g1/g0);
    I z(std::max(w.l,lower.l),std::min(w.h,upper.h));chk(z.l<=z.h,63);return z;
  }
  B price(B u,bool full=false){
    I g0,g1;
    I radius=interval(u);radius.l=std::max(0.,radius.l);
    eval(radius,g0,g1,full);
    chk(g0.l>0,55);
    return sub(mul(k,loga(plus(one,divi(u,scale)))),plus(logfactor,loga(ball(g0))));
  }
};
struct Solver{
  int n,d,m,bits;
  std::vector<double>X;
  std::vector<I> Z;
  V L,outer;
  bool arb37=false;
  double zmax=0.,zerr=0.;
  std::unique_ptr<Geometry> G;
  Solver(double *x,int nn,int dd,int b,const double* fixedL=nullptr,bool recover37=false):n(nn),d(dd),m(d+1),bits(b),X(n*d),Z(n*m),L(n){
    chk(x&&d>=1&&d<=8&&n>d+1&&n<=2048&&bits>=96&&bits<=1024,70);
    platform();
    pr=b;
    for(int i=0;i<n;++i){
      for(int j=0;j<d;++j){
        double t=x[i*d+j];chk(std::isfinite(t)&&std::abs(t)<1e25,56);
        X[j*n+i]=t;
        Z[i*m+j]=I(t)-I(x[j]);
      }
      Z[i*m+d]=I(1);
    }
    G.reset(new Geometry(X.data(),n,d,b));
    Vec l(n);Timer timer(60.);
    if(fixedL){
      for(int i=0;i<n;++i){chk(fixedL[i]>0&&fixedL[i]<=1,57);l[i]=real(fixedL[i]);}
    }else pinned(*G,l,timer);
    for(int i=0;i<n;++i){L[i]=down(l[i]);chk(L[i]>0,57);}
    {
      Vec unit(n,real(1)),q(n);
      G->solve(unit,q);outer.resize(n*m*(m+1)/2);
      int t=0;
      for(int i=0;i<n;++i)for(int j=0;j<m;++j)for(int k=0;k<=j;++k){
        B v;arb_mul(v,G->R(j,i),G->R(k,i),bits);
        I a=interval(v);outer[t++]=a.l;
        zmax=std::max(zmax,std::max(std::abs(a.l),std::abs(a.h)));
        zerr=std::max(zerr,bv::up(a.h-a.l));
      }
      chk(zmax<=1.e4&&zerr<=1.e-8,85);
    }
    V h(n,1.),lo(n),hi(n);
    bv::wt::Radius box(n,d,Z);
    for(int j=0;j<100 && (!fixedL||n<=128);++j){
      try{box.limits(L,h,(I(1)/m).l,1.,lo,hi);}
      catch(int rc){if((fixedL&&!recover37) || (rc!=71&&rc!=74))throw;arb37=true;break;}
      double step=0;
      for(int i=0;i<n;++i){
        double y=(I(.5*m)/(I(.5*m)+hi[i])).l;
        step=std::max(step,y/L[i]-1.);
        L[i]=std::max(L[i],y);
      }
      if(step<1.e-4)break;
    }
  }
  static void platform(){
    chk(std::fegetround()==FE_TONEAREST,41);
    volatile double tiny=std::numeric_limits<double>::min();
    volatile double sub=tiny*0.5;
    chk(sub>0&&sub*2==tiny,42);
  }
  // Adapted from beta_vertex.h. Unlike the beta law, weights may exceed one.
  I proj(const V&w,V&q,bool upper){
    if(arb37){
        Vec weights(n),r(n);
        for(int i=0;i<n;++i)weights[i]=real(w[i]);
        G->solve(weights,r);
        for(int i=0;i<n;++i)q[i]=directed(r[i],upper,pr);
        return interval(G->b);
    }
    constexpr int DIM=9, terms=45;
    I H[DIM][DIM],Inv[DIM][DIM];
    double vals[terms]={},iv[terms]={};
    int K=(m*(m+1))/2;
    I sw;
    for(int i=0;i<n;++i){
      double t=w[i];chk(t>0&&t<10,19);sw=sw+t;
      const double* p=outer.data()+i*K;
      for(int j=0;j<K;++j)vals[j]+=p[j]*t;
    }
    // Enclose exact Gram sums by worst entrywise absolute error.
    double rad=(sw*(I(zerr)+I(zmax)*1.e-12)+1.e-200).h;
    int s=0;
    for(int j=0;j<m;++j){
      for(int k=0;k<=j;++k){
        H[j][k]=H[k][j]=I(vals[s++])+I(-rad,rad);
      }
      Inv[j][j]=1;
    }
    for(int j=0;j<m;++j){
      chk(H[j][j].l>1.e-50&&H[j][j].h<1.e50,20);
      I scale=I(1)/H[j][j];
      for(int k=j+1;k<m;++k)H[j][k]=H[j][k]*scale;
      for(int k=0;k<m;++k)Inv[j][k]=Inv[j][k]*scale;
      for(int r=0;r<m;++r)if(r!=j){
        I t=H[r][j];
        for(int k=j+1;k<m;++k)H[r][k]=H[r][k]-t*H[j][k];
        for(int k=0;k<m;++k)Inv[r][k]=Inv[r][k]-t*Inv[j][k];
      }
    }
    I eps;
    s=0;
    for(int j=0;j<m;++j)for(int k=0;k<=j;++k){
      I h=Inv[j][k]*(j==k?.5*n:double(n));
      chk(std::abs(h.l)<1.e50&&std::abs(h.h)<1.e50&&h.l<=h.h,86);
      iv[s++]=h.l;
      eps=eps+(I(h.h)-h.l)*zmax+(I(zerr)+I(zmax)*1.e-12)*std::abs(h.l);
    }
    double e=(eps+1.e-200).h;
    for(int i=0;i<n;++i){
      const double*p=outer.data()+i*K;
      double y=0;
      for(int j=0;j<K;++j)y+=iv[j]*p[j];
      q[i]=upper?bv::up(y+e):bv::dn(y-e);
    }
    return I(n*.5)/sw;
  }
  void solve(double aa,double rr,double al,int steps,double tol,double* out,double* lo,double* hi,const B* physical=nullptr,bool guard36=false){
    platform();
    chk(steps>0&&steps<=10000&&tol>0&&std::isfinite(tol),58);
    pr=bits;
    Radial R(physical?physical[0]:real(aa),physical?physical[1]:mul(real(rr),real(al)),
             physical?physical[2]:real(al),d);
    B x=plus(plus(mul(R.al,R.k),R.de),R.al);
    B w0=mul(divi(R.k,R.m),expb(sub(lg(R.beta),lg(x))));
    double ml=down(mul(divi(R.a,R.k),w0));
    double mh=up(w0);
    V l=L,h(n,mh),ql(n),qh(n);
    for(double& t:l)t=bv::dn(t*down(w0));
    if(midpoint(R.a)<=1.)mh=std::min(mh,R.upper_mean());
    int iter=0;
    double maxrho=std::sqrt(tol/(n*m));
    double last=1.;
    for(;iter<steps;){
      I bl,bh;
      try {
        bl=proj(l,ql,true);bh=proj(h,qh,false);
      }catch(int rc){
        // A uniform absolute radius on the whitened Gram matrix may
        // obscure a positive pivot. Use the independently enclosed
        // original-design contraction for the remaining iterations.
        if(!guard36||(rc!=20&&rc!=86))throw;
        iter+=bv::contract(n,d,Z,l,h,ml,mh,[&R](double u){return R.W(u);},
                           steps-iter,maxrho);
        break;
      }
      double lb=std::max(bh.l,(I(.5)/mh).l),ub=std::min(bl.h,(I(.5)/ml).h),rho=0;
      for(int i=0;i<n;++i){
        double ux=std::max(0.,bv::up(ql[i]-lb)),uy=std::max(0.,bv::dn(qh[i]-ub));
        chk(ux>=uy,59);
        l[i]=std::max(l[i],R.W(ux).l);h[i]=std::min(h[i],R.W(uy).h);
        chk(l[i]>0&&l[i]<=h[i],60);
        rho=std::max(rho,(h[i]-l[i])/(h[i]+l[i]));
      }
      ++iter;
      if(rho<=maxrho)break;
#if 1
      // Reattempt the stronger contraction on scratch vectors after
      // wide upper weights have had time to fall. Keep all old bounds
      // if its interval factorization still fails.
      if(arb37 && iter>=16 && iter%8==0 && iter<steps){
        V target_l=l,target_h=h;
        try{
            int its=bv::contract(n,d,Z,target_l,target_h,ml,mh,[&R](double u){return R.W(u);},
                               steps-iter,maxrho);
            l.swap(target_l);h.swap(target_h);iter+=its;break;
        }catch(int){}
      }
      if(!arb37&&(!physical||n<=128)&&iter>=5&&rho>maxrho&&(rho>=last*.997||iter>=80)&&iter<steps) {
        iter+=bv::contract(n,d,Z,l,h,ml,mh,[&R](double u){return R.W(u);},iter>=80?steps-iter:1,maxrho);
        if(iter>80) break;
      }
#endif
      
      // Conditional bounds on the mean weight. The pilot only proposes
      // two positive thresholds. See inst/mean36.md.
      if(physical && n>128 && iter==96 && rho>.05){
          try {
              V pilot(n),pl=l,ph=h,ql1(n),qh1(n);
              for(int i=0;i<n;++i)pilot[i]=(l[i]+h[i])*.5;
              for(int t=0;t<36;++t){
                  I b0=proj(pilot,ql1,true);
                  for(int i=0;i<n;++i){
                      auto res=R.W(std::max(0.,ql1[i]-b0.l));
                      pilot[i]=std::max(l[i],std::min(h[i],(res.l+res.h)*.5));
                  }
              }
              double test=0;
              for(int i=0;i<n;++i)test+=pilot[i]/n;
              const double L0=test*.95, H0=test*1.05;
              bool needL=ml<L0, needH=mh>H0;
              for(int t=0;t<240 && (needL||needH);++t) {
                  if(needL){
                      proj(pl,ql1,true);
                      double b0=(I(.5)/L0).l;
                      I sum;
                      for(int i=0;i<n;++i){
                          pl[i]=std::max(pl[i],R.W(std::max(0.,bv::up(ql1[i]-b0))).l);
                          sum=sum+pl[i];
                      }
                      ml=std::max(ml,std::min(L0,(sum/I(n)).l));
                      if(ml>=L0)needL=false;
                  }
                  if(needH){
                      proj(ph,qh1,false);
                      double b0=(I(.5)/H0).h;
                      I sum;
                      for(int i=0;i<n;++i){
                          ph[i]=std::min(ph[i],R.W(std::max(0.,bv::dn(qh1[i]-b0))).h);
                          sum=sum+ph[i];
                      }
                      mh=std::min(mh,std::max(H0,(sum/I(n)).h));
                      if(mh<=H0)needH=false;
                  }
              }
          } catch(int){}
      }
      last=rho;
    }
    Vec v(n),q(n),lowv(n),highv(n);
    B rho=real(0);
    for(int i=0;i<n;++i){
      chk(l[i]>0&&l[i]<=h[i]&&std::isfinite(h[i]),61);
      lowv[i]=real(lo[i]=l[i]);highv[i]=real(hi[i]=h[i]);
      v[i]=mul(plus(lowv[i],highv[i]),real(.5));
      rho=vmax(rho,divi(sub(highv[i],lowv[i]),plus(highv[i],lowv[i])));
    }
    G->solve(v,q,true);
    B risk=vmin(regret(rho,n,d),quadratic(*G,lowv,highv,rho));
    B total=mul(real(n),plus(mul(R.p,loga(pi2())),mul(real(.5),G->ld)));
    for(int i=0;i<n;++i){
       B u=vmax(real(0),sub(q[i],G->b));
       total=plus(total,R.price(u));
    }
    out[0]=down(sub(total,risk));out[1]=up(total);
    out[2]=iter;out[3]=up(rho);out[4]=up(risk);
    chk(out[0]<=out[1],62);
  }
};
}

extern "C" void* pn_vx_open(double*x,int n,int d,int b) noexcept {
 if(!x||d<1||d>8||n<=d+1||n>2048||b<128||b>1024)return nullptr;
 try{return new vx::Solver(x,n,d,b);}catch(...){return nullptr;}
}
extern "C" void pn_vx_close(void*x) noexcept{delete static_cast<vx::Solver*>(x);}
extern "C" int pn_vx_solve(void*x,double a,double r,double t,int steps,double tol,double*out) noexcept{
 try{
  if(!x||!out)return 90;
  auto s=static_cast<vx::Solver*>(x);
  std::vector<double> lo(s->n),hi(s->n);
  s->solve(a,r,t,steps,tol,out,lo.data(),hi.data()); return 0;
 }catch(int e){return e;}catch(...){return 92;}
}

extern "C" int pn_vx_solve36(void*x,double a,double r,double t,int steps,double tol,double*out) noexcept{
 try{
  if(!x||!out)return 90;
  auto s=static_cast<vx::Solver*>(x);
  std::vector<double> lo(s->n),hi(s->n);
  s->solve(a,r,t,steps,tol,out,lo.data(),hi.data(),nullptr,true); return 0;
 }catch(int e){return e;}catch(...){return 92;}
}

// 9036 interface. The arguments are balls enclosing exact physical
// coordinates. The two returned vectors specify their exact midpoint.
extern "C" void* pn_open36(double*x,int n,int d,int bits,const double*pin) noexcept {
  try{return new vx::Solver(x,n,d,bits,pin);}catch(...){return nullptr;}
}
extern "C" void* pn_open37(double*x,int n,int d,int bits,const double*pin) noexcept {
  try{return new vx::Solver(x,n,d,bits,pin,true);}catch(...){return nullptr;}
}
extern "C" int pn_price36(void*x,arb_srcptr a,arb_srcptr de,arb_srcptr al,
                           double*out,double*lo,double*hi) noexcept {
  try{
    auto s=static_cast<vx::Solver*>(x);
    pnfix::Ball t[3];
    arb_set(t[0],a);arb_set(t[1],de);arb_set(t[2],al);
    s->solve(0,0,0,s->n>128?240:640,1.e-9,out,lo,hi,t,s->n<=128);
    return 0;
  }catch(...){return 1;}
}
