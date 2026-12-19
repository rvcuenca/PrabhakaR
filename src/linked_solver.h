// Linked precision Gamma(a)/Gamma(a+1) mixture, mixing mass t = a*c.
// Compiled as an independent sidecar against PrabhakaR 0.2.0.9026.
#ifndef PN_LINKED_SOLVER_H
#define PN_LINKED_SOLVER_H
#include <queue>
#include <cfenv>
#include <cfloat>
#include <tuple>
#include <cstdio>
namespace pn_value {
namespace {
namespace linked {
#ifdef PN_LINKED_TRACE
thread_local std::FILE *trace=nullptr;
#endif
static constexpr double fuzz=0x1p-46;
static constexpr double delta=0x1p-38;
inline double up(double x){return (x+std::abs(x)*fuzz)+1.e-220;}
inline double dn(double x){return (x-std::abs(x)*fuzz)-1.e-220;}
struct I {
    double l,h;
    I(double a=0.):l(a),h(a){}
    I(double a,double b):l(a),h(b){}
    I(const Ball& b):l(b.down()),h(b.up()){}
};
inline I operator+(I a,I b){return {dn(a.l+b.l),up(a.h+b.h)};}
inline I operator-(I a,I b){return {dn(a.l-b.h),up(a.h-b.l)};}
inline I operator*(I a,I b) {
    double x=a.l*b.l,y=a.l*b.h,z=a.h*b.l,w=a.h*b.h;
    return {dn(std::min(std::min(x,y),std::min(z,w))),up(std::max(std::max(x,y),std::max(z,w)))};
}
inline I recip(I a){ensure(a.l>0);return {dn(1/a.h),up(1/a.l)};}
inline I operator/(I a,I b){return a*recip(b);}
inline void check(I a){ensure(a.l>=-1.e50 && a.h<=1.e50 && a.l<=a.h);}

struct Work {
    const Design &D;
    int n,d,m,h;
    const Budget &time;
    Point C;
    DV raw,base;
    BV Y;
    int iterations=0,transfers=0,vertices=0;
    double max_h=0.;
    bool recover36=false;
    Work(const Design &data,const Budget &tt,const Point* saved=nullptr):D(data),n(D.n),d(D.d),m(d+1),h(m*(m+1)/2),
            time(tt),C(saved?*saved:endpoint(D,.5,nullptr,time)),raw(h*n),base(n),Y(m*n) {
        // endpoint() accepted only after the Cauchy curvature and gradient test.
        Matrix V(d,d),L(d,d),X(d,n),Z(d,n);
        for(int j=0;j<d;++j){
            for(int k=0;k<d;++k)V.put(j,k,C.model.V[j*d+k]);
            for(int i=0;i<n;++i)X.put(j,i,Ball(D.x[i+n*j])-C.model.mu[j]);
        }
        ensure(arb_mat_cho(L.x,V.x,prec));arb_mat_solve_tril(Z.x,L.x,X.x,0,prec);
        for(int i=0;i<n;++i){
            Ball q=(1+sqnorm(Z,d,i))/2;
            base[i]=(Ball(m/2.)/q).down();
            ensure(base[i]>0.);
            for(int j=0;j<m;++j)Y[i*m+j]=j==d?Ball(1):Z(j,i);
            int k=0;
            for(int j=0;j<m;++j)for(int l=0;l<=j;++l){
                Ball xy=Y[i*m+j]*Y[i*m+l];
                double x=xy.down();
                double r=std::abs(x)*0x1p-46+1.e-160;
                ensure(std::abs(x)<1.e20 && arb_le(xy.v,(Ball(x)+r).v));
                raw[(k++)*n+i]=x;
            }
        }
    }
    // Fast rigorous q_i = n/2 z_i' (sum w_j z_j z_j')^(-1) z_i.
    // Certified dot-product inflation; interval LDL elimination for the small matrix.
    void leverage_arb(const DV& w,DV& q,bool upper)const{
        Matrix Z(m,n),ZT(n,m),M(m,m),L(m,m),R(m,n);
        for(int row=0;row<n;++row)for(int j=0;j<m;++j){
            Z.put(j,row,Y[row*m+j]);
            ZT.put(row,j,Y[row*m+j]*w[row]);
        }
        arb_mat_mul(M.x,Z.x,ZT.x,prec);
        ensure(arb_mat_cho(L.x,M.x,prec));
        arb_mat_solve_tril(R.x,L.x,Z.x,0,prec);
        for(int row=0;row<n;++row){
            Ball v=n/2.*sqnorm(R,m,row);
            q[row]=upper?v.up():v.down();
            ensure(q[row]>0.&&q[row]<1.e40);
        }
    }
    void leverage(const DV& w,DV& q,bool upper)const{
        try{return leverage_fast(w,q,upper);}
        catch(const Numerical&){
            if(!recover36)throw;
            for(double v:w)ensure(v>1.e-25&&v<1.e8);
            leverage_arb(w,q,upper);
        }
    }
    void leverage_fast(const DV& w,DV& q,bool upper)const{
        I a[10][10];
        for(double v:w)ensure(v>1.e-25&&v<1.e8);
        int k=0;
        for(int j=0;j<m;++j)for(int l=0;l<=j;++l){
            auto v=raw.data()+n*(k++);
            double s=0.,e=0.;
            for(int i=0;i<n;++i){double t=v[i]*w[i];s+=t;e+=std::abs(t);}
            double r=e*delta+1.e-135;
            a[j][l]={dn(s-r),up(s+r)};
        }
        // Symmetric sweep. Trailing block is Schur complement, leading block
        // the inverse of the processed principal block.
        for(int j=0;j<m;++j){
            I x=recip(a[j][j]);check(x);
            for(int l=0;l<j;++l){
                I y=x*a[j][l];
                for(int b=0;b<=l;++b)a[l][b]=a[l][b]+y*a[j][b];
            }
            for(int l=j+1;l<m;++l){
                I y=x*a[l][j];
                for(int b=0;b<j;++b)a[l][b]=a[l][b]-y*a[j][b];
                for(int b=j+1;b<=l;++b)a[l][b]=a[l][b]-y*a[b][j];
            }
            for(int l=0;l<j;++l)a[j][l]=I(0)-x*a[j][l];
            for(int l=j+1;l<m;++l)a[l][j]=x*a[l][j];
            a[j][j]=x;
            for(int l=0;l<m;++l)for(int b=0;b<=l;++b)check(a[l][b]);
        }
        double t[100],r[100];
        k=0;
        for(int j=0;j<m;++j)for(int l=0;l<=j;++l){
            check(a[j][l]);
            I y=a[j][l]*(j==l?n/2.:double(n));
            t[k]=y.l;
            r[k]=up(y.h-y.l)+delta*std::abs(y.l)+1.e-110;
            ++k;
        }
        std::fill(q.begin(),q.end(),0.);
        double e[2048]={};
        for(int j=0;j<h;++j){
            auto v=raw.data()+n*j;
            for(int i=0;i<n;++i){q[i]+=v[i]*t[j];e[i]+=std::abs(v[i])*r[j];}
        }
        for(int i=0;i<n;++i){
            const double b=2*e[i]+1.e-75;
            q[i]=upper?up(q[i]+b):dn(q[i]-b);
            if(recover36 && !(q[i]>0. && q[i]<1.e40)){
                // A binary64 endpoint lost its sign on an ill-conditioned
                // design. Recompute every entry using the original balls.
                leverage_arb(w,q,upper);
                return;
            }
            ensure(q[i]>0. && q[i]<1.e40);
        }
#ifdef PN_LINKED_AUDIT
        Matrix Z(m,n),ZT(n,m),M(m,m),L(m,m),R(m,n);
        for(int i=0;i<n;++i) for(int j=0;j<m;++j){
            Z.put(j,i,Y[i*m+j]);ZT.put(i,j,Y[i*m+j]*w[i]);
        }
        arb_mat_mul(M.x,Z.x,ZT.x,prec);
        ensure(arb_mat_cho(L.x,M.x,prec));arb_mat_solve_tril(R.x,L.x,Z.x,0,prec);
        for(int i=0;i<n;++i){
            Ball v=n/2.*sqnorm(R,m,i);
            ensure(upper?arb_lt(v.v,Ball(q[i]).v):arb_gt(v.v,Ball(q[i]).v));
        }
#endif
    }
};
struct PriceLink {
    double lo=0.,hi=0.,a=0.,t=0.;
    DV w;
};
struct Coeff {
    Ball a,t,p,k,e;
    double kl,kh,el,eh;
    Coeff(double aa,Ball tt,int d):a(aa),t(tt),p(d/2.),k(a+p),e(t*k/(a*(1-t))){
        kl=k.down();kh=k.up();el=e.down();eh=e.up();
    }
};
Ball radial(const Coeff& c,const Ball& r){return c.k*logr(1+r)-logr(1+c.e/(1+r));}
Ball constant_l(const Coeff& c){return c.p*logr(2*pi())+shape(c.a,c.p)-logr(1-c.t);}
// Price exact midpoint-weight model. Its raw scatter V is the weighted scatter.
// In the whitened coordinates det(V) = det(C) det(M)/mean(w).
Ball midpoint_price(const Work& W,const Coeff& c,const DV& w){
    int n=W.n,m=W.m;
    Matrix M(m,m),L(m,m),X(m,n),Y(m,n),ZT(n,m);
    Ball sum;
    for(int i=0;i<n;++i){
        sum+=w[i];
        for(int j=0;j<m;++j){
            X.put(j,i,W.Y[i*m+j]);ZT.put(i,j,W.Y[i*m+j]*w[i]);
        }
    }
    arb_mat_mul(M.x,X.x,ZT.x,prec);
    ensure(arb_mat_cho(L.x,M.x,prec));arb_mat_solve_tril(Y.x,L.x,X.x,0,prec);
    Matrix B(W.d,W.d),A(W.d,W.d);
    for(int j=0;j<W.d;++j)for(int l=0;l<W.d;++l)B.put(j,l,W.C.model.V[j*W.d+l]);
    ensure(arb_mat_cho(A.x,B.x,prec));
    Ball b=Ball(n)/(2*sum);
    Ball val=n*constant_l(c)+n/2.*(A.logdet_from_cholesky()+L.logdet_from_cholesky()-m*logr(n)-logr(sum/n));
    for(int i=0;i<n;++i)val+=radial(c,n/2.*sqnorm(Y,m,i)-b);
    return val;
}
double export_price(const Work& W,const PriceLink& point,double *mu,double *om,double *cc){
    int n=W.n,d=W.d;
    Ball a=point.a,t=point.t;
    *cc=(t/a).down();
    if(!arb_le(Ball(1./128.).v,(a*(*cc)).v))*cc=(t/a).up();
    t=a*(*cc);
    ensure(arb_le(Ball(1./128.).v,t.v) && arb_le(t.v,Ball(127./128.).v));
    Coeff c(point.a,t,d);
    Ball sum;
    for(double w:point.w)sum+=w;
    Matrix X(d,n),Z(n,d),D(d,d),L(d,d),Y(d,n);
    for(int j=0;j<d;++j){
        Ball s;
        for(int i=0;i<n;++i)s+=Ball(W.D.x[i+n*j])*point.w[i];
        mu[j]=(s/sum).down();
        for(int i=0;i<n;++i){
            Ball y=Ball(W.D.x[i+n*j])-mu[j];
            X.put(j,i,y);Z.put(i,j,y*point.w[i]);
        }
    }
    arb_mat_mul(D.x,X.x,Z.x,prec);
    for(int j=0;j<d;++j)for(int l=0;l<=j;++l){
        double x=(D(j,l)/(n*(a+t))).down();om[j*d+l]=om[l*d+j]=x;
        D.put(j,l,x);D.put(l,j,x);
    }
    ensure(arb_mat_cho(L.x,D.x,prec));arb_mat_solve_tril(Y.x,L.x,X.x,0,prec);
    Ball val=n*(constant_l(c)+c.p*logr(a+t)) + n/2.*L.logdet_from_cholesky();
    for(int i=0;i<n;++i)val+=radial(c,sqnorm(Y,d,i)/(2*(a+t)));
    return val.up();
}
double student_transfer(Work &W,const Coeff &c,double aa){
    ++W.transfers;
    double low=aa==.5?W.C.cost.lo:endpoint(W.D,aa,&W.C,W.time).cost.lo;
    Ball s=c.a/(c.a+c.t);
    Ball z=small(1,large(0,(c.e-c.k*(1-s))/(c.e*(c.k+1)*(1-s))));
    return (Ball(low)+W.n*(c.a*logr(s)-logr(1-c.t)-c.k*logr(1-(1-s)*z)-logr(1+c.e*z))).down();
}
PriceLink vertex(Work &W,double aa,double tt,const Ball* exact=nullptr){
    W.time.poll();++W.vertices;
    int n=W.n;
    Coeff c(aa,exact?*exact:Ball(tt),W.d);
    Ball B=c.k-c.e*(1-c.a);
    Ball L=(root(B*B+4*(1+c.e)*c.e*c.a)-B)/(2*(1+c.e));
    double bl=(.5/(c.a+L)).down(),bh=(.5/c.a).up();
    Ball A=c.a-.5;
    double U=1;
    // (r+bl)W(r)>m/2 on r>=U from positive leading and threshold values.
    for(;;){
        Ball Y=1+U;
        Ball P=c.e*(A+1)-c.k*(1-Ball(bl));
        if((A*Y*Y+P*Y-c.e*(c.k+1)*(1-Ball(bl))).positive() && (2*A*Y+P).positive()) break;
        U*=2;ensure(U<1.e10);
    }
    DV l(n),h(n,(c.k+c.e/(1+c.e)).up()),ql(n),qh(n),w(n);
    for(int i=0;i<n;++i)l[i]=dn(.08*W.base[i]/(U+1));
#ifdef PN_LINKED_AUDIT
    for(int i=0;i<n;++i)ensure(arb_lt(Ball(l[i]).v,(.085*Ball(W.base[i])/(1+U)).v));
#endif
    double rho=1;
    int cap=aa<.62&&tt<.42?1400:440;
    for(int it=0;it<cap;++it){
        ++W.iterations;
        if(!(it%16))W.time.poll();
        W.leverage(l,ql,true);W.leverage(h,qh,false);
        double sl=0.,sh=0.,ll=0.,lh=0.;rho=0.;
        for(int i=0;i<n;++i){
            double y=up(1+std::max(0.,up(ql[i]-bl)));
            double x=dn(1+std::max(0.,dn(qh[i]-bh)));
            double pl=dn(c.el/up(y+c.eh)),ph=up(c.eh/dn(x+c.el));
            double xl=dn(dn(c.kl+pl)/y),xh=up(up(c.kh+ph)/x);
#ifdef PN_LINKED_AUDIT
            Ball yl=large(1,1+Ball(ql[i])-bl);
            Ball yh=large(1,1+Ball(qh[i])-bh);
            Ball al=c.e/(yl+c.e),ah=c.e/(yh+c.e);
            ensure(arb_lt(Ball(pl).v,al.v) && arb_gt(Ball(ph).v,ah.v));
            ensure(arb_lt(Ball(xl).v,((c.k+al)/yl).v) && arb_gt(Ball(xh).v,((c.k+ah)/yh).v));
#endif
            l[i]=std::max(xl,l[i]);h[i]=std::min(xh,h[i]);
            ensure(h[i]>=l[i] && l[i]>1.e-25 && h[i]<1.e8);
            sl+=l[i];sh+=h[i];ll+=pl;lh+=ph;
            w[i]=(h[i]+l[i])/2;
            rho=std::max(rho,up(up(std::max(h[i]-w[i],w[i]-l[i]))/w[i]));
        }
#ifdef PN_LINKED_AUDIT
        Ball loww,highw;
        for(int i=0;i<n;++i){
            ensure(arb_le(((1-Ball(rho))*w[i]).v,Ball(l[i]).v));
            ensure(arb_le(Ball(h[i]).v,((1+Ball(rho))*w[i]).v));
            loww+=l[i];highw+=h[i];
        }
        ensure(arb_le(Ball(sl*(1-delta)).v,loww.v));
        ensure(arb_le(highw.v,Ball(sh*(1+delta)).v));
#endif
        if(rho<.0014)break;
        // mean(w)=a+mean(lambda) as well as mean(w) itself.
        bl=std::max(bl,dn((.5*n)/std::min(sh*(1+delta),(aa*n+lh)*(1+delta))));
        bh=std::min(bh,up((.5*n)/std::max(sl*(1-delta),(aa*n+ll)*(1-delta))));
        ensure(bl<=bh);
    }
    ensure(rho<1.);
    W.max_h=std::max(W.max_h,rho);
    Ball price=midpoint_price(W,c,w);
    Ball reg=W.n*W.m/2.*(0-Ball(rho)-logr(1-Ball(rho)));
    double floor=(price-reg).down();
    if(rho>.003)floor=std::max(floor,student_transfer(W,c,aa));
    ensure(floor<=price.up());
#ifdef PN_LINKED_TRACE
    if(trace)std::fprintf(trace,"V %.17g %.17g %.17g %.17g %.17g %.17g\n",aa,tt,floor,price.up(),rho,(price-reg).down());
#endif
    return {floor,price.up(),aa,tt,std::move(w)};
}
struct Cell{
    double l,r,u,v,lower;
    bool a_first;
    bool operator<(const Cell& y) const {return lower>y.lower;}
};
struct Solve {
    Work &W;
    std::map<std::pair<double,double>,double> cache;
    PriceLink best;
    std::priority_queue<Cell> heap;
    explicit Solve(Work& w):W(w){best.hi=INFINITY;}
    double val(double a,double t){
        auto key=std::make_pair(a,t);
        auto it=cache.find(key);
        if(it!=cache.end())return it->second;
        auto z=vertex(W,a,t);
        if(z.hi<best.hi)best=z;
        return cache.emplace(key,z.lo).first->second;
    }
    Cell build(double l,double r,double u,double v,double parent){
        double p=W.d/2.;
        Ball a=std::sqrt(l*r),t=(u+v)/2;
        Ball G=shape(a,p),g=psi(a)-psi(a+p);
        Ball fl=shape(l,p)-(G+(l-a)*g);
        Ball fr=shape(r,p)-(G+(r-a)*g);
        auto entropy=[&](Ball x){return t*logr(t/x)+(1-t)*logr((1-t)/(1-x));};
        Ball fu=entropy(u),fv=entropy(v);
        int n=W.n;
        double cost=std::min({(Ball(val(l,u))-n*(fl+fu)).down(),(Ball(val(l,v))-n*(fl+fv)).down(),
                              (Ball(val(r,u))-n*(fr+fu)).down(),(Ball(val(r,v))-n*(fr+fv)).down()});
#ifdef PN_LINKED_TRACE
        if(trace)std::fprintf(trace,"C %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",l,r,u,v,a.down(),t.down(),cost,std::max(parent,cost));
#endif
        return {l,r,u,v,std::max(parent,cost),large(fl,fr).up()>=large(fu,fv).up()};
    }
    int run(int limit,double *out,double *mu,double *om){
        heap.push(build(.5,32,1./128.,127./128.,-INFINITY));
        for(;;){
            Cell x=heap.top();
            ensure(best.hi>=x.lower);
            if((Ball(best.hi)-x.lower).up()<.00995 || W.vertices+2>limit){
                out[0]=x.lower;
                out[1]=export_price(W,best,mu,om,out+4);
                out[2]=(Ball(out[1])-out[0]).up();out[3]=best.a;
                out[9]=heap.size();out[10]=x.l;out[11]=x.r;out[12]=x.u;out[13]=x.v;
                ensure(out[1]>=out[0]);
                if(arb_le((Ball(out[2])*100).v,Ball(1).v))return 0;
                return 1;
            }
            Cell y,z;
            if(x.a_first){
                double a=std::sqrt(x.l*x.r);
                ensure(a>x.l&&a<x.r);
                y=build(x.l,a,x.u,x.v,x.lower);z=build(a,x.r,x.u,x.v,x.lower);
            }else{
                double t=(x.u+x.v)/2;
                ensure(t>x.u&&t<x.v);
                y=build(x.l,x.r,x.u,t,x.lower);z=build(x.l,x.r,t,x.v,x.lower);
            }
            heap.pop();heap.push(y);heap.push(z);
        }
    }
};
}
}
} // anonymous members of pn_value
extern "C" void pn_linked_cert(double *X,int *n,int *d,int *bits,int *limit,double *seconds,
        double *out,double *mu,double *omega,int *status) noexcept{
    using namespace pn_value;
    if(!status)return;
    *status=3;
    if(!X||!n||!d||!bits||!limit||!seconds||!out||!mu||!omega)return;
    std::fill(out,out+14,NAN);
    if(FLT_EVAL_METHOD!=0||*n<=*d||*d<1||*n>2048||*d>9||*bits<128||*bits>1024||*limit<4||*limit>500000
        ||!(*seconds>0.)||!std::isfinite(*seconds)||std::fegetround()!=FE_TONEAREST
        ||!std::all_of(X,X+(*n)*(*d),[](double x){return std::isfinite(x);}))return;
    prec=*bits;
    Budget time(*seconds);
    try{
        Design data(X,*n,*d);
        linked::Work w(data,time);
        linked::Solve solve(w);
        try{*status=solve.run(*limit,out,mu,omega);}
        catch(const Timeout&){*status=2;}
        catch(const Numerical&){*status=4;}
        out[5]=w.vertices;out[6]=w.iterations;out[7]=w.transfers;out[8]=w.max_h;
    }catch(const Numerical&){*status=4;}
    catch(const Timeout&){*status=2;}
    catch(...){*status=5;}
    if(*status==0 && time.elapsed()>=*seconds)*status=2;
}

#endif // PN_LINKED_SOLVER_H
