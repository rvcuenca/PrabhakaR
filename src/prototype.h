// All-geometry, all-shape floors on nested slabs. See inst/PRUNE.md.
namespace pn_value {
namespace {
Ball dispersion(Ball a,Ball p){
    return (a+p)*logr(a+p)-p-a*logr(a)+shape(a,p);
}
Ball gain(Ball b,Ball h,Ball p) {
    if(arb_is_zero(h.v))return 0;
    Ball x=b+h, y=p*(x+p)/(b+p),M,P;
    arb_hypgeom_1f1(M.v,b.v,x.v,y.v,0,prec);
    arb_hypgeom_1f1(P.v,(b+1).v,(x+1).v,y.v,0,prec);
    Ball mu=b*P/(x*M);
    Ball v=p*logr(mu)+logr(M)-mu*y+shape(b,p)-shape(x,p);
    return large(0,small(dispersion(b,p),v));
}
std::pair<double,double> cut(double b,Ball p,double base,int n,Ball goal) {
    if(arb_ge(Ball(base).v,goal.v))return {0.,base};
    if(arb_lt((base+n*dispersion(b,p)).v,goal.v))return {-1.,base};
    double l=0.,r=128.;
    auto floor=[&](double h){return (base+n*gain(b,h,p)).down();};
    double a=floor(r);
    if(!arb_ge(Ball(a).v,goal.v))return {-1.,base};
    for(int j=0;j<13;++j){
        double m=(l+r)*.5;double v=floor(m);
        if(arb_ge(Ball(v).v,goal.v)){r=m;a=v;}else l=m;
    }
    return {r,a};
}
double gaussian(const double* x,int n,int d) {
    Matrix y(d,n),z(n,d),cov(d,d),L(d,d);
    for(int j=0;j<d;++j){
        Ball m;
        for(int i=0;i<n;++i)m+=Ball(x[i+n*j])-x[n*j];
        m=m/n;
        for(int i=0;i<n;++i)y.put(j,i,(Ball(x[i+n*j])-x[n*j])-m);
    }
    arb_mat_transpose(z.x,y.x);
    arb_mat_mul(cov.x,y.x,z.x,prec);
    ensure(arb_mat_cho(L.x,cov.x,prec));
    return (n*.5*(d*(1+logr(2*pi())-logr(n))+L.logdet_from_cholesky())).down();
}
}
}
extern "C" void pn_prototype_cover(double* X,int n,int d,int bits,double seconds,
                   double U,double* out,double* tab,int* status) noexcept{
    using namespace pn_value;
    Budget time(seconds);*status=5;
    try{
        ensure(n>d&&n<=2048&&d>0&&d<=8&&std::isfinite(seconds)&&seconds>0&&std::isfinite(U));
        for(int i=0;i<n*d;++i)ensure(std::isfinite(X[i]));
        prec=bits; Design z(X,n,d);Ball p=d*.5,goal=Ball(U)-Ball(1)/100;
        Point c=endpoint(z,.5,nullptr,time);
        out[0]=gaussian(X,n,d);
        double parent=tail(n,d,.5,c.cost.lo);
        for(int i=0;i<96;++i) {
            time.poll();
            double a=std::ldexp(1.+(i%16)/16.,i/16-1);
            double b=std::ldexp(1.+((i+1)%16)/16.,(i+1)/16-1);
            double f=i?endpoint(z,a,&c,time).cost.lo:c.cost.lo;
            parent=std::max(parent,tail(n,d,a,f));
            Ball improvement;
            // Mandatory Beta(b+j,h_j) for all j>=0,
            // h_j <= (delta+j)/alpha - j. See inst/moving-box.md.
            for(int j:{0,1,2,4,8,16})
                improvement=large(improvement,gain(b+j,Ball(j+1)/31,p));
            auto H=cut(b,p,parent,n,goal),G=cut(b+1,p,parent,n,goal);
            tab[i]=a;tab[i+96]=b;tab[i+192]=f;tab[i+288]=parent;
            tab[i+384]=(parent+n*improvement).down();
            tab[i+480]=(parent+n*gain(b,1./32,p)).down();
            tab[i+576]=H.first;tab[i+672]=H.second;tab[i+768]=G.first;tab[i+864]=G.second;
        }
        out[4]=time.elapsed();*status=0;
    }catch(const Timeout&){*status=2;}
     catch(const Numerical&){*status=4;}
     catch(...){*status=5;}
}
