// Include after axis31.h. See inst/high31.md. All alpha, r <= 1.
inline double high31(double a,double r,double s,double l,double h,int n,int d){
    if(s>1)return INFINITY;
    ensure(a>=.5&&r>0&&r<s&&l>0&&l<=h&&h<1&&n>0&&d>0);
    Ball k=Ball(a)+d*.5,t=l,A=Ball(a)+r,x=k+r,y=1+Ball(r);
    Ball z=1+t*(Ball(a)+s),q=1+t*s;
    Ball delta=expr(k*(logr(k)-1)-gamlog(k))*(psi(1)-psi(r));
    Ball variance=psi1_axis31(y)-t*t*psi1_axis31(1+t*r);
    if(!variance.positive())return INFINITY;
    Ball loss=delta*root(variance/(1+delta))/2;
    Ball C=psi(x)-psi(y)+s*psi1_axis31(x)+k/(x*x)+a/(A*A)
          -t*(psi(z)-psi(q))-r*t*t*psi1_axis31(z)+loss;
    Ball w=logr(Ball(s)/r);
    return (n*Ball(s)*large(0,C)*w*w/8).up();
}
