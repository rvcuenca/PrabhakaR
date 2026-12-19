// Additional log-r bound. Include after axis31.h. See inst/ratio31.md.
// Returns the total maximum interpolation charge on this ratio pair.
inline double ratio31(double a,double r,double s,double l,double h,int n,int d){
    if(h>.5)return INFINITY;
    ensure(0<a&&0<r&&r<s&&0<l&&l<=h&&n>0&&d>0);
    Ball k=Ball(a)+d*.5,t=l,w=logr(Ball(s)/r),A=Ball(a)+r;
    Ball z=1+t*(Ball(a)+s),q=1+t*(Ball(s)-1);
    Ball D=(psi(1+(k+r)/2)-psi((1+Ball(r))/2))/2;
    Ball C=D+a/(A*A)+s*psi1_axis31(1+Ball(r))
          -t*(psi(z)-psi(q))-r*t*t*psi1_axis31(z);
    return (n*Ball(s)*large(0,C)*w*w/8).up();
}
