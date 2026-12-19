// Ordinary profile on R <= delta/alpha <= S, R >= 1.
// Use the reciprocal coordinate 1/(a+r) only after profiling scatter.
// See inst/inverse36.md for the compensated Mellin calculation.
inline double inverse36(double a,double r,double s,double l,double h,int n,int d){
    if(!(n>=1 && d>=1 && d<=8 && a>=.5 && a<=32 && r>=1 &&
         r<s && s<=256 && l>=.125 && l<=h && h<=.96875))return INFINITY;
    const Ball p=.5*d,m=a,k=p+m,C=p+.25,U=large(p*p,m*m),M=large(U,C);
    static constexpr int fallback[]={49,78,111,147,191,238,287,345};
    int N=fallback[d-1];
    for(int j=1;j<=9;++j)if(a<=.5*j){N=angle_witness[d-1][j-1][4];break;}
    // Cubic upper certificate. A proposed square only improves a
    // universally valid bound if its quadratic has negative leading term.
    Ball K=m*U+C*k;
    for(double shift:{0.,-.125,-.25,.125}){
        Ball q=p+shift,T=3*p+1-k-2*q;
        if(T.positive()){
            Ball b=large(0,3*p*p+3*p+1-q*q-2*(k+1)*q);
            Ball alt=k*q*q-p*p*p+b*b/(4*T);
            if(alt.positive())K=small(K,alt);
        }
    }
    const Ball L=l,H=h,t=1/Ball(r),z=1+m*t;
    // A^2 B <= b. The h' term is bounded using both 1 and 1/2+v/(6l).
    Ball b=H*z/2+t*small(1,.5+t/(4*L));
    Ball hprime=small(z,z/2+(z+2)*t/(6*L));
    Ball curvature=(M*M+N)*b*b+U*hprime+K*z*(H*z/3+t);
    Ball width=(Ball(s)-r)/((m+r)*(m+s));
    if(!curvature.positive())return INFINITY;
    return (n*curvature*width*width/8).up();
}
