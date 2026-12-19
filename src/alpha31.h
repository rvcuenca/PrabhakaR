// Uniform alpha interpolation via beta resolvents. See inst/alpha31.md.
// Include after ordinary_angle.h in the ordinary namespace.
double alpha31(double a,double r,double l,double h,int n,double d){
    if(!(d>=1&&d<=8&&d==std::floor(d)&&n>=1&&a>=.5&&a<=8&&
         r>=.03125&&r<1&&l>=.125&&h>l&&h<=.96875))return INFINITY;
    // U[j][i] / 32 bounds z times the mean under the exponential tilt -z
    // of Beta((4+i)/4, R[j]/32) for every z>=0. See alpha31.md.
    static constexpr int R[]={1,2,3,4,5,6,8,10,12,16,20,24,28};
    static constexpr int U[13][37]={
     {95,110,124,137,150,163,175,187,199,211,222,234,245,256,268,279,290,300,311,322,333,343,354,364,375,385,396,406,416,427,437,447,457,467,477,488,498},
     {78,91,104,116,128,140,151,163,174,185,196,207,217,228,238,249,259,270,280,290,300,310,321,331,341,351,361,370,380,390,400,410,420,429,439,449,458},
     {68,81,93,105,116,127,138,149,160,170,181,191,201,212,222,232,242,252,262,272,282,291,301,311,321,330,340,350,359,369,378,388,397,407,416,426,435},
     {62,74,85,97,108,118,129,139,150,160,170,180,190,200,210,220,230,240,249,259,269,278,288,297,307,316,326,335,345,354,363,373,382,391,401,410,419},
     {57,69,80,91,101,112,122,132,142,152,162,172,182,192,201,211,221,230,240,249,259,268,277,287,296,306,315,324,333,343,352,361,370,379,388,398,407},
     {54,65,76,86,96,107,117,127,137,146,156,166,175,185,194,204,213,223,232,241,251,260,269,278,288,297,306,315,324,333,342,351,361,370,379,388,397},
     {49,59,69,79,89,99,109,118,128,137,147,156,165,175,184,193,202,211,220,229,238,248,257,266,274,283,292,301,310,319,328,337,346,355,363,372,381},
     {45,55,65,74,84,93,103,112,121,130,140,149,158,167,176,185,194,203,212,220,229,238,247,256,265,273,282,291,300,308,317,326,335,343,352,361,369},
     {42,52,61,71,80,89,98,107,116,125,134,143,152,161,170,178,187,196,205,213,222,231,240,248,257,266,274,283,291,300,309,317,326,334,343,352,360},
     {38,47,56,65,74,83,92,100,109,118,126,135,143,152,161,169,178,186,195,203,212,220,229,237,245,254,262,271,279,288,296,304,313,321,330,338,346},
     {36,45,53,62,70,79,87,96,104,112,121,129,138,146,154,163,171,179,188,196,204,213,221,229,237,246,254,262,270,279,287,295,304,312,320,328,336},
     {34,43,51,59,68,76,84,92,101,109,117,125,133,142,150,158,166,174,183,191,199,207,215,223,232,240,248,256,264,272,280,289,297,305,313,321,329},
     {33,41,49,58,66,74,82,90,98,106,114,122,130,138,147,155,163,171,179,187,195,203,211,219,227,235,243,251,260,268,276,284,292,300,308,316,324},
    };
    // Avoid rounding k=a+p before choosing the upper shape.
    const int i=int(std::ceil(4*a))+2*int(d)-4;
    if(i<0||i+8>=37)return INFINITY;
    int row=0;
    while(row+1<13&&32*r>=R[row+1])++row;
    const double m0=U[row][i]/32.,m1=U[row][i+4]/32.,m2=U[row][i+8]/32.;
    const double p=d/2,K=std::max(m0,m2-2);
    const double M=std::max(p+.25,p*p+std::max(0.,m1-2*p-1)*m0);
    // All m values, p, K, M and the table indices above are small dyadics.
    static constexpr int generic[]={49,78,111,147,191,238,287,345};
    int N=generic[int(d)-1];
    for(int j=1;j<=9;++j)if(K<=p+.5*j){
        N=angle_witness[int(d)-1][j-1][4];
        break;
    }
    Ball A=Ball(a)+r,ir=1/Ball(r),ih=1/Ball(h),two=2/(1+Ball(r));
    Ball b=ih+small(0,A+p-m0)/9;
    if(!b.positive())return INFINITY;
    // j>8 contributes at most 1/(8b) and 1/(8(lb)^2).
    Ball B=.125/b,P=.125/(b*b),score=M*B,cross=N*B*B;
    for(int j=8;j>=1;--j){
        // (j/(j+1))^j is decreasing. For j=1 use the exact maximum.
        Ball C=j==1?(ir+1)/4:
            (two+(ir-two)*(j==2?.4453125:j==3?.421875:.41015625))/(j+1);
        // C is still the density-ratio bound. The later mean-based
        // comparison is only a bound on the integrated likelihood.
        Ball m=A+j/Ball(l)-1/C;
        Ball Mj=small(M,large(std::max(p*p,p+.25),m*m));
        // A+j/l-1/C <= a+j*(1/l-r) by the Bernstein bound.
        // The small dyadic comparisons here are exact at >=128 bits.
        int Nj=N;
        for(int t=1;t<=9;++t)
            if(arb_le(((Ball(a)-.5*t-j*Ball(r))*l+j).v,Ball(0).v)){
                Nj=std::min(N,angle_witness[int(d)-1][t-1][4]);
                break;
            }
        Ball den=A+p-m0+j*ih;
        if(den.positive())C=small(C,1/den);
        Ball w=j+l*A,coef=j/(w*w),sq=C*C;
        // y exp(-y/alpha) <= h/e < 3h/8.
        if(j==1)sq=small(sq,.375*Ball(h)*ir);
        Ball first=coef*C;
        score+=Mj*first;
        cross+=Nj*(2*B*first+coef*coef*sq);
        B+=first;
        P+=j*coef*sq;
    }
    Ball H=score*score+cross+M*P/(Ball(l)*l);
    Ball width=Ball(h)-l;
    if(!H.positive())return INFINITY;
    return (n*H*width*width/8).up();
}
