// Included in namespace pn_value::ordinary. See inst/axis31.md.
// Each entry bounds n * H * width^2 / 8 for one pure coordinate.
// The two r entries are at a and b, respectively.
struct Axis31 { double ha,hr0,hr1; };

// Enclose trigamma at a positive argument. The partial fraction
// expansion of coth gives alternating one-sided Bernoulli remainders.
inline Ball psi1_axis31(Ball x){
    ensure(x.positive());
    Ball z;
    while(arb_lt(x.v,Ball(4).v)){
        z+=1/(x*x);
        x+=1;
    }
    Ball t=1/x,v=t*t;
    Ball mid=z+t+v/2+t*v*(1/Ball(6)+v*(0-1/Ball(30)+v*
                   (1/Ball(42)+v*(0-1/Ball(30)+v*(5/Ball(66))))));
    Ball last=(691/Ball(2730))*t*v*v*v*v*v*v;
    Ball out;
    arb_union(out.v,mid.v,(mid-last).v,prec);
    return out;
}

inline Axis31 axis31(double a,double b,double r,double s,
                     double l,double h,int n,int d){
    ensure(0<a&&a<b&&0<r&&r<s&&0<l&&l<=h&&h<=1&&n>0&&d>0);
    Ball p=d*.5,al=l,aa=al*al,wa=Ball(b)-a,wr=Ball(s)-r;
    Ball x=Ball(a)+s;
    Ball Ha=psi1_axis31(a)-psi1_axis31(Ball(a)+p)
           -aa*(psi1_axis31(al*x)-psi1_axis31(al*(x+p)));
    Ball base=psi1_axis31(r);
    auto r_cost=[&](double A){
        Ball H=base-aa*psi1_axis31(al*(Ball(A)+r));
        return (n*large(0,H)*wr*wr/8).up();
    };
    return {(n*large(0,Ha)*wa*wa/8).up(), r_cost(a), r_cost(b)};
}
