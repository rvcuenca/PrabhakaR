// Sufficient, shape-independent test for a Gaussian optimum in one dimension.
// All nontrivial bounds are verified by Arb or by upward integer rounding.
// A work limit, unresolved sign or unsupported sample is simply a miss.
namespace uv34 {
using UB = unsigned long long;
constexpr int N = 128;
constexpr UB M = 1ULL << 26;
constexpr int C[] = {760000,625000,500000,412000,350000,300000,266000};
constexpr int E[] = {135336,49788,18316,6738,2479,912,336};
inline bool less(const B& a,const B& b){return arb_lt(a,b);}
inline B low(const B& x){return edge(x,false);}
inline B high(const B& x){return edge(x,true);}
inline B sq(const B& x){return x*x;}
inline B nz(const B& x){return arb_is_positive(x)?x:B(0);}
struct Proof {
    int n;
    int budget=24000;
    B S,mean,scale;
    std::vector<B> x;
    UB table[8][N];
    bool pay(){if(--budget<0)throw Miss(); return true;}
    // Prove e^(-k*y) <= e^(-k)*(1+k-k*y)+c*(1/sqrt(y)-1+(y-1)/2).
    bool major(const B& k,const B& c,const B& e,
               const B& l,const B& h,int dep) {
        pay();
        B m=(l+h)*B(.5),one(1);
        auto F=[&](const B& y) {
            return e*(one+k*(one-y))+c*(one/sqp(y)+(y-B(3))*B(.5))-expb(-k*y);
        };
        if(arb_ge(one,l)&&arb_le(one,h)&&arb_is_positive(l)) {
            // Convexity on the entire interval and exact contact at one.
            if(arb_ge(B(.75)*c,k*k*h*h*sqp(h)*expb(-k*l)))return true;
        }
        if(!arb_is_positive(l)){
            if(arb_ge(c*(one/sqp(h)-B(1.5)),one))return true;
        }else{
            // Lower point value and a Lipschitz enclosure on [l,h].
            B d=hull(k*(expb(-k*h)-e)+B(.5)*c*(one-one/(l*sqp(l))),
                     k*(expb(-k*l)-e)+B(.5)*c*(one-one/(h*sqp(h))));
            if(arb_is_positive(F(m)+d*hull(l-m,h-m)))return true;
            if(arb_is_positive(d)&&arb_is_positive(F(l)))return true;
            if(arb_is_negative(d)&&arb_is_positive(F(h)))return true;
        }
        if(dep>=24)return false;
        return major(k,c,e,l,m,dep+1)&&major(k,c,e,m,h,dep+1);
    }
    bool prepare() {
        for(int j=0;j<N;++j)table[0][j]=M*(j+1)/N;
        for(int i=0;i<7;++i) {
            B k(i+2),c=B(C[i])/B(1000000),e=expb(-k);
            if(!arb_lt(e,B(E[i])/B(1000000)))return false;
            // For y>=16, drop the nonnegative inverse root. The remaining
            // affine expression is increasing and already exceeds e^(-16k).
            if(!arb_is_positive(c*B(.5)-k*e)||
               !arb_is_positive(e*(B(1)-B(15)*k)+c*B(6.5)-expb(-B(16)*k)))return false;
            if(!major(k,c,e,B(0),B(16),0))return false;
            for(int j=0;j<N;++j) {
                // b in [j/N,(j+1)/N]. The line decreases because E<C.
                UB den=1000000ULL*N;
                UB num=M*(i+3)*(UB(j)*E[i]+UB(N-j)*C[i]);
                table[i+1][j]=std::min(table[i][j],(num+den-1)/den);
            }
        }
        return true;
    }
    // Large normalized scatter. Verify a common precision inequality
    // across the whole location interval using only one auxiliary scalar.
    bool scalar(const std::vector<B>& a,const std::vector<B>& b,
                const B& delta,const B& l,const B& h,int dep) {
        pay();
        B one(1),s;
        if(arb_le(l,one)&&arb_ge(h,one)&&arb_is_positive(l)){
            // V(1)=V'(1)=0 identically. V''<=0 suffices near contact.
            for(const B& v:b)s=s+v*v*expb((one-l)*v);
            if(arb_lt(s*h*h*sqp(h),B(.75*n)))return true;
        }
        // On either side of 1 the mean of the exponentials is bounded
        // by the corresponding endpoint radii, and is convex in t.
        const auto& v=arb_le(h,one)?b:a;
        B mid=(l+h)*B(.5);
        auto value=[&](const B& t) {
            B z;
            for(const B& w:v)z=z+expb((one-t)*w);
            return z/B(n);
        };
        auto tangent=[&](const B& t) {
            return (one+delta)*(B(3)-t/mid)/(B(2)*sqp(mid))
                   +delta*(t/B(10)-B(.5));
        };
        if((arb_le(h,one)||arb_ge(l,one))&&
           arb_lt(value(l),tangent(l))&&arb_lt(value(h),tangent(h)))return true;
        if(dep>=12)return false;
        return scalar(a,b,delta,l,mid,dep+1)&&scalar(a,b,delta,mid,h,dep+1);
    }
    bool broad(const std::vector<B>& a,const std::vector<B>& b,const B& delta){
        B one(1),l(1);
        if(!scalar(a,b,delta,B(0),one,0))return false;
        for(int j=0;j<12;++j){
            B h=l*B(2);
            if(!scalar(a,b,delta,l,h,0))return false;
            if(j>=2) {
                // Beyond h, sqrt(t)*exp((1-t)*v) is decreasing for
                // 2*h*v>=1. Otherwise use a linear tail majorant below.
                B z; bool down=true;
                for(const B& w:a){
                    z=z+expb((one-h)*w);
                    if(!arb_ge(B(2)*h*w,one))down=false;
                }
                if(down&&arb_lt(sqp(h)*z,B(n)))return true;
                if(arb_lt(z,B(n)*delta*(h/B(10)-B(.5))))return true;
            }
            l=h;
        }
        return false;
    }
    // Small normalized scatter. On each segment the same lines bound
    // the radial factors. Pair opposite ranks to bound the product.
    bool narrow(const std::vector<B>& r,const B& top) {
        std::vector<B> cuts={B(0),top},knots;
        for(const B& t:r)for(int j=2;j<=8;++j){
            B u=nz(low(t/B(j)));
            if(arb_gt(u,B(0))&&arb_lt(u,top))cuts.push_back(u);
            knots.push_back(u);
        }
        std::sort(cuts.begin(),cuts.end(),less);
        for(size_t a=1;a<cuts.size();++a) {
            const B& l=cuts[a-1]; const B& h=cuts[a];
            if(!arb_lt(l,h))continue;
            pay();
            int index[12];
            B prod(1);
            for(int i=0;i<n;++i){
                index[i]=0;
                for(int j=0;j<7;++j)if(arb_ge(knots[7*i+j],h))index[i]=j+1;
                B p=r[i],q=r[n-i-1],u=sqp(p*q);
                B t=p+q+B(2)*u;
                if(arb_gt(u,h))t=p+q+h+p*q/h;
                if(arb_lt(u,l))t=p+q+l+p*q/l;
                prod=prod*t;
            }
            UB best=0;
            for(int j=0;j<N;++j) {
                UB cap=M;
                for(int i=0;i<n;++i)cap=(cap*table[index[i]][j]+M-1)/M;
                if(cap>best)best=cap;
            }
            if(!arb_lt(scale*sq(B(double(best))/B(double(M))),prod))return false;
        }
        return true;
    }
    bool cover(const B& l,const B& h,int dep){
        pay();
        B m=hull(l,h),center=(l+h)*B(.5);
        auto ends=[&](const B& y){
            B q=y-m;
            return std::make_pair(nz(low(sq(q))),high(sq(q)));
        };
        auto w=ends(mean);
        B cl=nz(low(S+w.first)),ch=high(S+w.second);
        pos(cl);
        B delta=nz(low(sqp(cl/S)-B(1)));
        std::vector<B> a,b,r;
        for(const B& y:x){
            auto d=ends(y);
            B p=d.first*B(.5);
            r.push_back(p);
            a.push_back(nz(low(p/ch)));
            b.push_back(high(d.second/(B(2)*cl)));
        }
        std::sort(r.begin(),r.end(),less);
        if(narrow(r,high(ch/B(5)))&&broad(a,b,delta))return true;
        if(dep>=12)return false;
        return cover(l,center,dep+1)&&cover(center,h,dep+1);
    }
    bool run(const NumericVector& y) {
        n=y.size();
        for(double v:y){if(!R_finite(v))return false;x.emplace_back(v);mean=mean+B(v);}
        std::sort(x.begin(),x.end(),less);
        mean=mean/B(n);
        for(const B& v:x)S=S+sq(v-mean);
        S=S/B(n); pos(S);
        scale=powb(S*expb(B(1)),B(n));
        if(!prepare())return false;
        return cover(x.front(),x.back(),0);
    }
};
}
static List univar34(List req,int n,int d){
    NumericVector y=req["univar34"];
    if(n<3||n>12||d!=1||y.size()!=n)stop("Univariate screen dimensions.");
    bool ok=false;
    uv34::Proof a;
    try{ok=a.run(y);}catch(const Miss&){}
    return List::create(_["certified"]=ok,_["work"]=24000-a.budget);
}
