// Direct chords in the physical coordinates of the bounded ordinary law.
// Included inside pn32. See inst/physical36.md.
#ifndef PN_PHYSICAL36_H
#define PN_PHYSICAL36_H
extern "C" void* pn_open36(double*,int,int,int,const double*) noexcept;
extern "C" void* pn_open37(double*,int,int,int,const double*) noexcept;
extern "C" void pn_vx_close(void*) noexcept;
extern "C" int pn_price38(void*,arb_srcptr,arb_srcptr,arb_srcptr,double*,double*,double*) noexcept;
extern "C" int pn_price36(void*,arb_srcptr,arb_srcptr,arb_srcptr,double*,double*,double*) noexcept;
namespace phys36 {
using namespace bv34;
using bb34::tri;
struct Context {
    void *v=nullptr;
    ~Context(){if(v)pn_vx_close(v);}
    Context()=default;
    Context(const Context&)=delete;
};
static B quartic(int d,const B& a){
    static constexpr int table[8][10]={
        {7,15,23,29,34,40,46,48,48,49},
        {11,22,34,45,52,60,67,75,77,78},
        {16,29,46,62,73,83,92,102,109,111},
        {22,38,59,80,97,109,120,132,143,147},
        {29,47,72,99,123,138,151,165,178,191},
        {38,58,86,118,148,170,185,201,216,238},
        {50,69,101,138,175,204,222,240,257,287},
        {66,82,118,159,202,239,262,282,301,345}
    };
    int j=0;
    while(j<9&&!arb_le(a,B(.5*(j+1))))++j;
    return B(table[d-1][j]);
}
// Optional reciprocal bound on a physical delta side, R >= 1.
// At fixed alpha take R=dl/alpha, S=dh/alpha in inverse36.md, so
// 1/(alpha*R)=1/dl. The maximum width occurs at the clipped critical point.
static B inverse_delta(int d,const B& a,const B& dl,const B& dh,
                       const B& al,const B& ah){
    B p(.5*d),one(1),k=p+a,C=p+B(.25),U=large(p*p,a*a),M=large(C,U);
    B K=a*U+C*k;
    for(double shift:{0.,-.125,-.25,.125}){
        B q=p+B(shift),T=B(3)*p+one-k-B(2)*q;
        if(arb_is_positive(T)){
            B b=large(B(),B(3)*p*p+B(3)*p+one-q*q-B(2)*(k+one)*q);
            B alt=k*q*q-p*p*p+b*b/(B(4)*T);
            if(arb_is_positive(alt))K=small(K,alt);
        }
    }
    // First nine bounds use the ordinary-angle.md quartic witnesses.
    B N=quartic(d,a),t=ah/dl,z=one+a*t;
    B b=ah*z/B(2)+t*small(one,B(.5)+one/(B(4)*dl));
    B hp=small(z,z/B(2)+(z+B(2))/(B(6)*dl));
    B curvature=(M*M+N)*b*b+U*hp+K*z*(ah*z/B(3)+t);
    B g=small(ah,large(al,sqp(dl*dh)/a));
    B width=g*(dh-dl)/((a*g+dl)*(a*g+dh));
    return high(curvature*width*width);
}
// Bound D^2 and -D^4, and the positive shift operator for one component.
// i=0,1 denotes the first remaining denominator pole. The exponent of
// the numerator gamma factor after splitting is either a or a+1.
static B major(int d,const B& a,int i,int added,const B& dl,const B& dh,
               const B& ah,bool alpha) {
    B p(.5*d),one(1),j(i),m=a+B(added),k=m+p;
    B first=dl+j-B(added)*ah; pos(first);
    B t=first/ah, u=small(one,t);
    // Regular beta tail or the positive series for the singular endpoint.
    B M=large(p*p,p+B(.25));
    if(arb_ge(t,one))M=large(M,m*m);
    else M=large(M,p*p+(k/u)*large(B(),(k+one)/u-B(2)*p-one));
    // Universal quartic bound from ordinary-angle.md.
    static constexpr int neg[]={49,78,111,147,191,238,287,345};
    B N=arb_ge(t,one)?quartic(d,m):B(neg[d-1]);
    // z_j R_j g/g <= ratio, lambda_j/z_j <= fraction.
    B ratio=(dl+j)/first;
    if(!arb_ge(t,one))ratio=large(ratio,one/first);
    B fraction=alpha?one:dh/(dh+j);
    B v=high(ratio*fraction);
    B B0=high(v*ah*ah*tri(dl+j+ah*a));
    B B1=high((one+v)*B0);
    return high((M*M+N)*B0*B0+M*B1);
}
static B shapeH(int d,const B& a,const B& dl,const B& dh,
                const B& al,const B& ah,bool alpha) {
    B plain=major(d,a,0,0,dl,dh,ah,alpha);
    B split=large(major(d,a,1,0,dl,dh,ah,alpha),
                  major(d,a,1,1,dl,dh,ah,alpha));
    B vl=al*a/(al*a+dh),vh=ah*a/(ah*a+dl);
    B penalty(.25);
    if(arb_gt(vl,B(.5)))penalty=high(vl*(B(1)-vl));
    if(arb_lt(vh,B(.5)))penalty=high(vh*(B(1)-vh));
    return high(small(plain,split+penalty));
}
static B score(const B& L,const B& H,const B& scale){
    if(arb_is_exact(L)&&arb_equal(L,H))return B();
    return high(large(B(),scale)*sq33(logb(H/L)));
}
static B da(const B& a,const B& p,const B& alpha,const B& delta) {
    B b=alpha*a+delta;
    return high(large(B(),tri(a)-tri(a+p)-alpha*alpha*(tri(b)-tri(b+alpha*p))));
}
// log E[X^{-p}] under the p-power tilt, with X scaled to mean one.
static B origin(const B& a,const B& delta,const B& alpha,const B& p){
    B k=a+p,b=a*alpha+delta,y=b+p*alpha;
    return p*(logb(k)+lgb(y)-lgb(y+alpha))+lgb(a)-lgb(k)+lgb(y)-lgb(b);
}
static B transport(const B& a,const B& x,const B& t,
                   const B& b,const B& y,const B& u,const B& p,const B& N){
    return high(large(B(),N*(origin(a,x,t,p)-origin(b,y,u,p))));
}
#include "strong36.h"
// Exact tensor endpoint order 4*i_a+2*i_delta+i_alpha. Minimize
// each one-dimensional chord over its own fraction before continuing.
static List combine(int n,int d,const V& L,const V& H,const V& W) {
    if(L.size()!=3||H.size()!=3||W.size()!=8)throw Miss();
    B N(n),p(.5*d),one(1),A[2],cost[3],fee[3];
    Strong36 sharp(L,H,p);
    for(int i=0;i<2;++i){
        B a=i?H[0]:L[0],D[2];
        for(int j=0;j<2;++j){
            B delta=j?H[1]:L[1];
            B s=score(L[2],H[2],N*shapeH(d,a,delta,delta,L[2],H[2],true));
            int k=4*i+2*j;
            Line x=line(W[k],W[k+1],s);
            if(!arb_is_one(H[2])){
                B cap=high(small(transport(a,delta,L[2],a,delta,H[2],p,N),sharp.fee(k,k+1,N)));
                x.lb=low(large(x.lb,W[k]-cap));
                x.cost=high(large(B(),small(W[k],W[k+1])-x.lb));
            }
            D[j]=x.lb;
            cost[2]=large(cost[2],x.cost);
            fee[2]=large(fee[2],s);
        }
        B s=score(L[1],H[1],N*shapeH(d,a,L[1],H[1],L[2],H[2],false));
        // The raw integral in axis31.md in physical delta: the
        // additional alpha term cancels in the second trigamma.
        B r=L[1]/H[2];
        // Use the uniform r-coordinate ceiling at alpha_min
        // and the smallest possible r, paying 1/alpha_min^2.
        B h=high(large(B(),tri(r)/(L[2]*L[2])-tri(L[2]*(r+a))));
        B raw=arb_is_exact(L[1])&&arb_equal(L[1],H[1])?B():high(N*h*sq33(H[1]-L[1]));
        s=high(small(s,raw));
        if(arb_ge(L[1],H[2]))
            s=high(small(s,N*inverse_delta(d,a,L[1],H[1],L[2],H[2])));
        if(arb_is_one(L[2])&&arb_is_one(H[2])&&arb_le(H[1],one)){
            // Beta log-delta chord, identical to betavertex34.h.
            B k=a+p,x=a+L[1];
            B alt=N*H[1]*(psi(x+p)-psi(x)+one/k)*sq33(logb(H[1]/L[1]));
            s=high(small(s,alt));
        }
        if(arb_gt(L[1],one)){
            // Scale precision to W*(delta*Z)^alpha and hold W fixed.
            // The reciprocal-delta chord is uniform on the alpha side.
            // See latent36.md for the conditional moment argument.
            B x=one/L[1],lo=a*L[2],hi=a*H[2],t=large(B(),one-lo);
            B rate=one-t*x/B(2);
            B D=large(sq33(t),(hi-one)*hi)*hi*(hi+one)/(B(4)*sq33(rate));
            B m=large(one,(a+p)*H[2]),A=one+H[2]*(m-one)/B(4);
            B q=(one+B(3)*L[2])*(one-x)/B(4);
            B C=B(4)*m*(m+one)*sq33(A)*A/(B(3)*sq33(q*(m+B(2))));
            B alt=N*(D+C)*sq33(x-one/H[1]);
            s=high(small(s,alt));
        }
        // A scatter-trace log-delta chord, valid also on the beta face.
        // See latent-log36.md for the interior curvature argument.
        {
            B v=large(L[1]/(L[1]+H[2]*a),
                       small(B(.5),H[1]/(H[1]+L[2]*a)));
            B D=arb_ge(L[2]*a,one)?B():v*(one-v);
            B J=large(B(),H[2]*(a+p)-one);
            B M=one+J*H[1]/(H[1]+B(.5));
            B C=J/B(2)+p*sq33(H[2])/B(4);
            s=high(small(s,score(L[1],H[1],N*(D+C*M/(C+M)))));
        }
        Line y=line(D[0],D[1],s);
        // Maximal dispersion on this whole face is the high-delta,
        // low-alpha vertex. This also covers a wide alpha interval.
        B cap=high(small(transport(a,H[1],L[2],a,L[1],H[2],p,N),sharp.fee(4*i+2,4*i+1,N)));
        y.lb=low(large(y.lb,W[4*i+2]-cap));
        y.cost=high(large(B(),small(D[0],D[1])-y.lb));
        A[i]=y.lb;cost[1]=large(cost[1],y.cost);fee[1]=large(fee[1],s);
    }
    B s=arb_is_exact(L[0])&&arb_equal(L[0],H[0])?B():high(N*da(L[0],p,L[2],H[1])*sq33(H[0]-L[0]));
    Line top=line(A[0],A[1],s);
    B cap=high(small(transport(L[0],H[1],L[2],H[0],L[1],H[2],p,N),sharp.fee(2,5,N)));
    top.lb=low(large(top.lb,W[2]-cap));
    cost[0]=top.cost;fee[0]=s;
    int axis=0;
    for(int i=1;i<3;++i)if(arb_gt(cost[i],cost[axis]))axis=i;
    if(!arb_is_positive(cost[axis]))
        for(int i=1;i<3;++i)if(arb_gt(fee[i],fee[axis]))axis=i;
    CharacterVector c(3),f(3);
    for(int j=0;j<3;++j){c[j]=endpt(cost[j],true);f[j]=endpt(fee[j]/B(8),true);}
    return List::create(_["lb"]=endpt(top.lb,false),_["axis"]=axis+1,
                        _["cost"]=c,_["fee"]=f);
}
// The Student support at the same a differs from the ordinary law
// by the denominator log-gamma. The charge is largest at delta_lo,
// alpha_hi. Every input anchor comes from the concave envelope in floors34.
static List anchor36(List req,int n,int d){
    V L=readvec(req["lo"]),H=readvec(req["hi"]),W=readvec(req["anchor"]);
    if(L.size()!=3||H.size()!=3||W.size()!=2)throw Miss();
    B N(n),p(.5*d),support[2];
    for(int i=0;i<2;++i){
        B a=i?H[0]:L[0],al=H[2],de=L[1],x=al*a+de;
        B coef[Strong36::order+1];
        Strong36::coefficients(coef,a+p,de/al,p);
        B cost=lgb(x);
        for(int j=0;j<=Strong36::order;++j)
            cost=cost-coef[j]*lgb(x+al*(p+B(j)));
        support[i]=low(W[i]+N*(gamma34(a,p)-large(B(),cost)));
    }
    B s=high(N*da(L[0],p,L[2],H[1])*sq33(H[0]-L[0]));
    Line t=line(support[0],support[1],s);
    return List::create(_["lb"]=endpt(t.lb,false));
}
static List run(List req,int n,int d) {
    try{
        if(req.containsElementNamed("anchor"))return anchor36(req,n,d);
        if(req.containsElementNamed("single")){
            V L=readvec(req["lo"]),H=readvec(req["hi"]),W=readvec(req["single"]);
            if(L.size()!=3||H.size()!=3||W.size()!=1)throw Miss();
            B p(.5*d),N(n);
            Strong36 sharp(L,H,p);
            B cap=high(small(transport(L[0],H[1],L[2],H[0],L[1],H[2],p,N),sharp.fee(2,5,N)));
            return List::create(_["lb"]=endpt(W[0]-cap,false));
        }
        if(req.containsElementNamed("bounds"))
            return combine(n,d,readvec(req["lo"]),readvec(req["hi"]),readvec(req["bounds"]));
        if(n<=d+1||pr<128||pr>1024)throw Miss();
        NumericMatrix X=req["X"];auto pin=readvec(req["pin"]);
        if(X.nrow()!=n||X.ncol()!=d||pin.size()!=size_t(n))throw Miss();
        std::vector<double> a(n*d),l(n),h(n),fl(n);
        for(int i=0;i<n;++i){
            for(int j=0;j<d;++j)a[d*i+j]=X(i,j);
            fl[i]=Fit::directed(pin[i],false);
        }
        Context ctx;
        ctx.v=req.containsElementNamed("recover37") ?
            pn_open37(a.data(),n,d,pr,fl.data()) : pn_open36(a.data(),n,d,pr,fl.data());
        if(!ctx.v)throw Miss();
        List points=req["points"],values(points.size());
        for(int j=0;j<points.size();++j){
            auto b=readvec(points[j]);
            if(b.size()!=3)throw Miss();
            double out[12]={};
            bool strong=req.containsElementNamed("stationary38");
            if((strong?pn_price38:pn_price36)(ctx.v,b[0],b[1],b[2],out,l.data(),h.data())!=0)continue;
            if(!std::isfinite(out[0])||!std::isfinite(out[1])||out[0]>out[1])throw Miss();
            CharacterVector weights(n);
            for(int i=0;i<n;++i){
                // A valid operational pair need not span fewer than pr bits.
                // Refuse a rounded average to preserve the exact witness.
                B w=(B(l[i])+B(h[i]))*B(.5);pos(w);
                if(!arb_is_exact(w))throw Miss();
                weights[i]=endpt(w,false);
            }
            List record=List::create(_["lb"]=endpt(B(out[0]),false),_["ub"]=endpt(B(out[1]),true),
                          _["weights"]=weights,_["iterations"]=out[2],_["rho"]=out[3]);
            if(strong)record["cover"]=NumericVector::create(_["boxes"]=out[5],_["empty"]=out[6],
                _["leaves"]=out[7],_["sweeps"]=out[8],_["initial_rho"]=out[9],
                _["coupled"]=out[10],_["capped"]=out[11]);
            values[j]=record;
        }
        return values;
    }catch(const Miss&){return List::create();}
}
}
#endif
