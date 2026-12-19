// A separable lower support of the raw dual. See tangent35.md.
#ifndef PRABHAKAR_TANGENT35_H
#define PRABHAKAR_TANGENT35_H
namespace j35 {
using namespace bv34;
inline B tangent(int f,int n,int d,const V& Z,const V& pin,
                 const B& a,const B& vv,const V& weights,const V* wh=nullptr,bool robust=false) {
    int D=d+1;
    if((f!=1&&f!=2)||pin.size()!=size_t(n)||weights.size()!=pin.size()||
       Z.size()!=size_t(n*D))throw Miss();
    const B one(1),N(n),p(.5*d),nh(.5*n),v=f==1?B(0):vv;
    pos(a);pos(one-v);
    if(f==2)pos(v);
    Mat G(D),I(D);
    B total;
    for(int i=0;i<n;++i){
        pos(weights[i]);total=total+weights[i];
        for(int j=0;j<D;++j){
            B y=weights[i]*Z[i*D+j];
            for(int k=0;k<=j;++k)arb_addmul(G.at(j,k),y,Z[i*D+k],pr);
        }
    }
    for(int j=0;j<D;++j)for(int k=0;k<j;++k)arb_set(G.at(k,j),G.at(j,k));
    if(!arb_mat_inv(I.m,G.m,pr))throw Miss();
    const B k=a+p,e=v*k/(a*(one-v)),m=a+v,lambda=nh/total,rate=one-lambda;
    // The constant nh collects sum lambda*b_i.
    B result=N*(p*(one+logb(B(2)*pib()))+lgb(a)-lgb(k)-logb(one-v)-k)
            +nh*(logb(G.det())-logb(total)-B(d)*logb(N)+one);
    B qm=e/(one+e),A=rate*(k+one)*e;
    for(int i=0;i<n;++i){
        B r;
        for(int j=0;j<D;++j){
            B y;
            for(int h=0;h<D;++h)arb_addmul(y,I.at(j,h),Z[i*D+h],pr);
            arb_addmul(r,y,Z[i*D+j],pr);
        }
        const B b=weights[i],h=nh*b*r,c=k-h;
        B sl=low(pin[i]*m/(k+qm));
        pos(sl);if(arb_gt(sl,one))throw Miss();
        // s=1/(1+u) belongs to [sl,1]. Constants independent of s
        // have already been collected apart from -h log(b).
        auto cost=[&](const B& s){
            B q=e*s/(one+e*s);
            return low(-c*logb(s)+h*logb(k+q)-logb(one+e*s)-q+rate*s*(k+q));
        };
        B best;
        if(f==1){
            B z=rate*k;
            if(arb_is_positive(z)&&arb_is_positive(c)){
                // The unconstrained minimizer gives a valid lower bound
                // even if it falls outside [sl,1]. Clip for sharpness.
                B s=small(one,large(sl,c/z));
                best=low(h*logb(k)+z*s-c*logb(s));
            }else{
                best=low(h*logb(k)+small(z*sl,z)+small(B(0),-c*logb(sl)));
            }
        }else{
            pos(A);
            B b1=rate*k-(one+c)*e,disc=sq33(b1)+B(4)*A*c;
            B sh=wh?small(one,high((*wh)[i]/k)):one;
            if(robust && wh){
                // w=s(k+es/(1+es)) has a unique positive inverse.
                auto inv=[&](const B& w){
                    B x=k-e*w,y=B(2)*e*(k+one);
                    B t=sqp(sq33(x)+B(2)*y*w);
                    return arb_is_positive(x)?B(2)*w/(t+x):(t-x)/y;
                };
                sl=large(sl,low(inv(pin[i]*m)));
                sh=small(sh,high(inv((*wh)[i])));
            }
            if(arb_gt(sl,sh))throw Miss();
            best=small(cost(sl),cost(sh));
            // A positive leading coefficient makes the larger root the
            // only possible strict interior minimum.
            if(!arb_is_negative(disc)){
                B rt=sqp(disc);
                B s=arb_is_positive(b1)? B(2)*c/(b1+rt) : (rt-b1)/(B(2)*A);
                if(!arb_lt(s,sl)&&!arb_gt(s,sh)){
                    s=small(sh,large(sl,s));
                    best=small(best,cost(s));
                }
            }
        }
        result=result+best-h*logb(b);
    }
    return low(result);
}
}
#endif
