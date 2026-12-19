// Shape-independent projection and an inverse metric for geometry boxes.
// A numerical miss preserves the original intervals. See project35.md.
namespace proj35 {
using namespace bv34;
// Given lo<=s<=1, sum s>=mass, bound the weighted mean of a column.
// Each trial threshold works independently, including a rounded proposal.
static B cap(const V& Y, int d,int j,int sign,const IntegerVector& count,
             const V& lo,const B& mass) {
    const int m=lo.size();
    V x(m);
    std::vector<int> ord(m);
    B z,r;
    for(int i=0;i<m;++i){
        x[i]=B(sign)*Y[d*i+j];ord[i]=i;
        z=z+B(count[i])*lo[i];
        r=r+B(count[i])*lo[i]*x[i];
    }
    std::sort(ord.begin(),ord.end(),[&](int i,int k){
        return arf_cmp(arb_midref(x[i].a),arb_midref(x[k].a))>0;
    });
    B threshold;
    for(int i:ord){
        threshold=point(x[i]);
        if(arb_ge(z,mass)&&arb_ge(r,z*threshold)){
            threshold=point(r/z);break;
        }
        B gain=B(count[i])*(B(1)-lo[i]);
        if(arb_lt(z,mass)&&arb_ge(z+gain,mass)&&
            arb_le(r,z*threshold))break;
        z=z+gain;r=r+gain*x[i];
    }
    B bound;
    for(int i=0;i<m;++i){
        B t=x[i]-threshold;
        bound=bound+B(count[i])*large(t,t*lo[i]);
    }
    return high(threshold+large(B(),bound)/mass);
}
static void gram(const V& Y,const IntegerVector& count,const V& weights,
                 int d,Mat& G){
    arb_mat_zero(G.m);
    for(size_t i=0;i<weights.size();++i){
        B weight=weights[i]*B(count[i]);
        for(int j=0;j<=d;++j){
            B t=(j==d?weight:weight*Y[d*i+j]);
            for(int k=0;k<=j;++k)
                arb_addmul(G.at(j,k),t,k==d?B(1):Y[d*i+k],pr);
        }
    }
    for(int j=0;j<=d;++j)for(int k=0;k<j;++k)
        arb_set(G.at(k,j),G.at(j,k));
}
static void covariance(Mat& G,int n,int d,Mat& C){
    B total;arb_set(total,G.at(d,d));pos(total);
    for(int j=0;j<d;++j)for(int k=0;k<=j;++k){
        B y,t,z;
        arb_set(y,G.at(d,j));arb_set(t,G.at(d,k));arb_set(z,G.at(j,k));
        z=(z-y*t/total)/B(n);
        fin(z);arb_set(C.at(j,k),z);arb_set(C.at(k,j),z);
    }
}
static std::string compact(const B& v,bool up) {
    B r=edge(v,up);
    arf_set_round(arb_midref(r.a),arb_midref(r.a),48,
                  up?ARF_RND_CEIL:ARF_RND_FLOOR);
    return endpt(r,up);
}
// Exact width comparisons and charge tests in a single call. A missing
// bound can still be handled by the R implementation of the same rule.
struct Rational {
    fmpq_t x;
    Rational(){fmpq_init(x);}
    ~Rational(){fmpq_clear(x);}
    Rational(const Rational&)=delete;
    Rational& operator=(const Rational&)=delete;
    void set(const std::string& s){
        if(fmpq_set_str(x,s.c_str(),10)!=0||fmpz_is_zero(fmpq_denref(x)))throw Miss();
        fmpq_canonicalise(x);
    }
    std::string str()const {
        char *s=fmpq_get_str(NULL,10,x);
        std::string v(s);flint_free(s);return v;
    }
};
static List gate(List req,int n,int d){
    CharacterVector lo=req["lo"],hi=req["hi"];
    const int m=lo.size(),D=d+1;
    const bool group=as<bool>(req["chart33"]);
    if(m<1||m!=hi.size()||(group?m>n:m!=d*(d+3)/2))throw Miss();
    Rational eps,lambda,a,b,y,r,unit,best,weighted,plain,cost,trial;
    eps.set(as<std::string>(req["target"]));
    if(fmpq_sgn(eps.x)<=0)throw Miss();
    fmpq_div_2exp(eps.x,eps.x,2);
    bool scalar=group||Rf_isNull(req["metric"]);
    CharacterVector coef;
    if(!group){
        lambda.set(as<std::string>(req["lambda"]));
        if(fmpq_sgn(lambda.x)<=0)throw Miss();
        if(!scalar){
            coef=as<CharacterVector>(req["metric"]);
            if(coef.size()!=m)throw Miss();
        }
    }
    int axis=0,diagonal=d,row=1;
    for(int i=0;i<m;++i){
        a.set(as<std::string>(lo[i]));b.set(as<std::string>(hi[i]));
        fmpq_sub(y.x,b.x,a.x);
        if(fmpq_sgn(y.x)<0)throw Miss();
        if(group){
            if(fmpq_sgn(a.x)<=0)throw Miss();
            fmpq_add(r.x,a.x,b.x);
            fmpq_div(r.x,y.x,r.x);
        } else {
            fmpq_mul(y.x,y.x,y.x);
            if(i<d)fmpq_mul_ui(r.x,y.x,D);
            else fmpq_set(r.x,y.x);
            fmpq_add(plain.x,plain.x,r.x);
            if(scalar){
                if(i==diagonal){fmpq_mul_ui(r.x,r.x,2);diagonal+=(++row);}
            }else{
                unit.set(as<std::string>(coef[i]));
                if(fmpq_sgn(unit.x)<=0)throw Miss();
                fmpq_mul(r.x,y.x,unit.x);
            }
            fmpq_add(weighted.x,weighted.x,r.x);
        }
        if(fmpq_cmp(r.x,best.x)>0){fmpq_set(best.x,r.x);axis=i;}
    }
    bool have=false;
    auto use=[&](){
        if(!have||fmpq_cmp(trial.x,cost.x)<0)fmpq_set(cost.x,trial.x);
        have=true;
    };
    auto enough=[&](){return have&&fmpq_cmp(cost.x,eps.x)<=0;};
    if(group){
        fmpq_mul(y.x,best.x,best.x);fmpq_mul_ui(y.x,y.x,n*D);
        fmpq_one(a.x);fmpq_sub(b.x,a.x,best.x);
        if(fmpq_sgn(b.x)<=0)throw Miss();
        fmpq_div(trial.x,y.x,b.x);fmpq_div_2exp(trial.x,trial.x,2);use();
    } else {
        if(scalar){
            fmpq_div(weighted.x,weighted.x,lambda.x);
            fmpq_div_2exp(weighted.x,weighted.x,1);
        }
        // weighted=4T. The test is 512T<=1 and charge=256nT/225.
        fmpq_mul_ui(a.x,weighted.x,128);
        if(fmpq_cmp_ui(a.x,1)<=0){
            fmpq_set_ui(a.x,64*n,225);
            fmpq_mul(trial.x,weighted.x,a.x);use();
        }
        if(!enough()&&fmpq_cmp(plain.x,lambda.x)<=0){
            fmpq_mul_ui(a.x,plain.x,n);fmpq_div(trial.x,a.x,lambda.x);use();
        }
        if(!enough()){
            List old=regret34(req,n,d);
            if(old.containsElementNamed("value")){
                trial.set(as<std::string>(old["value"]));use();
            }
        }
    }
    CharacterVector output=CharacterVector::create(NA_STRING);
    if(have)output[0]=cost.str();
    return List::create(_["fixed"]=enough(),_["axis"]=axis+1,_["cost"]=output);
}
static List project(List req,int n,int d){
    if(req.containsElementNamed("gate35"))return gate(req,n,d);
    auto Y=readvec(req["design"]),pin=readvec(req["pin"]),var=readvec(req["variance"]);
    IntegerVector count=req["count"];
    const int m=count.size(),D=d+1;
    if(m<1||m>n||pin.size()!=size_t(m)||var.size()!=size_t(d)||
       Y.size()!=size_t(m*d))throw Miss();
    int N=0;for(int x:count){if(x<1||x>n)throw Miss();N+=x;}
    if(N!=n)throw Miss();
    const bool normalized=as<bool>(req["normalized"]);
    B a=rational(as<std::string>(req["a"])),k=a+B(.5*d),top=k/a;
    pos(a);pos(top);
    Mat G(D),inv(D),C(d),R(d),S(d);
    V l(m),w(m);
    for(int i=0;i<m;++i){
        l[i]=normalized?low(pin[i]):low(pin[i]/top);
        pos(l[i]);if(arb_gt(l[i],B(1)))throw Miss();
    }
    // Apply the stationary lower map only when a>1/2. At the lower
    // endpoint a well-balanced frame can be more useful than sweeps.
    if(arb_gt(a,B(.5))){
        for(int step=0;step<12;++step){
            gram(Y,count,l,d,G);
            if(!arb_mat_inv(inv.m,G.m,pr))throw Miss();
            B biggest;
            for(int i=0;i<m;++i){
                B sum;
                for(int j=0;j<=d;++j){
                    B s;arb_set(s,inv.at(j,d));
                    for(int t=0;t<d;++t)arb_addmul(s,inv.at(j,t),Y[d*i+t],pr);
                    arb_addmul(sum,s,j==d?B(1):Y[d*i+j],pr);
                }
                B u=large(B(),high(B(.5*n)*sum-B(.5)));
                B newl=low(k/(k+u));pos(newl);
                if(arb_gt(newl,l[i])){
                    biggest=large(biggest,high(newl-l[i]));l[i]=newl;
                }
            }
            if(arb_lt(biggest,B(.001)))break;
        }
    }
    for(int i=0;i<m;++i)w[i]=low(large(l[i],pin[i]));
    gram(Y,count,w,d,G);covariance(G,n,d,C);
    if(!arb_mat_inv(R.m,C.m,pr))throw Miss();
    // Bound the inverse metric column by column using only the trailing
    // coordinate block. A diagonal entry gets its own log-term weight.
    const int q=d*(d+3)/2;
    CharacterVector lo(q),hi(q),metric(q),weight(m);
    for(int i=0;i<m;++i)weight[i]=compact(w[i],false);
    B mass=B(n)*a/k;
    for(int i=0;i<d;++i) {
        pos(var[i]);
        lo[i]=compact(-cap(Y,d,i,-1,count,l,mass),false);
        hi[i]=compact(cap(Y,d,i,1,count,l,mass),true);
        B rowsum;
        for(int j=d-1;j>=0;--j){
            B x;arb_set(x,R.at(i,j));rowsum=rowsum+ab(x);
            if(j<=i){
                int ix=d+i*(i+1)/2+j;
                metric[ix]=compact(B(.5)*(j==i?rowsum+x:rowsum),true);
            }
        }
        metric[i]=compact(B(.5)*top*rowsum,true);
    }
    gram(Y,count,l,d,G);covariance(G,n,d,S);
    // Normalize to unit marginal variances, then Schur-complement one
    // column at a time. Use a two-dimensional lower eigenvalue test.
    for(int i=0;i<d;++i)for(int j=0;j<=i;++j){
        B x;arb_set(x,S.at(i,j));x=x/sqp(var[i]*var[j]);fin(x);
        arb_set(S.at(i,j),x);arb_set(S.at(j,i),x);
    }
    for(int j=0;j<d;++j){
        B x;arb_set(x,S.at(j,j));pos(x);
        int ix=d+j*(j+1)/2+j;
        lo[ix]=compact(sqp(var[j]*x),false);
        hi[ix]=compact(sqp(var[j]*top),true);
        for(int i=j+1;i<d;++i){
            B y,z;
            arb_set(y,S.at(i,j));arb_set(z,S.at(i,i));
            B c=lower0(B(.5)*(x+z-sqp(sq33(x-z)+B(4)*sq33(y))));
            B bound=sqp(top*var[i])*large(B(),B(1)-sqp(c));
            int off=d+i*(i+1)/2+j;
            lo[off]=compact(-bound,false);hi[off]=compact(bound,true);
        }
        for(int i=j+1;i<d;++i)for(int t=j+1;t<=i;++t){
            B u,v;arb_set(u,S.at(i,j));arb_set(v,S.at(t,j));
            arb_submul(S.at(i,t),u,v/x,pr);
            arb_set(S.at(t,i),S.at(i,t));
        }
    }
    return List::create(_["lo"]=lo,_["hi"]=hi,_["metric"]=metric,_["weight"]=weight);
}
}
static List project35(List req,int n,int d){
    try { return proj35::project(req,n,d); }
    catch(const Miss&){ return List::create(); }
}
