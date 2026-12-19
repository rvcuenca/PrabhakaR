// Cauchy-Binet reduction for d+2 occupied sites. See inst/packet37.md.
// Included in pn32 after physical36.h.
extern "C" int pn_probes37(int,int,arb_srcptr,arb_srcptr,arb_srcptr,int,const double*,double*) noexcept;
namespace packet37 {
using namespace bv34;
using DV=std::vector<double>;
static double down(const B& v){
    B z=low(v);
    double t=arf_get_d(arb_midref(z.a),ARF_RND_FLOOR);
    if(!(std::abs(t)<1.e4))throw Miss();
    return t;
}
// Each row has a tilted-at-zero normalization H. For u in mean-one
// coordinates use h_scaled(H u)=h_original(u)+p log H.
static B profile(int n,int d,const IntegerVector& count,const V& c,const B& cap,
                 const V& shape,int family,bool fine){
    const int m=d+2;
    const B a=shape.at(0),p(.5*d),k=a+p,one(1),nh(.5*n);
    B H(1),delta=shape.at(1),alpha=shape.at(2);
    if(family>=3){
        B b=a*alpha+delta,x=b+p*alpha;
        H=(k/a)*expb(lgb(x)-lgb(x+alpha)+lgb(b+alpha)-lgb(b));
    }else{
        B v=family==2?delta:B();
        H=(k+v*k/(a+v*p))/(a+v);
    }
    const double scale=down(k/H);
    const double Y=Fit::directed(cap,true);
    if(!(Y>1 && Y<=1.e30 && scale>0))throw Miss();
    const double step=fine?.035:.08;
    DV u{0.0};
    for(double t=step;t<std::log(Y)+1.;t+=step){
        double v=scale*std::expm1(t);
        if(!(v>u.back()&&v<=1.e35)||u.size()>2048)throw Miss();
        u.push_back(v);
    }
    int K=int(u.size());
    DV h(K);
    if(family==4){
        if(pn_probes37(d,int(pr),a,delta,alpha,K,u.data(),h.data()))throw Miss();
    }else if(family==3){
        B b=a+delta,x=k+delta,mean=a/b;
        B base=lgb(a)-lgb(b)+lgb(x)-lgb(k)+p*logb(mean);
        for(int j=0;j<K;++j)h[j]=down(base-logb(bv34::M(k,x,B(u[j])/mean)));
    }else{
        B v=family==2?delta:B(),mean=a+v;
        B base=lgb(a)-lgb(k)+p*logb(mean);
        for(int j=0;j<K;++j){
            B t=one+B(u[j])/mean;
            h[j]=down(base+k*logb(t)-logb(one-v+v*k/(a*t)));
        }
    }
    // Suggested support crossings. All intervals below use their actual
    // represented endpoints and one common probe per closed interval.
    DV y{1.};std::vector<int> probe;
    double g=down(H);
    for(double t:h)if(!(std::abs(t)<1.e4))throw Miss();
    for(int j=1;j<K;++j){
        if(h[j]<=h[j-1])continue;
        double v=g*(u[j]-u[j-1])/(h[j]-h[j-1]);
        if(v>=Y){probe.push_back(j-1);y.push_back(Y);break;}
        if(v>y.back()){probe.push_back(j-1);y.push_back(v);}
    }
    if(y.back()<Y){y.push_back(Y);probe.push_back(K-1);}
    K=int(y.size());
    V L(K),pen(K),logs(K);
    const B shift=p*logb(H);
    for(int j=0;j<K;++j){
        B r(y[j]);
        logs[j]=-nh*logb(r);
        auto loss=[&](int i){return low(B(h[i])+shift-H*B(u[i])/r);};
        L[j]=loss(probe[j?j-1:0]);
        if(j>0&&j+1<K)L[j]=small(L[j],loss(probe[j]));
        if(j>0){
            B e=high(nh*sq33((r-B(y[j-1]))/B(y[j-1]))/B(8));
            pen[j]=e;pen[j-1]=large(pen[j-1],e);
        }
    }
    // Outer bins cover every possible sum c_i*y_i. Lower chord in each
    // bin. Try multiple supports of -log(mean(s)), taking the best.
    DV lowline,slopes;
    for(double l=1.;l<Y;){
        double r=std::min(Y,l*(l<1.1?1.025:(fine?1.06:1.15)));
        if(!(r>l)||lowline.size()>1400)throw Miss();
        B slope=nh*logb(B(r)/B(l))/(B(r)-B(l));
        lowline.push_back(down(nh*logb(B(l))-slope*B(l)));
        double b=down(slope);
        if(!(b>=0.&&b<=8.))throw Miss();
        slopes.push_back(b);l=r;
    }
    DV coef(m),A(K),S(K);
    for(int i=0;i<m;++i){
        coef[i]=down(c[i]);if(coef[i]<0||coef[i]>1.)throw Miss();
    }
    DV loss(K);
    for(int j=0;j<K;++j){
        A[j]=down(logs[j]-pen[j]);
        S[j]=Fit::directed(one/B(y[j]),true);
        if(S[j]>2.)throw Miss();
        loss[j]=down(L[j]);
    }
    int rows=int(slopes.size());
    DV best(rows,-1.e20),base(K);
    double last=std::max(1.,down(k/a));
    int trials=fine?18:10;
    for(int it=0;it<=trials;++it){
        double b=std::pow(last,double(it)/trials);
        if(!(b>=1.&&b<=10.))throw Miss();
        double offset=down(nh*(one+logb(B(b))));
        DV value(rows);
        for(int j=0;j<rows;++j)value[j]=lowline[j]+offset;
        for(int i=0;i<m;++i){
            for(int z=0;z<K;++z)base[z]=A[z]+count[i]*(loss[z]-.5*b*S[z]);
            for(int j=0;j<rows;++j){
                double c0=coef[i]*slopes[j],v=1.e20;
                for(int z=0;z<K;++z){
                    double score=base[z]+c0*y[z];
                    if(score<v)v=score;
                }
                value[j]+=v;
            }
        }
        for(int j=0;j<rows;++j)best[j]=std::max(best[j],value[j]);
    }
    // The small dot-product error budget is justified in packet37.md.
    return low(B(*std::min_element(best.begin(),best.end()))-B(1.e-6));
}
static List run(List req,int n,int d){
    try{
        if(!std::numeric_limits<double>::is_iec559||FLT_EVAL_METHOD!=0||
           std::fegetround()!=FE_TONEAREST||n>16||pr<128||pr>1024)throw Miss();
        volatile double tiny=std::numeric_limits<double>::min(),sub=tiny*.5;
        if(!(sub>0&&sub*2==tiny))throw Miss();
        IntegerVector count=req["count"];
        V c=readvec(req["mass"]);
        B cap=rational(as<std::string>(req["cap"]));
        V theta=readvec(req["point"]);
        int f=as<int>(req["family"]);
        if(theta.size()!=3||f<1||f>4||count.size()!=d+2||c.size()!=size_t(d+2))throw Miss();
        int total=0;
        for(int t:count){if(t<1||t>n)throw Miss();total+=t;}
        if(total!=n)throw Miss();
        B lb=profile(n,d,count,c,cap,theta,f,as<bool>(req["fine"]));
        return List::create(_["margin"]=endpt(lb,false));
    }catch(const Miss&){return List::create();}
}
}
