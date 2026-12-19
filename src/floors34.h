// 9034. Global shape slabs without a strict-position assumption.
// The floating iterations only propose tangent anchors. Arb recomputes
// the Gram determinant, leverage coefficients and scalar minima.
static B gamma34(const B& a,const B& p) {
    return (a+p)*logb(a+p)-a*logb(a)-p+lgb(a)-lgb(a+p);
}
static B psi34(const B& a) {
    B y;
    arb_digamma(y,a,pr);
    fin(y);
    return y;
}
static B gain34(const B& b,const B& h,const B& p) {
    // inst/PRUNE.md, (3). Any positive v is allowed.
    B one(1),x=b+h,v=p*(x+p)/(b+p),M,P;
    // Positive Kummer series for M and M'. A single geometric tail
    // bounds both since each derivative term has multiplier <= 1.
    B term(1),ratio;
    for(int j=0;;++j) {
        B coeff=(b+B(j))/(x+B(j));
        M=M+term;
        P=P+term*coeff;
        if(j>=24 && j%8==0) {
            ratio=v*max32_radial(one,(b+B(j))/B(j+1))/(x+B(j));
            if(arb_lt(ratio,one)) {
                B tail=term*ratio/(one-ratio);
                if(j>=128 || arb_lt(tail,M*B(1e-18))) {
                    arb_add_error(M,tail);
                    arb_add_error(P,tail);
                    break;
                }
            }
            if(j>=128)throw Miss();
        }
        term=term*coeff*v/B(j+1);
    }
    B mu=P/M;
    B gain=p*logb(mu)+logb(M)-mu*v+lgb(b)-lgb(b+p)+lgb(x+p)-lgb(x);
    return max32_radial(B(0),min33(gamma34(b,p),gain));
}
static bool proposal34(const std::vector<double>& z,int n,int D,double a,
        std::vector<double>& w) {
    // Starting from the preceding larger shape aids continuation.
    double k=a+.5*(D-1);
    for(int step=0;step<(a<.7?192:48);++step) {
        double G[9][9]={},T=0,change=0;
        for(int i=0;i<n;++i)for(int j=0;j<D;++j) {
            double t=w[i]*z[D*i+j];
            for(int l=0;l<=j;++l)G[j][l]+=t*z[D*i+l];
        }
        for(int j=0;j<D;++j)for(int l=0;l<=j;++l) {
            double v=G[j][l];
            for(int r=0;r<l;++r)v-=G[j][r]*G[l][r];
            if(j==l){
                if(!(v>0)||!std::isfinite(v))return false;
                G[j][j]=std::sqrt(v);
            } else G[j][l]=v/G[l][l];
        }
        for(int i=0;i<n;++i) {
            double u=0,t[9];
            for(int j=0;j<D;++j) {
                double v=z[D*i+j];
                for(int l=0;l<j;++l)v-=G[j][l]*t[l];
                t[j]=v/G[j][j];
                u+=t[j]*t[j];
            }
            double x=k/(a-.5+.5*n*u);
            if(!(x>0)||!std::isfinite(x))return false;
            T+=x;
            change=std::max(change,std::abs(x-w[i])/(x+w[i]));
            w[i]=x;
        }
        for(double& x:w)x*=n/T;
        if(change<1e-9)break;
    }
    for(double x:w)if(!(x>0)||!std::isfinite(x))return false;
    return true;
}
static B anchor34(const std::vector<B>& z,const std::vector<double>& w,
        int n,int D,const B& a,const B& base){
    B halfn(.5*n),k=a+B(.5*(D-1)),s=a-B(.5);
    Mat Z(D),inv(D);
    for(int i=0;i<n;++i)for(int j=0;j<D;++j) {
        B q=B(w[i])*z[i*D+j];
        for(int l=0;l<=j;++l)arb_addmul(Z.at(j,l),q,z[i*D+l],pr);
    }
    for(int j=0;j<D;++j)for(int l=0;l<j;++l)
        arb_set(Z.at(l,j),Z.at(j,l));
    B val=base+halfn*logb(Z.det());
    if(!arb_mat_inv(inv.m,Z.m,pr))throw Miss();
    for(int i=0;i<n;++i) {
        B v(w[i]),q;
        for(int j=0;j<D;++j) {
            B t;
            for(int l=0;l<D;++l)arb_addmul(t,inv.at(j,l),z[i*D+l],pr);
            arb_addmul(q,t,z[i*D+j],pr);
        }
        B r=halfn*v*q,x=k-r;
        // An unproved positive slack invalidates this anchor only.
        pos(x);
        val=val-r*logb(v)+x-s-x*logb(x/s);
    }
    return edge(val,false);
}
static List floors34(List req,int n,int d) {
    int D=d+1;
    auto z=readvec(req["design"]),grid=readvec(req["grid"]),cuts=readvec(req["cuts"]);
    if(z.size()!=size_t(n*D)||grid.size()<2||grid.size()>256||
       cuts.empty()||cuts.size()>512)stop("Shape slab dimensions.");
    int N=static_cast<int>(grid.size())-1,J=static_cast<int>(cuts.size());
    B p(.5*d),half(.5),one(1),nn(n),det2=rational(as<std::string>(req["det2"]));
    B base=nn*p*(one+logb(B(2)*pib()))+nn*half*(logb(det2)-B(D)*logb(nn));
    std::vector<double> y(n*D),w(n,1.);
    for(int i=0;i<n*D;++i)y[i]=arf_get_d(arb_midref(z[i].a),ARF_RND_NEAR);
    std::vector<B> H(N+1);
    H[0]=rational(as<std::string>(req["H0"]));
    int accepted=0;
    for(int i=N;i>0;--i) {
        H[i]=H[0];
        double a=arf_get_d(arb_midref(grid[i].a),ARF_RND_NEAR);
        if(!proposal34(y,n,D,a,w))std::fill(w.begin(),w.end(),1.);
        try {
            H[i]=max32_radial(H[0],anchor34(z,w,n,D,grid[i],base));
            ++accepted;
        } catch(const Miss&){}
    }
    for(int i=1;i<=N;++i)H[i]=max32_radial(H[i],H[i-1]);
    auto fraction=readvec(req["mix"]);
    if(fraction.empty()||fraction.size()>256)stop("Mixture cuts.");
    int nc=static_cast<int>(fraction.size());
    CharacterVector student(N),initial(N+1);
    CharacterMatrix beta(N,J),linked(N,nc);
    for(int i=0;i<=N;++i)initial[i]=endpt(H[i],false);
    for(int i=0;i<N;++i) {
        B a=grid[i],b=grid[i+1];
        B t=half*(a+b),K=t+p+one;
        B der=logb((t+p)/t)+psi34(t)-psi34(t+p),C=gamma34(t,p);
        auto floor=[&](const B& gain,const B& slope) {
            B change=nn*half*(b-a)*slope;
            return endpt(nn*gain+min33(H[i]-change,H[i+1]+change),false);
        };
        student[i]=floor(C,der);
        for(int j=0;j<nc;++j) {
            B v=fraction[j],z=v*p/(t*K);
            B gain=C+p*logb(one+v/t)-K*logb(one+z);
            B slope=der-p*v/(t*(t+v))-logb(one+z)+z*(K/t+one)/(one+z);
            linked(i,j)=floor(gain,slope);
        }
        for(int j=0;j<J;++j) {
            B gain;
            try {gain=gain34(b,cuts[j],p);}catch(const Miss&){}
            beta(i,j)=endpt(H[i]+nn*gain,false);
        }
    }
    return List::create(_["student"]=student,_["linked"]=linked,
        _["beta"]=beta,_["envelope"]=initial,_["accepted"]=accepted);
}
