// If w_i >= pin_i and Y_i are the standardized rows, the centered
// covariance C_w(Y) dominates C_pin(Y). Test a scalar lower eigenvalue
// bound directly on that small positive definite matrix.
static List covpin34(List req,int n,int d) {
    auto y=readvec(req["design"]),pin=readvec(req["pin34"]);
    IntegerVector count=req["covpin34"];
    int m=count.size(),s=0;
    if(m<1||m>n||pin.size()!=size_t(m)||y.size()!=size_t(m*d))
        stop("Covariance pin dimensions.");
    Mat G(d),L(d);
    std::vector<B> mu(d);
    B total;
    for(int i=0;i<m;++i){
        if(count[i]<1||count[i]>n)stop("Invalid covariance pin multiplicity.");
        s+=count[i];
        B w=pin[i]*B(count[i]); pos(w);
        total=total+w;
        for(int j=0;j<d;++j){
            arb_addmul(mu[j],w,y[d*i+j],pr);
            for(int k=0;k<=j;++k)
                arb_addmul(G.at(j,k),w*y[d*i+j],y[d*i+k],pr);
        }
    }
    if(s!=n)stop("Covariance pin count.");
    pos(total);
    for(int j=0;j<d;++j)for(int k=0;k<=j;++k){
        B a; arb_set(a,G.at(j,k));
        a=(a-mu[j]*mu[k]/total)/B(n);fin(a);
        arb_set(G.at(j,k),a);arb_set(G.at(k,j),a);
    }
    B low,high(4.*(d+1));
    for(int j=0;j<56;++j){
        B t=B(.5)*(low+high);
        Mat A(d); arb_mat_set(A.m,G.m);
        for(int k=0;k<d;++k)arb_sub(A.at(k,k),A.at(k,k),t,pr);
        if(arb_mat_cho(L.m,A.m,pr))low=t;
        else high=t;
        if(arb_is_positive(low.a)&&arb_lt(high-low,low/B(65536)))break;
    }
    pos(low);
    return List::create(_["bound"]=endpt(low,false));
}
// A verified reciprocal-weight bound at every minimizing geometry.
// The thin Gram matrix has at most 45 columns even for n = 1000.
// See inst/pin34.md. A failed numerical test is not an exclusion.
static List pin34(List req,int n,int d) {
    try {
        if(req.containsElementNamed("covpin34"))return covpin34(req,n,d);
        int D=d+1,H=D*(D+1)/2;
        std::vector<B> z=readvec(req["design"]), b=readvec(req["pin34"]);
        if(z.size()!=size_t(D*n) || b.size()!=size_t(n))stop("Pin dimensions.");
        const B one(1),zero(0),N(n),scale=N/B(D);
        B avg,second,largest;
        Mat G(D),L(D);
        for(int i=0;i<n;++i){
            pos(b[i]);
            avg=avg+b[i]; second=second+b[i]*b[i];
            largest=max32_radial(largest,edge(b[i],true));
            for(int j=0;j<D;++j)for(int k=0;k<=j;++k)
                arb_addmul(G.at(j,k),b[i]*z[D*i+j],z[D*i+k],pr);
        }
        for(int j=0;j<D;++j)for(int k=0;k<j;++k)
            arb_set(G.at(k,j),G.at(j,k));
        avg=avg/N;
        const B sd=sqp(second/N-avg*avg);
        if(!arb_mat_cho(L.m,G.m,pr))throw Miss();
        // With u=L^{-1}z, F has rows b_i vech_sqrt2(u_i u_i').
        // A=(n/D)FF' has row sums (n/D)b_i ||u_i||^2.
        Mat S(H),T(H);
        const B rt2=sqp(B(2));
        std::vector<B> u(D),f(H),sum(H);
        B excess;
        for(int i=0;i<n;++i){
            B h;
            for(int j=0;j<D;++j) {
                u[j]=z[D*i+j];
                for(int k=0;k<j;++k)arb_submul(u[j],L.at(j,k),u[k],pr);
                arb_div(u[j],u[j],L.at(j,j),pr);fin(u[j]);
                arb_addmul(h,u[j],u[j],pr);
            }
            excess=max32_radial(excess,edge(scale*b[i]*h-one,true));
            int r=0;
            for(int j=0;j<D;++j)for(int k=0;k<=j;++k){
                f[r]=b[i]*u[j]*u[k];
                if(k!=j)f[r]=f[r]*rt2;
                sum[r]=sum[r]+f[r];
                ++r;
            }
            for(int j=0;j<H;++j)for(int k=0;k<=j;++k)
                arb_addmul(S.at(j,k),f[j],f[k],pr);
        }
        for(int j=0;j<H;++j)for(int k=0;k<=j;++k) {
            B a;
            arb_set(a,S.at(j,k));
            a=scale*(sum[j]*sum[k]/N-a);
            arb_set(S.at(j,k),a);arb_set(S.at(k,j),a);
        }
        // Certify an upper bound r on the largest centered eigenvalue.
        // Failed trials affect only which bound is tried next.
        auto proves=[&](const B& r){
            Mat A(H);
            arb_mat_set(A.m,S.m);
            for(int j=0;j<H;++j)arb_add(A.at(j,j),A.at(j,j),r,pr);
            return arb_mat_cho(T.m,A.m,pr)!=0;
        };
        B lam(1),lo(0);
        bool have=false;
        for(int j=0;j<20;++j){
            B trial=B(.5)*(lam+lo);
            if(proves(trial)){lam=trial;have=true;}
            else lo=trial;
            if(j>=7 && have)break;
        }
        if(!have)throw Miss();
        const B e=excess, two(2),rho=(one+e)*sqp(lam*B(D));
        B M;
        // t=1/mean(s) is in [1,D]. Use exact dyadic endpoints.
        for(int j=0;j<32;++j){
            B t=one+B((j+1)*d)/B(32),c=one-(one+B(j*d)/B(32))/B(D);
            B v=sqp(t-one);
            B a=one-lam-two*e*(t-one);
            pos(a);
            B l=B(4)*e*t*avg*v+c*(avg*v+sd);
            B r=(two*e*t*t+c*t)*avg*avg;
            B sig=(l+sqp(l*l+B(4)*a*r))/(two*a);
            B R=c*largest+(one+e)*(t*avg+v*sig)+rho*sig;
            M=max32_radial(M,edge(R,true));
        }
        pos(M);
        CharacterVector bounds(n);
        for(int i=0;i<n;++i){
            B low=edge(b[i]/M,false);
            pos(low);
            // Keep the returned dyadic endpoints compact.
            arf_set_round(arb_midref(low.a),arb_midref(low.a),32,ARF_RND_FLOOR);
            bounds[i]=endpt(low,false);
        }
        return List::create(_["bound"]=bounds,_["lambda"]=endpt(lam,true),
                            _["M"]=endpt(M,true),_["excess"]=endpt(e,true));
    } catch(const Miss&) {return List::create();}
}
