// Independent of radial quadrature. A box need only retain one clipped
// dual minimizer. At its fitted geometry a Gaussian comparison has no
// first-order term, including in the critical case. See inst/completion.md.
static List regret34(List req,int n,int d) {
    auto l=readvec(req["lo"]),h=readvec(req["hi"]);
    const bool group=as<bool>(req["chart33"]);
    const int m=l.size(),D=d+1;
    if(h.size()!=l.size()||m<=0||(!group&&m!=d*(d+3)/2))
        stop("Regret dimensions.");
    const B one(1),half(.5),two(2);
    B score,charge;
    int split=0;
    auto choose=[&](int j,const B& v){
        B t=edge(v,true);
        if(arb_gt(t,score)){score=t;split=j;}
    };
    try {
        if(group) {
            for(int i=0;i<m;++i) {
                pos(l[i]);
                choose(i,(h[i]-l[i])/(l[i]+h[i]));
            }
            pos(one-score);
            // -rho-log(1-rho) <= rho^2 / (2(1-rho)).
            charge=B(.25*n*D)*score*score/(one-score);
        } else {
            // Forward substitution bounds |L0^{-1} Delta| entrywise.
            // The final column represents sqrt(D) times the location.
            std::vector<B> Y(d*(d+1));
            B trace,corr;
            for(int i=0;i<d;++i) {
                const int off=d+i*(i+1)/2,id=off+i;
                B diag=half*(h[id]+l[id]);pos(diag);pos(l[id]);
                B r=half*(h[id]-l[id])/diag;
                corr=corr+sq33(r)*diag/l[id];
                for(int j=0;j<=d;++j) {
                    if(j>i&&j!=d)continue;
                    int k=(j==d?i:off+j);
                    B a=half*(h[k]-l[k]);
                    if(j==d)a=a*sqp(B(D));
                    choose(k,a);
                    for(int t=0;t<i;++t) {
                        B v=half*(h[off+t]+l[off+t]);
                        arb_abs(v,v);
                        arb_addmul(a,v,Y[t*D+j],pr);
                    }
                    Y[i*D+j]=a/diag;
                    trace=trace+sq33(Y[i*D+j]);
                }
            }
            charge=B(.5*n)*(trace+corr);
        }
        return List::create(_["value"]=endpt(max32_radial(charge,B()),true),
                            _["axis"]=split+1);
    } catch(const Miss&) {return List::create(_["axis"]=split+1);}
}
