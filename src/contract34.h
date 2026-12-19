// Coordinate hull of necessary moment inequalities. No numerical proposal
// can exclude a cell. Radius, location and factor use the same transform.
static List contract34(List req,int n,int d) {
    List keep=List::create(_["empty"]=false);
    List discard=List::create(_["empty"]=true);
    try {
        bool group=as<bool>(req["chart33"]);
        CharacterVector low=clone(as<CharacterVector>(req["lo"]));
        CharacterVector high=clone(as<CharacterVector>(req["hi"]));
        int m=low.size();
        if(m!=high.size()||m<=0)stop("Contract dimensions.");
        auto l=readvec(low),u=readvec(high);
        const B one(1),p(.5*d),a=rational(as<std::string>(req["a"]));
        pos(a);
        const B top=one+p/a,shift=one+a/p;
        bool change=false;
        auto trim=[&](int i,const B& left,const B& right){
            if(arb_gt(left,u[i])||arb_lt(right,l[i]))return false;
            if(arb_gt(edge(left,false),l[i])){low[i]=endpt(left,false);change=true;}
            if(arb_lt(edge(right,true),u[i])){high[i]=endpt(right,true);change=true;}
            return true;
        };
        if(group) {
            IntegerVector count=req["count"];
            if(count.size()!=m)stop("Group dimensions.");
            B upper;
            for(int i=0;i<m;++i)upper=upper+B(count[i])*min33(u[i],top);
            if(arb_lt(upper,B(n)/top))return discard;
            for(int i=0;i<m;++i){
                B lower=min33(u[i],top)+(B(n)/top-upper)/B(count[i]);
                if(!trim(i,lower,top))return discard;
            }
        } else {
            if(m!=d*(d+3)/2)stop("Cholesky dimensions.");
            auto variance=readvec(req["variance"]);
            if(variance.size()!=size_t(d))stop("Variance dimensions.");
            std::vector<B> row(d),col(d+1),v(m),r(m);
            for(int i=0;i<d;++i){
                const int off=d+i*(i+1)/2;
                for(int j=-1;j<=i;++j){
                    int k=j<0?i:off+j;
                    v[k]=top*variance[i]/(j<0?shift:one);pos(v[k]);
                    B t=arb_is_positive(l[k])?l[k]:(arb_is_negative(u[k])?u[k]:B());
                    r[k]=sq33(t)/v[k];
                    row[i]=row[i]+r[k];col[j+1]=col[j+1]+r[k];
                }
                if(arb_gt(row[i],one))return discard;
            }
            for(auto& x:col)if(arb_gt(x,one))return discard;
            for(int i=0;i<d;++i){
                const int off=d+i*(i+1)/2;
                for(int j=-1;j<=i;++j){
                    int k=j<0?i:off+j;
                    B left=one-max32_radial(row[i],col[j+1])+r[k];
                    B h=edge(sqp(max32_radial(left,B())*v[k]),true);
                    if(!trim(k,-h,h))return discard;
                }
            }
        }
        if(change){keep["lo"]=low;keep["hi"]=high;}
    }catch(const Miss&){}
    return keep;
}
