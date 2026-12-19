// Included in namespace phys36. The order-12 support applies to a
// complete physical rectangle with beta as the alpha=1 special case.
// Entries are evaluated once in index order 4*i_a+2*i_delta+i_alpha.
struct Strong36 {
    static constexpr int order=12;
    B coef[order+1],phi[8];
    static void coefficients(B* coef,const B& k,const B& r,const B& p) {
        const B one(1);
        B ci(1);
        for(int i=0;i<=order;++i){
            int binom=1;
            for(int j=0;j<=i;++j) {
                coef[j]=coef[j]+B((j&1)?-binom:binom)*ci;
                binom=binom*(i-j)/(j+1);
            }
            ci=ci*p/B(i+1)*(one+B(i)*r/(k*(k+r+B(i))));
        }
    }
    Strong36(const V& L,const V& H,const B& p) {
        coefficients(coef,H[0]+p,L[1]/H[2],p);
        for(int i=0;i<8;++i){
            const B a=(i&4)?H[0]:L[0],de=(i&2)?H[1]:L[1],al=(i&1)?H[2]:L[2];
            if((i&1)&&arb_equal(L[2],H[2])&&arb_is_exact(L[2])){
                phi[i]=phi[i-1];
                continue;
            }
            B x=a+p,y=de+al*x,lg=lgb(x),lt=lgb(y);
            phi[i]=lgb(a)-lgb(de+al*a);
            for(int j=0;j<=order;++j){
                phi[i]=phi[i]-coef[j]*(lg-lt);
                if(j<order) {
                    lg=lg+logb(x+B(j));
                    if(arb_is_one(al))lt=lt+logb(y+B(j));
                    else lt=lgb(y+B(j+1)*al);
                }
            }
        }
    }
    B fee(int hi,int lo,const B& N) const {
        return high(large(B(),N*(phi[hi]-phi[lo])));
    }
};
