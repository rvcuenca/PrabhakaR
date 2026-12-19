// Included inside cubic35 after the shared radial kernel. See quartic37.md.
// All prices use the exact dyadic step that is returned as the witness.
#ifndef PRABHAKAR_QUARTIC37_H
#define PRABHAKAR_QUARTIC37_H
inline List fourth(const Shape& th,int n,int d,int lev,bool group,const V& Y,
                   const IntegerVector& count,const V& center,const B& J0,
                   const B& R,const B& M,bool critical){
    const int m=d*(d+3)/2,rows=count.size();
    const B one(1),half(.5),nn(n),r2=sq33(R),unit=M*sq33(r2);
    if(!arb_le(R,B(critical?1./16384:1./8192)))throw Miss();
    auto col=[&](int j){return d+j*(j+1)/2;};
    auto row=[](int j){return j*(j+3)/2;};
    List exclude=List::create(_["exclude"]=true);
    // Standardize once. For every call the residual is (I+E)x-b.
    V Z(rows*d);
    B base=J0;
    for(int j=0;j<d;++j){
        base=base+nn*logb(center[col(j)+j]);
        for(int i=0;i<rows;++i){
            B u=Y[i*d+j]-center[j];
            for(int k=0;k<j;++k)arb_submul(u,center[col(j)+k],Z[i*d+k],pr);
            Z[i*d+j]=u/center[col(j)+j];fin(Z[i*d+j]);
        }
    }
    V y(m);
    B s=one/(B(16)*R);
    int passes=0;
    for(;;){
        const bool last=arb_le(s,B(512));
        Mat H(m);
        V g(m),p(m),v(m);
        B J=base;
        for(int j=0;j<d;++j){
            int t=row(j)+j;
            B diag=one+y[t];
            J=J-nn*logb(diag);
            if(!last){
                g[t]=-nn/diag;
                arb_set(H.at(t,t),nn/sq33(diag));
            }
        }
        for(int i=0;i<rows;++i){
            B u;
            for(int j=0;j<d;++j){
                int r=row(j);
                B x=Z[i*d+j]-y[r+j+1];
                for(int k=0;k<=j;++k)arb_addmul(x,y[r+k],Z[i*d+k],pr);
                u=u+half*sq33(x);
                if(!last)for(int k=0;k<=j+1;++k){
                    v[r+k]=k>j?B(-1):Z[i*d+k];
                    p[r+k]=x*v[r+k];
                }
            }
            B W,C,val=kernel(th,one/(one+u),lev,W,C);
            J=J+B(count[i])*val;
            if(last)continue;
            W=W*B(count[i]);C=C*B(count[i]);
            for(int j=0;j<d;++j){
                int r=row(j);
                for(int k=r;k<=r+j+1;++k){
                    arb_addmul(g[k],W,p[k],pr);
                    B hess=C*p[k],gram=W*v[k];
                    for(int l=0;l<=k;++l)arb_addmul(H.at(k,l),hess,p[l],pr);
                    for(int l=r;l<=k;++l)arb_addmul(H.at(k,l),gram,v[l],pr);
                }
            }
        }
        if(last){
            CharacterVector step(m),origin(m);
            for(int k=0;k<m;++k){
                step[k]=endpt(y[k],false);
                if(group)origin[k]=endpt(center[k],false);
            }
            return List::create(_["lb"]=endpt(J-B(262144)*unit,false),
                _["ub"]=endpt(J,true),_["step"]=step,_["origin"]=origin,
                _["passes"]=passes,_["exclude"]=false);
        }
        const B tau=M*r2*s,lambda=B(128)*tau;
        V rhs(m);
        for(int k=0;k<m;++k)for(int j=0;j<k;++j)arb_set(H.at(j,k),H.at(k,j));
        for(int k=0;k<m;++k){
            rhs[k]=-g[k];
            for(int j=0;j<m;++j)arb_addmul(rhs[k],H.at(k,j),y[j],pr);
            arb_add(H.at(k,k),H.at(k,k),lambda,pr);
        }
        Mat I(m);
        {
            B det,cut;
            arb_mat_det(det,H.m,pr);fin(det);
            arb_pow_ui(cut,B(64)*tau,m,pr);pos(cut);
            if(arb_lt(ab(det),cut))return exclude;
        }
        if(!arb_mat_inv(I.m,H.m,pr))throw Miss();
        B norm,ynorm;
        for(int k=0;k<m;++k){
            B x;
            for(int j=0;j<m;++j)arb_addmul(x,I.at(k,j),rhs[j],pr);
            norm=norm+sq33(x);
            y[k]=point(x);
            ynorm=ynorm+sq33(y[k]);
        }
        if(arb_gt(norm,sq33(B(critical?1.9375:1.5))*r2))return exclude;
        if(!arb_le(ynorm,B(4)*r2))throw Miss();
        B residual;
        for(int k=0;k<m;++k){
            B r=-rhs[k];
            for(int j=0;j<m;++j)arb_addmul(r,H.at(k,j),y[j],pr);
            residual=residual+sq33(r);
        }
        if(!arb_le(residual,sq33(tau)*r2))throw Miss();
        // s is a dyadic power 2^e. Choose 2^ceil((7+e)/2), or use 8 at equality.
        slong e=arf_abs_bound_lt_2exp_si(arb_midref(s.a))-1;
        if(e<10 || e>std::numeric_limits<slong>::max()-9)throw Miss();
        s=one;
        arb_mul_2exp_si(s,s,(e+(critical?9:8))/2);
        ++passes;
    }
}
#endif
