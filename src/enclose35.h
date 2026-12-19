// Strict-sample inclusions for raw stationary weights. See enclose35.md.
#ifndef PRABHAKAR_ENCLOSE35_H
#define PRABHAKAR_ENCLOSE35_H
namespace j35 {
using namespace bv34;
namespace enc35 {

// Binary64 supplies a positive trial vector only. No residual, radius,
// Cholesky pivot or score computed here enters a certified inequality.
inline V trial(int f,int n,int d,const V& Z,const V& lo,const V& hi){
    const int D=d+1;
    auto mid=[](const B& x){return arf_get_d(arb_midref(x.a),ARF_RND_NEAR);};
    const double a=mid((lo[0]+hi[0])*B(.5)),k=a+.5*d;
    const double v=f==1?0.:mid((lo[1]+hi[1])*B(.5));
    const double e=v*k/(a*(1.-v));
    std::vector<double> z(n*D),w(n,a+v),out(n),A(D*D),y(D);
    for(int i=0;i<n*D;++i)z[i]=mid(Z[i]);
    for(int iter=0;iter<768;++iter){
        std::fill(A.begin(),A.end(),0.);
        for(int i=0;i<n;++i){
            const double *x=&z[i*D];
            for(int j=0;j<D;++j){
                double t=x[j]*w[i];
                for(int r=0;r<=j;++r)A[j*D+r]+=t*x[r];
            }
        }
        double b=.5*n/A[D*D-1];
        for(int j=0;j<D;++j)for(int r=0;r<=j;++r){
            double t=A[j*D+r];
            for(int s=0;s<r;++s)t-=A[j*D+s]*A[r*D+s];
            if(j==r&&!(t>0.))throw Miss();
            A[j*D+r]=j==r?std::sqrt(t):t/A[r*D+r];
        }
        double sum=0.,mean=a;
        for(int i=0;i<n;++i){
            double q=0.;
            for(int j=0;j<D;++j){
                double t=z[i*D+j];
                for(int s=0;s<j;++s)t-=A[j*D+s]*y[s];
                y[j]=t/A[j*D+j];
                q+=y[j]*y[j];
            }
            double t=1.+std::max(0.,.5*n*q-b);
            double p=e/(e+t);
            out[i]=(k+p)/t;
            sum+=out[i];mean+=p/n;
        }
        double step=0.;
        for(int i=0;i<n;++i){
            double t=out[i]*(n*mean/sum);
            if(!(t>0.&&std::isfinite(t)))throw Miss();
            step=std::max(step,std::abs(t/w[i]-1.));
            w[i]=t;
        }
        if(step<1.e-14)break;
    }
    V ans(n);
    for(int i=0;i<n;++i)ans[i]=B(w[i]);
    return ans;
}

// Verified lifted Student enclosure. Trace-free angular curvature
// controls the shape of the augmented Gram matrix. Its last diagonal
// fixes the otherwise degenerate scale at a=1/2.
inline void lifted(int f,int n,int d,const V& Z,const V& lo,const V& hi,const B& ml,const B& mh,V& l,V& h){
    const int D=d+1,m=D*(D+1)/2;
    const B half(.5),one(1),two(2),nh(.5*n),rt2=sqp(two);
    V v=trial(f,n,d,Z,lo,hi);
    Mat A(D),L(D),S(m),C(m);
    for(int i=0;i<n;++i)for(int j=0;j<D;++j){
        B t=v[i]*Z[i*D+j];
        for(int k=0;k<=j;++k)arb_addmul(A.at(j,k),t,Z[i*D+k],pr);
    }
    for(int j=0;j<D;++j)for(int k=0;k<j;++k)arb_set(A.at(k,j),A.at(j,k));
    if(!arb_mat_cho(L.m,A.m,pr))throw Miss();
    B mean;arb_set(mean,A.at(d,d));mean=mean/B(n);
    B delta=high(large(ab(logb(ml/mean)),ab(logb(mh/mean))));
    if(!arb_lt(delta,B(.1)))throw Miss();
    B k0=lo[0]+B(.5*d),k1=hi[0]+B(.5*d);
    B c0=one-half/lo[0],c1=one-half/hi[0];
    if(f==2){
        // Freeze the unknown angular leverages w_i q_i. Their deviations
        // at the Cauchy endpoint are quadratic in the mixing fraction.
        B a=hi[0],p(.5*d),E=hi[1]*(one+p/lo[0])/(one-hi[1]);
        B e=lo[1]*(one+p/a)/(one-lo[1]),L=e/(k1+(k1+one)*e),U=E/k0;
        B M;for(const B& t:h)M=large(M,t);
        B spread=high(U-L);
        k0=low(k0-(spread+(a-half)/ml)*M);pos(k0);
        k1=high(k1+spread*M);
        c0=c1=B(0);
    }
    V q(n),y(D),s(m),g(m);
    B trace;
    for(int i=0;i<n;++i){
        B norm;
        for(int j=0;j<D;++j){
            y[j]=Z[i*D+j];
            for(int r=0;r<j;++r)arb_submul(y[j],L.at(j,r),y[r],pr);
            arb_div(y[j],y[j],L.at(j,j),pr);
            arb_addmul(norm,y[j],y[j],pr);
        }
        pos(norm);q[i]=nh*norm;
        B w=hull(k0*q[i]/(q[i]+c1),k1*q[i]/(q[i]+c0));
        int t=0;
        for(int j=0;j<D;++j)for(int r=0;r<=j;++r,++t){
            B f=y[j]*y[r]/norm;
            if(j!=r)f=f*rt2;
            arb_submul(g[t],w,f,pr);
            s[t]=j==r?f-one/B(D):f;
            B wf=w*s[t];
            for(int z=0;z<=t;++z)arb_addmul(S.at(t,z),wf,s[z],pr);
        }
    }
    B norm;int t=0;
    for(int j=0;j<D;++j)for(int r=0;r<=j;++r,++t){
        if(j==r){g[t]=g[t]+nh;trace=trace+g[t];}
        norm=norm+sq33(g[t]);
    }
    B G=high(sqp(norm)),rhs=f==2?G:G+two*ab(trace);
    for(int j=0;j<m;++j)for(int r=0;r<j;++r)arb_set(S.at(r,j),S.at(j,r));
    B lambda=nh*half;
    for(int it=0;;++it){
        if(it>20)throw Miss();
        Mat P(m);arb_mat_neg(P.m,S.m);
        for(int j=0;j<m;++j)arb_add(P.at(j,j),P.at(j,j),nh-G-lambda,pr);
        if(arb_mat_cho(C.m,P.m,pr))break;
        lambda=lambda*half;
    }
    B r=high((f==2?B(0):delta)+two*rhs/lambda);
    if(!arb_lt(r,B(.1)))throw Miss();
    B fac=expb(two*r+delta);
    V l1(n),h1(n);
    for(int i=0;i<n;++i){
        B x=q[i]*fac+c1,y0=q[i]/fac+c0;
        pos(x);pos(y0);
        l1[i]=low(large(l[i],k0/x));h1[i]=high(small(h[i],k1/y0));
        pos(l1[i]);if(arb_gt(l1[i],h1[i]))throw Miss();
    }
    l.swap(l1);h.swap(h1);
}

inline B width(const V& l,const V& h){
    B t;
    for(size_t i=0;i<l.size();++i)t=large(t,high((h[i]-l[i])/(h[i]+l[i])));
    return high(t);
}

// A lower gain for four choices of the scalar dual multiplier. The
// compressed dot products use exact signed integers, with the complete
// input uncertainty subtracted before truncation.
inline void gains(Fit& fit,const V& l,const V& h,const B& x,const B& z,
                  const V& Y,V& bound,bool upper,const V* scale37=nullptr){
    using I=long long;
    const int n=fit.n,D=fit.D;
    B c(.5*n),sl,sh,maxgap;
    for(int i=0;i<n;++i){
        sl=sl+l[i];sh=sh+h[i];
        maxgap=large(maxgap,high(h[i]-l[i]));
    }
    if(!arb_is_positive(maxgap))return;
    B m=upper?(x+z)*B(.5):sqp(x*z),base=c/sq33(m),offset[4],scale[4];
    const B levels[]={B(.25),B(1),B(4),B(16)};
    for(int k=0;k<4;++k){
        B lam=base*levels[k];
        if(upper){
            B s=large(x,small(z,m/sqp(levels[k])));
            offset[k]=lam*(sh-s)-c/s;
        }else offset[k]=small(lam*(sl-x)-c/x,lam*(sl-z)-c/z);
        scale[k]=lam*maxgap;arb_mul_2exp_si(scale[k],scale[k],-51);
    }
    // Rows are divided by a trial power of two. Every rounded
    // coordinate is checked before computing the compressed products.
    auto quant=[D](V& u,I* y,I& sum){
        B norm;
        for(const B& v:u)norm=large(norm,high(ab(v)));
        double t=arf_get_d(arb_midref(norm.a),ARF_RND_CEIL);
        if(!(t>0.&&std::isfinite(t)))throw Miss();
        int e=0;std::frexp(t,&e);
        for(int j=0;j<D;++j){
            B x=u[j];arb_mul_2exp_si(x,x,28-e);
            if(!arb_le(ab(x),B(536870912)))throw Miss();
            y[j]=arf_get_si(arb_midref(x.a),ARF_RND_NEAR);
            if(!arb_le(ab(x-B(double(y[j]))),B(1)))throw Miss();
            sum+=y[j]<0?-y[j]:y[j];
        }
        return e;
    };
    V scaleZ(D),a(D),b(D);
    std::vector<I> A(n*D),P(n*D),sa(n),sp(n),gap(n);
    std::vector<int> ea(n),ep(n);
    if(scale37)scaleZ=*scale37;
    else for(int i=0;i<n;++i)for(int j=0;j<D;++j)
        scaleZ[j]=large(scaleZ[j],high(ab(fit.Z[i*D+j])));
    for(int j=0;j<D;++j)pos(scaleZ[j]);
    for(int i=0;i<n;++i){
        B u=low((h[i]-l[i])/maxgap*B(524288));
        gap[i]=arf_get_si(arb_midref(u.a),ARF_RND_FLOOR);
        if(gap[i]<0||gap[i]>524288)throw Miss();
        B r=upper?sqp(l[i]/h[i]):B(1);
        for(int j=0;j<D;++j){
            int t=i*D+j;
            a[j]=m*Y[t]*scaleZ[j];
            b[j]=r*fit.Z[t]/scaleZ[j];
        }
        ea[i]=quant(a,&A[i*D],sa[i]);
        ep[i]=quant(b,&P[i*D],sp[i]);
    }
    for(int i=0;i<n;++i){
        I accum[4]={};
        for(int j=0;j<n;++j){
            I v=0;
            for(int r=0;r<D;++r)v+=A[i*D+r]*P[j*D+r];
            v=(v<0?-v:v)-sa[i]-sp[j]-D;
            if(v<=0)continue;
            for(int k=0;k<4;++k){
                int shift=39+k-ea[i]-ep[j];
                I t=shift>=62 ? 0 : shift<=-16 ? 65536 :
                    shift>=0 ? std::min<I>(65536,v>>shift) :
                    (std::min<I>(65536>>(-shift),v)<<(-shift));
                accum[k]+=t*t*gap[j];
            }
        }
        for(int k=0;k<4;++k){
            // Split the exact accumulator into two exactly representable parts.
            B add=B(double(accum[k]>>30));arb_mul_2exp_si(add,add,30);
            add=(add+B(double(accum[k]&((I(1)<<30)-1))))*scale[k];
            if(upper)bound[i]=high(small(bound[i],high(fit.q1[i]+offset[k]-add)));
            else bound[i]=low(large(bound[i],low(fit.q2[i]+offset[k]+add)));
        }
    }
}

inline void dual(Fit& fit,const V& l,const V& h,const B& x,const B& z,
                 const V& Y,V& ulo,V& uhi,const V* scale37=nullptr){
    try{
        gains(fit,l,h,x,z,Y,uhi,true,scale37);
        gains(fit,l,h,x,z,fit.Y,ulo,false,scale37);
    }catch(const Miss&){}
    for(int i=0;i<fit.n;++i)
        if(arb_gt(ulo[i],uhi[i]))throw Miss();
}
} // namespace enc35
namespace enc35 {
// Uniform interval secant inclusion with a thin Schur complement.
// The inverse acts on D(D+1)/2 entries regardless of sample size.
template<class Law>
void correct(int f,Fit& fit,const V& lo,const V& hi,Law& law,V& l,V& h){
    const int n=fit.n,d=fit.d,D=d+1,m=D*(D+1)/2;
    const B half(.5),nh(.5*n),one(1),two(2),p(.5*d);
    const B kl=lo[0]+p,kh=hi[0]+p;
    B el,eh;
    if(f==2){
        el=lo[1]*(one+p/hi[0])/(one-lo[1]);
        eh=hi[1]*(one+p/lo[0])/(one-hi[1]);
    }
    V w(n),U(n*m),T(n*m),r(n),Tr(m),cor(m);
    B rho;
    for(int i=0;i<n;++i){
        w[i]=point((l[i]+h[i])*half);pos(w[i]);
        rho=large(rho,large(high(h[i]/w[i]-one),high(one-l[i]/w[i])));
    }
    if(!arb_lt(rho,B(.25)))throw Miss();
    fit.project(w,fit.q1,false);
    Mat K(m),inv(m);arb_mat_one(K.m);
    B b=fit.b,R=sq33(rho)/(one-rho);
    for(int i=0;i<n;++i){
        const B q=fit.q1[i];
        B ul=large(B(0),low(q/(one+rho)-b/(one-rho)));
        B uh=large(B(0),high(q/(one-rho)-b/(one+rho)));
        B tl=one+ul,th=one+uh;
        B pl=el/(th+el),ph=eh/(tl+eh);
        B sec=hull((kl+pl*(two-pl))/sq33(th),(kh+ph*(two-ph))/sq33(tl));
        B W=law.weight(large(B(0),q-b));
        r[i]=W-w[i]+sec*hull(-q*R,b*R);
        int t=0;
        for(int j=0;j<D;++j)for(int z=0;z<=j;++z,++t){
            T[i*m+t]=fit.Z[i*D+j]*fit.Z[i*D+z];
            B dx=nh*B(j==z?1:2)*fit.Y[i*D+j]*fit.Y[i*D+z];
            if(z==d)dx=dx-sq33(b)/nh;
            U[i*m+t]=sec*dx;
            arb_addmul(Tr[t],T[i*m+t],r[i],pr);
        }
        for(int j=0;j<m;++j)for(int z=0;z<m;++z)
            arb_submul(K.at(j,z),T[i*m+j],U[i*m+z],pr);
    }
    if(!arb_mat_inv(inv.m,K.m,pr))throw Miss();
    for(int j=0;j<m;++j)for(int z=0;z<m;++z)
        arb_addmul(cor[j],inv.at(j,z),Tr[z],pr);
    V l1(n),h1(n);
    for(int i=0;i<n;++i){
        B t=w[i]+r[i];
        for(int j=0;j<m;++j)arb_addmul(t,U[i*m+j],cor[j],pr);
        l1[i]=low(large(l[i],low(t)));h1[i]=high(small(h[i],high(t)));
        pos(l1[i]);if(arb_gt(l1[i],h1[i]))throw Miss();
    }
    l.swap(l1);h.swap(h1);
}
} // namespace enc35

template<class Law>
void enclose(int f,int n,int d,const V& Z,const V& pin,const V& lo,const V& hi,
             Law& law,V& wl,V& wh,bool robust=false){
    int h=f==1?1:(f==2?2:(f==4?3:0));
    if(!h||n<1||n>1000||d<1||d>8||Z.size()!=size_t(n*(d+1))||
       pin.size()!=size_t(n)||lo.size()<size_t(h)||hi.size()<size_t(h))throw Miss();
    const B one(1),half(.5),p(.5*d),N(n),nh(.5*n);
    const B al=lo[0],ah=hi[0],kl=al+p,kh=ah+p;
    B mean=al,top=kh,ml=al,mh=ah,el,eh;
    if(f==2){
        mean=al+lo[1];
        el=lo[1]*(one+p/ah)/(one-lo[1]);
        eh=hi[1]*(one+p/al)/(one-hi[1]);
        top=kh+eh/(one+eh);
        B x=kl-eh*(one-ah);
        B L=(sqp(sq33(x)+B(4)*(one+eh)*eh*ah)-x)/(B(2)*(one+eh));
        mh=ah+L;
        B u=el/(kh+(kh+one)*el),v=eh/kl;
        ml=low(large(al,al/(one-u)));
        if(arb_lt(v,one))mh=high(small(mh,ah/(one-v)));
    }else if(f==4){
        B a=hull(al,ah),delta=hull(lo[1],hi[1]),alpha=hull(lo[2],hi[2]);
        B b=delta+alpha*a,t=b+alpha*p;
        mean=a*expb(lgb(b)-lgb(b+alpha));
        B fac=expb(lgb(t)-lgb(t+alpha));
        top=kh*fac;
        ml=al*fac;mh=top;
    }
    ml=low(ml);mh=high(mh);mean=low(mean);top=high(top);
    pos(ml);pos(mean);pos(top);
    wl.resize(n);wh.resize(n);
    for(int i=0;i<n;++i){
        wl[i]=low(pin[i]*mean);wh[i]=top;pos(wl[i]);
        if(arb_gt(wl[i],wh[i]))throw Miss();
    }
    if(f==1||(f==2&&arb_lt(ah,B(.54))&&arb_lt(hi[1],B(.0625)))){
        try{enc35::lifted(f,n,d,Z,lo,hi,ml,mh,wl,wh);}catch(const Miss&){}
    }
    Fit fit(n,d,one,one,Z,V(n,one));
    V ulo(n),uhi(n),Y,scaled;
    // The signed-integer dot product proof accepts any positive pair of
    // reciprocal coordinate scales. Use the weight floor to temper outliers.
    robust=robust && f==2;
    if(robust){
        scaled.resize(d+1);
        for(int i=0;i<n;++i){
            B root=sqp(pin[i]);
            for(int j=0;j<=d;++j)
                scaled[j]=large(scaled[j],high(root*ab(Z[i*(d+1)+j])));
        }
    }
    B old=enc35::width(wl,wh);
    B trigger(.015);
    B tol(1);arb_mul_2exp_si(tol,tol,-(pr/2+6));
    for(int step=0;step<(f==4?96:160);++step){
        if(arb_lt(old,tol))break;
        if(f<=2&&arb_lt(old,trigger)){
            try{
                enc35::correct(f,fit,lo,hi,law,wl,wh);
                B rho=enc35::width(wl,wh);
                if(arb_lt(rho,old*B(.6))){old=rho;continue;}
                old=rho;
            }catch(const Miss&){}
            trigger=old*B(.375);
            if(arb_lt(old,B(1.e-11)))break;
        }
        bool extra=(step>=4&&arb_gt(old,B(.00005)));
        fit.project(wl,fit.q1,false);
        if(extra)Y=fit.Y;
        B x=low(large(N*ml,nh/fit.b));pos(x);
        fit.project(wh,fit.q2,false);
        B z=high(small(N*mh,nh/fit.b));pos(z);
        if(arb_gt(x,z))throw Miss();
        B bl=nh/z,bh=nh/x;
        for(int i=0;i<n;++i){
            ulo[i]=large(B(0),low(fit.q2[i]-bh));
            uhi[i]=large(B(0),high(fit.q1[i]-bl));
            if(arb_gt(ulo[i],uhi[i]))throw Miss();
        }
        if(extra)enc35::dual(fit,wl,wh,x,z,Y,ulo,uhi,robust?&scaled:nullptr);
        B pl,ph;
        for(int i=0;i<n;++i){
            B w0=law.weight(uhi[i]),w1=law.weight(ulo[i]);
            if(f==2){
                B qlo=el/(one+uhi[i]+el),qhi=eh/(one+ulo[i]+eh);
                pl=pl+qlo; ph=ph+qhi;
                // Bound the contribution from row i before reinserting it.
                if(robust && step<4 && arb_gt(nh,kh+qhi)){
                    const B rem=nh/fit.q2[i]-wh[i];
                    if(arb_is_positive(rem))
                        w1=small(w1,high((kh+qhi)*rem/(nh-kh-qhi)));
                }
            }
            wl[i]=low(large(wl[i],low(w0)));wh[i]=high(small(wh[i],high(w1)));
            pos(wl[i]);if(arb_gt(wl[i],wh[i]))throw Miss();
        }
        if(f==2){
            ml=low(large(ml,al+pl/N));
            mh=high(small(mh,ah+ph/N));
        }
        B rho=enc35::width(wl,wh);
        // Relative width saturates near one. In that range compare
        // improvement to the complement, retaining the full iteration
        // budget when finite precision cannot distinguish it from zero.
        if(step>8 && arb_gt(rho,old*B(.9999))){
            if(!robust || arb_lt(old,B(.98)) ||
               (arb_lt(old,one) && arb_lt(one-rho,B(1.0001)*(one-old))))break;
        }
        old=rho;
    }
}
} // namespace j35
#endif
