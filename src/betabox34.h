// Optional simultaneous stationary inclusion for a narrow strict beta
// rectangle. A finite probe never changes a lower bound unless the entire
// Hessian test succeeds. See betabox34.md.
namespace bb34 {
using namespace bv34;
inline B tri(const B& a){
    auto at=[](const B& x){
        B v;arb_hurwitz_zeta(v,B(2),x,pr);pos(v);return v;
    };
    return hull(at(low(a)),at(high(a)));
}
inline B dig(const B& a){return hull(psi(low(a)),psi(high(a)));}
struct Raw {
    B k,c,de,dk,dc,dd,tk,tc,td;
    Raw(const B& a,const B& delta,int d):k(a+B(.5*d)),c(k+delta),de(delta),
        dk(dig(k)),dc(dig(c)),dd(dig(de)),tk(tri(k)),tc(tri(c)),td(tri(de)){}
    // Log moment derivative and covariance from the positive Kummer rule.
    void row(const B& u, B* mean,B H[][3],bool wide=false){
        B one(1),two(2),r(1),total,dc0=dc,dd0=dd,tc0=tc,td0=td;
        B ref[3],tail;
        const B upper=high(ab(u));
        if(!arb_lt(upper,B(wide?2048:800)))throw Miss();
        int j0=int(arf_get_d(arb_midref(upper.a),ARF_RND_FLOOR));
        ref[0]=point(dk-dig(c+B(j0)));
        ref[1]=point(dig(de+B(j0))-dig(c+B(j0)));
        ref[2]=point(-k/(c+B(j0)));
        for(int j=0;j<3;++j)if(!arb_lt(ab(ref[j]),B(4096)))throw Miss();
        B target(1);
        arb_mul_2exp_si(target,target,8-pr);
        for(int j=0;j<4200;++j){
            B z=c+B(j),z0=de+B(j),x=one/z,y=one/z0;
            B g[3]={dk-dc0-ref[0],dd0-dc0-ref[1],-k*x-ref[2]};
            B u2=x*x;
            B C[3][3]={{tk-tc0,-tc0,-z0*u2},
                       {-tc0,td0-tc0,k*u2},
                       {-z0*u2,k*u2,k*z0*u2/(z+one)}};
            total=total+r;
            for(int i=0;i<3;++i){
                arb_addmul(mean[i],r,g[i],pr);
                for(int l=0;l<=i;++l)arb_addmul(H[i][l],r,C[i][l]+g[i]*g[l],pr);
            }
            r=r*(z0*x)*(u/B(j+1));
            if(j>=4 && arb_lt(B(2)*upper,B(j+2))){
                // For j+1 onward the series ratio is <=1/2. Each
                // centered component is <=2*(4096+j+1); each second
                // moment term is bounded by 8 times the same square.
                tail=high(B(32)*ab(r)*sq33(B(4097+j)));
                if(arb_lt(tail,target*total))break;
            }
            if(j==4199)throw Miss();
            dc0=dc0+x;dd0=dd0+y;tc0=tc0-u2;td0=td0-y*y;
        }
        arb_add_error(total,tail);pos(total);
        for(int i=0;i<3;++i){
            arb_add_error(mean[i],tail);
            mean[i]=mean[i]/total;
        }
        for(int i=0;i<3;++i)for(int j=0;j<=i;++j){
            arb_add_error(H[i][j],tail);
            H[j][i]=H[i][j]=mean[i]*mean[j]-H[i][j]/total;
        }
        for(int i=0;i<3;++i)mean[i]=-mean[i]-ref[i];
    }
};
struct Box {
    const V& lo;const V& hi;const V& Z;const V& pin;
    const int n,d,D,m;
    bool wide=false;
    Box(const V& l_,const V& h_,const V& z_,const V& p_,int n_,int d_):
        lo(l_),hi(h_),Z(z_),pin(p_),n(n_),d(d_),D(d+1),m(2+d*(d+3)/2){}
    int diag(int i)const{return 2+i*(i+3)/2+i;}
    V param(const V& w,const B& a,const B& de){
        V out(m);
        out[0]=a;out[1]=de;
        Mat A(D),C(d),L(d);
        for(int i=0;i<n;++i)for(int j=0;j<D;++j)for(int k=0;k<=j;++k)
            arb_addmul(A.at(j,k),w[i],Z[i*D+j]*Z[i*D+k],pr);
        V mu(d);
        B s;arb_set(s,A.at(d,d));pos(s);
        for(int j=0;j<d;++j){
            B t;arb_set(t,A.at(d,j));mu[j]=t/s;
            for(int k=0;k<=j;++k){
                B r;arb_set(r,A.at(j,k));
                B e=(r-t*mu[k])/B(n);
                arb_set(C.at(j,k),e);arb_set(C.at(k,j),e);
            }
        }
        if(!arb_mat_cho(L.m,C.m,pr))throw Miss();
        for(int j=0;j<d;++j){
            B r,t;arb_set(r,L.at(j,j));pos(r);
            for(int k=0;k<=j;++k){
                B u(j==k);
                for(int g=k;g<j;++g)arb_submul(u,L.at(j,g),out[diag(g)-g+k],pr);
                B v=u/r;
                out[diag(j)-j+k]=v;
                t=t+v*mu[k];
            }
            out[diag(j)+1]=t;
        }
        return out;
    }
    V enclosure(){
        Fit f(n,d,lo[0],hi[1],Z,pin);
        B kl=lo[0]+B(.5*d),kh=hi[0]+B(.5*d);
        B h0=high(kh/(kh+lo[1])),b0=low(B(.5)/h0),b1=high(B(.5)*(kl+hi[1])/lo[0]);
        double K0=f.directed(kl,false),K1=f.directed(kh,true);
        double D0=f.directed(lo[1],false),D1=f.directed(hi[1],true);
        B old(1);
        for(int i=0;i<n;++i)f.h[i]=h0;
        for(int j=0;j<420;++j){
            f.project(f.l,f.q1,false);B H=small(b1,high(f.b));
            f.project(f.h,f.q2,false);B L=large(b0,low(f.b));
            if(arb_gt(L,H))throw Miss();
            for(int i=0;i<n;++i){
                double x=f.directed(large(B(0),high(f.q1[i]-L)),true);
                double y=f.directed(large(B(0),low(f.q2[i]-H)),false);
                if(x<y)throw Miss();
                f.l[i]=low(large(f.l[i],B(f.rat(K0,D1,x,false))));
                f.h[i]=high(small(f.h[i],B(f.rat(K1,D0,y,true))));
                if(arb_gt(f.l[i],f.h[i]))throw Miss();
            }
            B r=f.width();
            if(j>10&&arb_gt(r,old*B(.999)))break;
            old=r;
        }
        if(arb_gt(f.width(),B(.002)))throw Miss();
        V w(n);
        for(int i=0;i<n;++i)w[i]=hull(f.l[i],f.h[i]);
        return param(w,hull(lo[0],hi[0]),hull(lo[1],hi[1]));
    }
    // Geometry x = (a,delta, B11,r1, B21,B22,r2,...), u=||Bz-r||^2/2.
    void deriv(const V& x,V& g,Mat& H,V* weights=nullptr){
        Raw law(x[0],x[1],d);
        B b=x[0]+x[1],N(n),v=tri(b);
        g[0]=N*(dig(x[0])-dig(b));g[1]=N*(dig(x[1])-dig(b));
        B yy=N*(tri(x[0])-v),zz=N*(tri(x[1])-v),cc=-N*v;
        arb_set(H.at(0,0),yy);arb_set(H.at(1,1),zz);arb_set(H.at(1,0),cc);
        for(int j=0;j<d;++j){
            int jm=diag(j);pos(x[jm]);
            g[jm]=-N/x[jm];B h=N/sq33(x[jm]);arb_set(H.at(jm,jm),h);
        }
        V R(m),J(m);
        for(int i=0;i<n;++i){
            B u;
            for(int j=0;j<d;++j){
                int p=diag(j)-j;
                B y=-x[p+j+1];R[p+j+1]=B(-1);
                for(int k=0;k<=j;++k){
                    R[p+k]=Z[i*D+k];
                    y=y+R[p+k]*x[p+k];
                }
                u=u+B(.5)*sq33(y);
                for(int k=0;k<=j+1;++k)J[p+k]=R[p+k]*y;
            }
            B G[3],C[3][3];
            law.row(u,G,C,wide);
            if(weights){
                B w=low(point(G[2]));pos(w);(*weights)[i]=w;
            }
            for(int k=0;k<2;++k){
                g[k]=g[k]+G[k];
                for(int j=0;j<=k;++j)arb_add(H.at(k,j),H.at(k,j),C[k][j],pr);
            }
            for(int j=0;j<d;++j){
                int p=diag(j)-j;
                for(int k=p;k<=p+j+1;++k){
                    g[k]=g[k]+G[2]*J[k];
                    for(int r=0;r<2;++r)arb_addmul(H.at(k,r),C[r][2],J[k],pr);
                    for(int r=2;r<=k;++r)arb_addmul(H.at(k,r),C[2][2],J[k]*J[r],pr);
                    for(int r=p;r<=k;++r)arb_addmul(H.at(k,r),G[2],R[k]*R[r],pr);
                }
            }
        }
        for(int j=0;j<m;++j)for(int k=0;k<j;++k)arb_set(H.at(k,j),H.at(j,k));
    }
    List solve(CharacterVector lstr,CharacterVector hstr){
        V box=enclosure(),x(m),w(n);
        for(int i=0;i<m;++i)x[i]=low(point(box[i]));
        int side[2]={0,0};
        auto clip=[&](int k){
            side[k]=0;
            if(!arb_gt(x[k],lo[k])){x[k]=lo[k];side[k]=-1;}
            else if(!arb_lt(x[k],hi[k])){x[k]=hi[k];side[k]=1;}
        };
        clip(0);clip(1);
        B tol(1);arb_mul_2exp_si(tol,tol,-pr/2-2);
        for(int j=0;j<8;++j){
            V g(m);
            Mat H(m),I(m);
            deriv(x,g,H,&w);
            bool lock[2]={false,false};
            for(int k=0;k<2;++k){
                if((side[k]<0&&arb_is_positive(g[k]))||
                   (side[k]>0&&arb_is_negative(g[k]))){
                    lock[k]=true;g[k]=B(0);
                    for(int r=0;r<m;++r){arb_zero(H.at(k,r));arb_zero(H.at(r,k));}
                    arb_one(H.at(k,k));
                }
            }
            if(!arb_mat_inv(I.m,H.m,pr))throw Miss();
            B norm;
            for(int k=0;k<m;++k){
                if(k<2&&lock[k])continue;
                B dv;
                for(int r=0;r<m;++r)arb_addmul(dv,I.at(k,r),g[r],pr);
                norm=large(norm,ab(dv));
                x[k]=low(point(x[k]-dv));
                if(k<2)clip(k);
            }
            if(arb_lt(norm,tol))break;
        }
        // Reprice an exactly represented weight witness at the final shape.
        Fit fit(n,d,x[0],x[1],Z,pin);
        fit.project(w,fit.q1,true);
        B J=B(n)*(B(.5*d)*logb(B(2)*pib())+lgb(x[0])-lgb(x[0]+x[1])-
                   lgb(fit.k)+lgb(fit.c)+B(.5)*fit.det);
        CharacterVector W(n),shape(2);
        for(int i=0;i<n;++i){
            J=J-logb(M(fit.k,fit.c,fit.q1[i]-fit.b));
            W[i]=endpt(w[i],false);
        }
        for(int k=0;k<2;++k){
            if(side[k]<0)shape[k]=lstr[k];
            else if(side[k]>0)shape[k]=hstr[k];
            else{
                if(!(arb_gt(x[k],lo[k])&&arb_lt(x[k],hi[k])))throw Miss();
                shape[k]=endpt(x[k],false);
            }
        }
        x=param(w,x[0],x[1]);
        for(int i=0;i<m;++i)box[i]=hull(box[i],x[i]);
        V g(m),tmp(m);Mat H(m),P(m),L(m);
        deriv(x,g,P);deriv(box,tmp,H);
        B lambda(1);arb_mul_2exp_si(lambda,lambda,-20);
        for(int k=0;k<m;++k)arb_sub(H.at(k,k),H.at(k,k),lambda,pr);
        if(!arb_mat_cho(L.m,H.m,pr))throw Miss();
        B loss;
        for(int k=0;k<m;++k){
            if(k<2&&((side[k]<0&&arb_is_positive(g[k]))||
                     (side[k]>0&&arb_is_negative(g[k]))))continue;
            loss=loss+sq33(g[k]);
        }
        B lb=J-loss/(B(2)*lambda);
        return List::create(_["lb"]=endpt(lb,false),_["ub"]=endpt(J,true),
                    _["weights"]=W,_["shape"]=shape,_["axis"]=1);
    }
};
}
List betabox34(List req,int n,int d){
    try{
        if(!std::numeric_limits<double>::is_iec559||FLT_EVAL_METHOD!=0||
           std::fegetround()!=FE_TONEAREST)throw Miss();
        volatile double tiny=std::numeric_limits<double>::min(),sub=tiny*.5;
        if(!(sub>0&&sub*2==tiny))throw Miss();
        NumericMatrix X=req["X"];
        CharacterVector l=req["lo"],h=req["hi"];
        auto lo=readvec(l),hi=readvec(h),pin=readvec(req["pin"]);
        if(X.nrow()!=n||X.ncol()!=d||lo.size()!=2||hi.size()!=2||
                pin.size()!=size_t(n))throw Miss();
        bv34::V Z(n*(d+1),B(1));
        for(int i=0;i<n;++i)for(int j=0;j<d;++j)Z[i*(d+1)+j]=B(X(i,j));
        bb34::Box box(lo,hi,Z,pin,n,d);
        box.wide=req.containsElementNamed("beta37") && as<bool>(req["beta37"]);
        return box.solve(l,h);
    }catch(const Miss&){return List::create();}
}
