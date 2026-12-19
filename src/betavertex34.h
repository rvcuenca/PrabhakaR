// Strict samples only. The R caller supplies a uniform stationary
// weight floor. Everything below uses the raw beta scatter.
namespace bv34 {
using V=std::vector<B>;
inline B low(const B& x){return edge(x,false);}
inline B high(const B& x){return edge(x,true);}
inline B small(const B& x,const B& y){return min33(x,y);}
inline B large(const B& x,const B& y){return max32_radial(x,y);}
inline B ab(const B& x){B z;arb_abs(z,x);return z;}
inline B psi(const B& x){B z;arb_digamma(z,x,pr);fin(z);return z;}
inline B point(const B& x){B y;fin(x);arb_get_mid_arb(y,x);return y;}
inline B M(const B& k,const B& b,const B& u){
    B s;arb_hypgeom_1f1(s,k,b,-u,0,pr);pos(s);return s;
}
struct Fit {
    const int n,d,D;
    const B a,de,k,c;
    const V& Z;
    V l,h,q1,q2,Y;
    B det,b;
    int sweeps=0;
    Fit(int n_,int d_,const B& a_,const B& de_,const V& Z_,const V& pin):
        n(n_),d(d_),D(d+1),a(a_),de(de_),k(a+B(.5*d)),c(k+de),
        Z(Z_),l(n),h(n),q1(n),q2(n),Y(n*D) {
        for(int i=0;i<n;++i){
            l[i]=low(pin[i]*a/(a+de)); h[i]=high(k/c);
            pos(l[i]);if(arb_gt(l[i],h[i]))throw Miss();
        }
    }
    // A=sum w_i z_i z_i'. q_i=n z_i' inv(A) z_i/2, b=n/(2 sum w_i).
    void project(const V& w,V& q,bool full){
        Mat A(D),S(D);
        for(int i=0;i<n;++i)for(int j=0;j<D;++j){
            B t=w[i]*Z[i*D+j];
            for(int r=0;r<=j;++r)arb_addmul(A.at(j,r),t,Z[i*D+r],pr);
        }
        for(int j=0;j<D;++j)for(int r=0;r<j;++r)arb_set(A.at(r,j),A.at(j,r));
        B total;arb_set(total,A.at(d,d));pos(total);
        b=B(.5*n)/total;
        if(full)det=logb(A.det())-logb(total)-B(d)*logb(B(n));
        if(!arb_mat_inv(S.m,A.m,pr))throw Miss();
        for(int i=0;i<n;++i){
            int t=i*D;
            B y;
            for(int j=0;j<D;++j){
                B& f=Y[t+j];
                arb_zero(f);
                for(int r=0;r<D;++r)arb_addmul(f,S.at(j,r),Z[t+r],pr);
                arb_addmul(y,f,Z[t+j],pr);
            }
            q[i]=B(.5*n)*y;pos(q[i]);
        }
    }
    // Directed binary endpoints of the positive recursion in beta-proof.md.
    // The recursion is increasing in k, decreasing in de and u for W.
    static double directed(const B& z,bool up){
        B t=edge(z,up);
        double v=arf_get_d(arb_midref(t.a),up?ARF_RND_CEIL:ARF_RND_FLOOR);
        if(!(v>=0&&v<=1.e100))throw Miss();
        return v;
    }
    static double rat(double K,double D0,double u,bool up){
        for(int N=8;N<=2048;N*=2){
            double l=D0/(K+D0+N),r=1;
            for(int j=N-1;j>0;--j){
                double x=D0+u*l,y=D0+u*r;
                l=x/(K+j+x);
                r=y/(K+j+y);
            }
            double lo=K/(K+D0+u*r),hi=K/(K+D0+u*l);
            if(!(lo>0&&hi>0&&lo<2&&hi<2))throw Miss();
            if(hi-lo<=lo*1.e-9||N==2048)
                return up?hi*(1.+1.e-10):lo*(1.-1.e-10);
        }
        throw Miss();
    }
    B width(){
        B r;
        for(int i=0;i<n;++i)r=large(r,high((h[i]-l[i])/(h[i]+l[i])));
        return high(r);
    }
    void contract(){
        double kl=directed(k,false),kh=directed(k,true);
        double dl=directed(de,false),dh=directed(de,true);
        B b0=low(B(.5)*c/k),b1=high(B(.5)*c/a);
        B old(1);
        for(int j=0;j<480;++j){
            ++sweeps;
            project(l,q1,false);B H=small(b1,high(b));
            project(h,q2,false);B L=large(b0,low(b));
            if(arb_gt(L,H))throw Miss();
            for(int i=0;i<n;++i){
                double x=directed(large(B(0),high(q1[i]-L)),true);
                double y=directed(large(B(0),low(q2[i]-H)),false);
                if(x<y)throw Miss();
                l[i]=low(large(l[i],B(rat(kl,dh,x,false))));
                h[i]=high(small(h[i],B(rat(kh,dl,y,true))));
                if(arb_gt(l[i],h[i]))throw Miss();
            }
            B r=width();
            if(arb_lt(r,B(2.e-8))||(j>60&&arb_gt(r,old*B(.99999))))break;
            old=r;
        }
    }
    // One Newton inclusion on all roots in [l,h]. The inverse is at most
    // D(D+1)/2 square by exploiting the low-rank moment representation.
    void newton(const V& w,const B& rho){
        int m=D*(D+1)/2;
        Mat K(m),inv(m);
        V U(m*n),Vt(m*n),f(n),v(m),s(m);
        B one(1),nh(.5*n),factor=(rho*rho)/(one-rho);
        for(int i=0;i<n;++i){
            int off=i*D,jj=i*m;
            B u=q1[i]-b;
            B F0=M(k,c,u);
            B F1=k*M(k+one,c+one,u)/(c*F0);
            B F2=k*(k+one)*M(k+B(2),c+B(2),u)/(c*(c+one)*F0);
            B var=F2-F1*F1;
            B t=q1[i]+b, e=high((ab(var)*t*factor+B(.125)*sq33(t*rho/(one-rho)))/w[i]);
            f[i]=(F1-w[i])/w[i];
            arb_add_error(f[i],e);
            int r=0;
            for(int j=0;j<D;++j)for(int z=0;z<=j;++z,++r){
                Vt[jj+r]=w[i]*Z[off+j]*Z[off+z];
                B y=nh*B(j==z?1:2)*Y[off+j]*Y[off+z];
                if(z==d)y=y-b*b/nh;
                U[jj+r]=var*y/w[i];
                arb_addmul(v[r],Vt[jj+r],f[i],pr);
            }
        }
        arb_mat_one(K.m);
        for(int i=0;i<n;++i)for(int j=0;j<m;++j)for(int z=0;z<m;++z)
            arb_submul(K.at(j,z),Vt[i*m+j],U[i*m+z],pr);
        if(!arb_mat_inv(inv.m,K.m,pr))throw Miss();
        for(int j=0;j<m;++j)for(int z=0;z<m;++z)
            arb_addmul(s[j],inv.at(j,z),v[z],pr);
        for(int i=0;i<n;++i){
            B g=f[i];
            for(int j=0;j<m;++j)arb_addmul(g,U[i*m+j],s[j],pr);
            B y=w[i]*(one+g);
            l[i]=low(large(l[i],low(y)));
            h[i]=high(small(h[i],high(y)));
            if(arb_gt(l[i],h[i]))throw Miss();
        }
    }
    List solve(){
        contract();
        V w(n);
        B one(1),rho;
        int steps=0;
        for(int step=0;;++step){
            rho=B(0);
            for(int i=0;i<n;++i){
                w[i]=low(point((l[i]+h[i])*B(.5)));pos(w[i]);
                rho=large(rho,large(high(one-l[i]/w[i]),high(h[i]/w[i]-one)));
            }
            if(!arb_lt(rho,one))throw Miss();
            project(w,q1,true);
            B tol(1);arb_mul_2exp_si(tol,tol,-pr/2);
            if(step>=8||arb_lt(rho,tol)||arb_gt(rho,B(.05)))break;
            newton(w,rho);++steps;
            if(!arb_lt(width(),rho*B(.9)))break;
        }
        B constant=B(.5*d)*logb(B(2)*pib())+lgb(a)-lgb(a+de)-lgb(k)+lgb(c);
        B J=B(n)*(constant+B(.5)*det);
        CharacterVector W(n);
        for(int i=0;i<n;++i){
            J=J-logb(M(k,c,q1[i]-b));
            W[i]=endpt(w[i],false);
        }
        B risk=B(-.5*n*D)*(rho+logb(one-rho));
        return List::create(_["lb"]=endpt(J-risk,false),_["ub"]=endpt(J,true),
                      _["weights"]=W,_["sweeps"]=sweeps,_["newton"]=steps,
                      _["rho"]=endpt(rho,true));
    }
};
}
namespace bv34 {
// If H bounds the profile's upper curvature, a lower chord on the unit
// segment is L(1-t)+Rt-s t(1-t)/2, s=H*width^2. Support it by a tangent.
// Return its floor and the interpolation cost used solely to select a split.
struct Line { B lb,cost; };
inline Line line(B L,B R,const B& s){
    B half(.5),one(1);
    L=low(L);R=low(R);
    if(arb_is_zero(s))return {low(small(L,R)),B(0)};
    pos(s);
    B t=point(large(B(0),small(one,half+(L-R)/s)));
    B y=low(small(L-half*s*t*t,R-half*s*sq33(one-t)));
    return {y,high(small(L,R)-y)};
}
inline B r(const B& n,const B& l,const B& h,const B& D){
    // Trigamma difference at (l,D). Eight positive terms and an
    // upper integral from index seven for the remaining decreasing tail.
    B one(1),x=l+B(7),H=one/x-one/(x+D);
    for(int j=0;j<8;++j){
        x=l+B(j);
        H=H+one/sq33(x)-one/sq33(x+D);
    }
    return high(n*H*sq33(h-l));
}
List interpolate(List req,int n,int d){
    auto lo=readvec(req["lo"]),hi=readvec(req["hi"]),L=readvec(req["bounds"]);
    if(lo.size()!=2||hi.size()!=2||L.size()!=4)throw Miss();
    Line v[2];B cost;
    for(int j=0;j<2;++j){
        v[j]=line(L[2*j],L[2*j+1],r(B(n),lo[1],hi[1],j?hi[0]:lo[0]));
        if(arb_le(hi[1],B(1))){
            B a=j?hi[0]:lo[0],p(.5*d),x=a+lo[1];
            B H=B(n)*hi[1]*(psi(x+p)-psi(x)+B(1)/(a+p));
            B s=high(H*sq33(logb(hi[1]/lo[1])));
            Line alt=line(L[2*j],L[2*j+1],s);
            if(arb_gt(alt.lb,v[j].lb))v[j]=alt;
        }
        cost=large(cost,v[j].cost);
    }
    Line w=line(v[0].lb,v[1].lb,r(B(n),lo[0],hi[0],hi[1]));
    return List::create(_["lb"]=endpt(w.lb,false),_["axis"]=arb_gt(w.cost,cost)?1:2);
}
}
List vertex34(List req,int n,int d){
    try{
        if(req.containsElementNamed("bounds"))return bv34::interpolate(req,n,d);
        if(!std::numeric_limits<double>::is_iec559||FLT_EVAL_METHOD!=0||
           std::fegetround()!=FE_TONEAREST)throw Miss();
        volatile double tiny=std::numeric_limits<double>::min(),sub=tiny*.5;
        if(!(sub>0&&sub*2==tiny))throw Miss();
        NumericMatrix X=req["X"];
        auto A=readvec(req["shape"]),pin=readvec(req["pin"]);
        if(X.nrow()!=n||X.ncol()!=d||A.size()!=2||pin.size()!=size_t(n))throw Miss();
        bv34::V Z(n*(d+1),B(1));
        for(int i=0;i<n;++i)for(int j=0;j<d;++j)Z[i*(d+1)+j]=B(X(i,j));
        bv34::Fit f(n,d,A[0],A[1],Z,pin);
        return f.solve();
    }catch(const Miss&){return List::create();}
}
