// Ordinary stationary weights. Included once after ordinary_vertex.h.
// Each surviving box covers a subset of the possible global minimizers.
// An empty intersection is a proof. A numerical refusal never is.
#ifndef PRABHAKAR_STATIONARY38_H
#define PRABHAKAR_STATIONARY38_H
namespace vx {
struct Cover38 {
    Solver &s;
    int n,d,steps;
    Radial R;
    std::vector<I> Z;
    bv::wt::Radius radius;
    V low,high;
    double ml,mh,limit;
    struct Leaf { V l,h; double lower; };
    std::vector<Leaf> leaves;
    double best=INFINITY;
    V bestL,bestH;
    int nodes=0,empty=0,sweeps=0,capped=0,linked=0;
    int maxnodes,maxsweeps;
    Cover38(Solver& solver,const B *t,int budget,double tol):
        s(solver),n(s.n),d(s.d),steps(budget),R(t[0],t[1],t[2],d,true),
        Z(s.Z),radius(n,d,Z),low(n),high(n) {
        // Translate before interval LDL. Each represented translation
        // preserves every leverage. It need not be an accurate center.
        V col(n);
        for(int j=0;j<d;++j){
            std::copy(s.X.begin()+j*n,s.X.begin()+(j+1)*n,col.begin());
            std::nth_element(col.begin(),col.begin()+n/2,col.end());
            for(int i=0;i<n;++i)Z[i*(d+1)+j]=I(s.X[n*j+i])-col[n/2];
        }
        B w0=mul(divi(R.k,R.m),expb(sub(lg(R.beta),lg(plus(R.beta,R.al)))));
        ml=down(mul(divi(R.a,R.k),w0));mh=up(w0);
        limit=std::sqrt((n>128?tol:std::min(tol,1.e-12))/(n*(d+1)));
        maxnodes=n<=32?1535:(n<=64?383:(n<=128?63:7));
        maxsweeps=n<=32?9000:(n<=64?4000:(n<=128?1600:std::max(160,60000/n)));
    }
    // Directed relative half-width, also used for the final hull.
    static double width(const V& l,const V& h,int& index){
        double rho=0;index=0;
        for(size_t j=0;j<l.size();++j){
            double z=((I(h[j])-l[j])/(I(h[j])+l[j])).h;
            if(z>rho){rho=z;index=int(j);}
        }
        return std::min(1.,rho);
    }
    void exact_limits(const V& l,const V& h){
        Vec v(n),q(n);
        for(int i=0;i<n;++i)v[i]=real(l[i]);
        s.G->solve(v,q);
        double ub=std::min(up(s.G->b),(I(.5)/ml).h);
        for(int i=0;i<n;++i)high[i]=up(q[i]);
        for(int i=0;i<n;++i)v[i]=real(h[i]);
        s.G->solve(v,q);
        double lb=std::max(down(s.G->b),(I(.5)/mh).l);
        for(int i=0;i<n;++i){
            high[i]=(I(high[i])-lb).h;
            low[i]=std::max(0.,(I(down(q[i]))-ub).l);
        }
    }
    // Pairwise contraction for a large vertex. Compute each symmetric
    // cross product once. The scalar mean multipliers suffice here.
    static double gain(double x){
        return std::max(0.,x*(1.-1.e-11)-1.e-200);
    }
    void pairs(const V& l,const V& h,I x,I y){
        radius.A.form(l,true);radius.B.form(h,false);
        I c(.5*n);
        I sl(std::max(x.l,(I(n)*ml).l)),sh(std::min(y.h,(I(n)*mh).h));
        I mid=(sl+sh)*.5, mlambda=c/(sl*sh), ulambda=c/(mid*mid);
        I bl=c/sh,bh=c/sl;
        I baseL=mlambda*(x-sl)-bh,baseU=ulambda*(y-mid)-c/mid;
        V gap(n),ratio(n),gu(n),gl(n);
        for(int i=0;i<n;++i){
            gap[i]=std::max(0.,bv::dn(h[i]-l[i]));
            ratio[i]=std::max(0.,bv::dn(l[i]/h[i]));
        }
        for(int i=0;i<n;++i){
            double u=0,t=0;
            for(int j=0;j<i;++j){
                double a=radius.A.cross(i,j);
                double b=std::min(mlambda.l,radius.B.cross(i,j));
                u+=std::min(ulambda.l,a*ratio[j])*gap[j];
                gu[j]+=std::min(ulambda.l,a*ratio[i])*gap[i];
                t+=b*gap[j];gl[j]+=b*gap[i];
            }
            gu[i]+=u+std::min(ulambda.l,radius.A.cross(i,i)*ratio[i])*gap[i];
            gl[i]+=t+std::min(mlambda.l,radius.B.cross(i,i))*gap[i];
        }
        for(int i=0;i<n;++i){
            low[i]=std::max(0.,(I(radius.B.q[i])+std::max(-bh.h,(baseL+gain(gl[i])).l)).l);
            high[i]=(I(radius.A.q[i])+std::min(-bl.l,(baseU-gain(gu[i])).h)).h;
        }
    }
    // Detect loss of relative precision in the two interval LDL solves.
    // This selects a proof path, never a substitution for its bounds.
    bool wide(const bv::wt::Leverage& form) const {
        for(int j=0;j<n;++j){
            double a=0;
            for(int m=0;m<=d;++m)a=std::max(a,std::abs(form.y[j*(d+1)+m]));
            if(form.err[j]>1.e-7*a)return true;
        }
        return false;
    }
    bool contract(V& l,V& h,int& k,double& rho){
        double last=INFINITY;bool refine=false;
        const int rounds=n>128?maxsweeps:steps;
        for(int it=0;it<rounds && sweeps<maxsweeps;++it){
            ++sweeps;
            I x,y;
            for(int i=0;i<n;++i){x=x+l[i];y=y+h[i];}
            if(x.l>(I(n)*mh).h || y.h<(I(n)*ml).l)return false;
            try {
                if(n>128)pairs(l,h,x,y);
                else if(refine && it>=6 && it%8!=0)exact_limits(l,h);
                else{
                    radius.limits(l,h,ml,mh,low,high);
                    refine=wide(radius.A)||wide(radius.B);
                }
            }
            catch(int){exact_limits(l,h);}
            for(int i=0;i<n;++i){
                if(low[i]>high[i])return false;
                I a=R.W(high[i]),b=R.W(low[i]);
                chk(a.l<=a.h && b.l<=b.h && a.h>0 && b.h>0,83);
                l[i]=std::max(l[i],a.l);h[i]=std::min(h[i],b.h);
                if(l[i]>h[i])return false;
            }
            rho=width(l,h,k);
            if(rho<=limit || (it>=5 && rho>=last*.997)){
                if((n>128 || refine) && rho>limit && it<12){last=rho;continue;}
                break;
            }
            last=rho;
        }
        return true;
    }
    // Price the actual midpoint (always feasible) and bound the regret
    // conditional on a minimizing stationary vector being in this box.
    double price(const V& l,const V& h){
        Vec v(n),q(n),lo(n),hi(n);
        B rho=real(0);
        for(int i=0;i<n;++i){
            lo[i]=real(l[i]);hi[i]=real(h[i]);
            B sum=plus(lo[i],hi[i]);
            v[i]=mul(sum,real(.5));
            rho=vmax(rho,divi(sub(hi[i],lo[i]),sum));
        }
        s.G->solve(v,q,true);
        B risk=vmin(regret(rho,n,d),quadratic(*s.G,lo,hi,rho));
        B total=mul(real(n),plus(mul(R.p,loga(pi2())),mul(real(.5),s.G->ld)));
        for(int i=0;i<n;++i)total=plus(total,R.price(vmax(real(0),sub(q[i],s.G->b)),true));
        double u=up(total),a=down(sub(total,risk));
        chk(std::isfinite(a)&&std::isfinite(u)&&a<=u,62);
        if(u<best){
            for(int i=0;i<n;++i)chk(arb_is_exact(v[i]),89);
            best=u;bestL=l;bestH=h;
        }
        return a;
    }
    // Branch on a true radius and propagate the split to other rows
    // using the common Mahalanobis metric. On refusal, split w_k alone.
    bool propagate(const V& l,const V& h,int k,V& right,V& left){
        double t=std::sqrt(std::max(low[k],.001))*std::sqrt(high[k]);
        if(!(t>0 && t<1.e90))return false;
        double mid=std::sqrt(l[k])*std::sqrt(h[k]);
        double b=low[k],e=high[k];
        for(int j=0;j<10;++j){
            I y=R.W(t);
            if(y.l>mid)b=t;
            else if(y.h<mid)e=t;
            else break;
            t=b>0?std::sqrt(b)*std::sqrt(e):.5*e;
        }
        if(!(t>0 && t<1.e90))return false;
        I q=R.W(t);
        if(!(q.l>l[k] && q.h<h[k]))return false;
        auto& A=radius.A;
        A.form(l,true);
        for(int j=0;j<n;++j){
            if(j==k){right[j]=q.l;left[j]=q.h;continue;}
            I diff;
            for(int m=0;m<=d;++m){
                I y=I(A.y[k*(d+1)+m])+I(0,A.err[k]);
                I z=I(A.y[j*(d+1)+m])+I(0,A.err[j]);
                diff=diff+(y-z)*(y-z);
            }
            double u=(I(.5*n)*diff).h;
            double ratio=std::max(1.e-14,std::sqrt(u/t));
            if(!(ratio>0 && ratio<1.e30))continue;
            double hi=((I(1)+ratio)*t+(I(1)+I(1)/ratio)*u).h;
            if(hi<1.e99)right[j]=std::max(l[j],R.W(hi).l);
            if(ratio<1){
                double lo=((I(1)-ratio)*t-(I(1)/ratio-I(1))*u).l;
                if(lo>0)left[j]=std::min(h[j],R.W(lo).h);
            }
        }
        return true;
    }
    void visit(V l,V h,int depth,double inherited){
        ++nodes;
        int k=0;
        double rho=width(l,h,k);
        if(!contract(l,h,k,rho)){++empty;return;}
        bool room=nodes+depth+2<=maxnodes && sweeps<maxsweeps && depth<44;
        bool split=room && rho>std::max(limit,1.e-6);
        double mid=std::sqrt(l[k])*std::sqrt(h[k]);
        split=split && l[k]<mid && mid<h[k];
        double floor=inherited;
        if(!split || rho<.35 || depth==0){
            floor=std::max(floor,price(l,h));
            if(floor>best || (best-floor<=1.e-9 && rho<.01))split=false;
        }
        if(!split){
            if(!room && rho>limit)++capped;
            leaves.push_back({std::move(l),std::move(h),floor});
            return;
        }
        // The children cover both stationary alternatives. Try higher
        // weights first. A later exception cancels the entire cover.
        V right=l,left=h;
        bool coupled=false;
        if(n<=128 && rho>.02){
            try{coupled=propagate(l,h,k,right,left);}catch(int){}
        }
        if(!coupled){
            right=l;left=h;right[k]=mid;left[k]=mid;
        }else ++linked;
        auto child=[&](V& a,V& b){
            for(int j=0;j<n;++j)if(a[j]>b[j]){++nodes;++empty;return;}
            visit(std::move(a),std::move(b),depth+1,floor);
        };
        child(right,h);child(l,left);
    }
    void run(double *out,double *lo,double *hi,bool prior){
        V l(n),h(n);
        if(prior){
            best=out[1];
            bestL=l=V(lo,lo+n);bestH=h=V(hi,hi+n);
        }else{
            B w0=mul(divi(R.k,R.m),expb(sub(lg(R.beta),lg(plus(R.beta,R.al)))));
            for(int i=0;i<n;++i){
                l[i]=(I(s.L[i])*down(w0)).l;h[i]=mh;
                chk(l[i]>0&&l[i]<=h[i],60);
            }
        }
        int k;
        double start=prior?out[3]:width(l,h,k);
        visit(l,h,0,prior?out[0]:-INFINITY);
        V hullL(n,INFINITY),hullH(n,0.);
        double floor=INFINITY;
        for(const auto& f:leaves)if(f.lower<=best){
            floor=std::min(floor,f.lower);
            for(int i=0;i<n;++i){
                hullL[i]=std::min(hullL[i],f.l[i]);
                hullH[i]=std::max(hullH[i],f.h[i]);
            }
        }
        chk(std::isfinite(floor)&&std::isfinite(best)&&floor<=best,62);
        double rho=width(hullL,hullH,k);
        double gap=(I(best)-floor).h;
        std::copy(bestL.begin(),bestL.end(),lo);
        std::copy(bestH.begin(),bestH.end(),hi);
        out[0]=floor;out[1]=best;out[2]=(prior?out[2]:0)+sweeps;
        out[3]=prior?std::min(rho,start):rho;out[4]=gap;
        out[5]=nodes;out[6]=empty;out[7]=double(leaves.size());out[8]=sweeps;
        out[9]=start;out[10]=linked;out[11]=capped;
    }
};
static void solve38(Solver& s,double a,double r,double al,int it,double tol,
                   double* out,double* lo,double* hi,const B* physical){
    Solver::platform();pr=s.bits;
    B t[3]={physical?physical[0]:real(a),physical?physical[1]:mul(real(r),real(al)),
            physical?physical[2]:real(al)};
    bool prior=false;
    try{
        s.solve(a,r,al,it,tol,out,lo,hi,physical,!physical||s.n<=128);
        prior=true;
        out[9]=out[3];
        if(out[1]-out[0]<=1.e-7)return;
    }catch(const pnfix::Refusal&){}catch(int){}
    try{
        Cover38 c(s,t,it,tol);
        c.run(out,lo,hi,prior);
    }catch(...){
        if(!prior)throw;
        out[11]=-1;
    }
}
}
extern "C" int pn_price38(void*x,arb_srcptr a,arb_srcptr de,arb_srcptr al,
                           double*out,double*lo,double*hi) noexcept {
    try{
        auto s=static_cast<vx::Solver*>(x);
        pnfix::Ball t[3];arb_set(t[0],a);arb_set(t[1],de);arb_set(t[2],al);
        vx::solve38(*s,0,0,0,s->n>128?240:640,1.e-9,out,lo,hi,t);
        return 0;
    }catch(...){return 1;}
}
extern "C" int pn_vx_solve38(void*x,double a,double r,double t,int steps,double tol,double*out) noexcept{
    try{
        auto s=static_cast<vx::Solver*>(x);double price[12]={};
        std::vector<double> lo(s->n),hi(s->n);
        vx::solve38(*s,a,r,t,steps,tol,price,lo.data(),hi.data(),nullptr);
        std::copy(price,price+5,out);return 0;
    }catch(int e){return e;}catch(...){return 92;}
}
#endif
