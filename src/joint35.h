// Validated shape and geometry calculations on strict samples.
// The nonlinear iterations only select a feasible witness. See joint35.md.
#ifndef PRABHAKAR_JOINT35_H
#define PRABHAKAR_JOINT35_H
namespace j35 {
using namespace bv34;
inline B get(Mat& A,int i,int j) {B v;arb_set(v,A.at(i,j));fin(v);return v;}
inline B raw_mean(int f,const V& x){
    if(f==1)return x[0];
    if(f==2)return x[0]+x[1];
    B b=x[0]*x[2]+x[1];
    return x[0]*expb(lgb(b)-lgb(b+x[2]));
}
struct Jet {
    V g; Mat H; B value;
    explicit Jet(int m):g(m),H(m){}
};
struct Joint {
    const int n,d,D,f,h,m;
    V lo,hi,pin,Z;
    B shift;
    Joint(int n_,int d_,int f_,List req):n(n_),d(d_),D(d+1),f(f_),
          h(f==1?1:f==2?2:3),m(h+d*(d+3)/2),
          lo(readvec(req["lo"])),hi(readvec(req["hi"])),pin(readvec(req["pin"])),
          Z(n*D,B(1)) {
        NumericMatrix X=req["X"];
        if((f!=1 && f!=2 && f!=4) || X.nrow()!=n||X.ncol()!=d||
            lo.size()!=size_t(h)||hi.size()!=lo.size()||pin.size()!=size_t(n))
            throw Miss();
        for(int i=0;i<n;++i){
            pos(pin[i]);
            for(int j=0;j<d;++j){Z[i*D+j]=B(X(i,j));fin(Z[i*D+j]);}
        }
    }
    int diag(int i)const{return h+i*(i+3)/2+i;}
    V shape()const{
        V x(h);for(int i=0;i<h;++i)x[i]=hull(lo[i],hi[i]);return x;
    }
    // Bounded trace of all stationary geometries, in inverse Cholesky
    // coordinates. The reused beta helper is purely weighted linear algebra.
    V param(const V& w,const V& x){
        bb34::Box box(lo,hi,Z,pin,n,d);
        V y=box.param(w,B(1),B(1)),z(m);
        for(int i=0;i<h;++i)z[i]=x[i];
        for(int i=h;i<m;++i)z[i]=y[2+i-h];
        return z;
    }
    void whiten(const V& w){
        V z=param(w,lo);
        for(int j=d-1;j>=0;--j){
            int t=diag(j);
            shift=shift-B(n)*logb(z[t]);
            for(int i=0;i<n;++i){
                B v=-z[t+1];
                for(int k=0;k<=j;++k)arb_addmul(v,z[t-j+k],Z[i*D+k],pr);
                fin(v);Z[i*D+j]=v;
            }
        }
    }
    template<class Law>
    void accumulate(const V& x,Jet& a,Law& law,V* weights){
        const B N(n);
        a.value=shift+N*B(.5*d)*logb(B(2)*pib());
        for(int j=0;j<d;++j){
            int t=diag(j);pos(x[t]);
            a.value=a.value-N*logb(x[t]);
            a.g[t]=-N/x[t];arb_set(a.H.at(t,t),N/sq33(x[t]));
        }
        V R(m),J(m);
        for(int i=0;i<n;++i){
            B u;
            for(int j=0;j<d;++j){
                int t=diag(j);
                B v=-x[t+1];R[t+1]=B(-1);
                for(int k=0;k<=j;++k){
                    R[t-j+k]=Z[i*D+k];
                    arb_addmul(v,R[t-j+k],x[t-j+k],pr);
                }
                u=u+B(.5)*sq33(v);
                for(int k=t-j;k<=t+1;++k)J[k]=R[k]*v;
            }
            B G[4],C[4][4],y;
            law.row(u,y,G,C);
            a.value=a.value+y;
            if(weights){(*weights)[i]=point(G[h]);pos((*weights)[i]);}
            for(int k=0;k<h;++k){
                a.g[k]=a.g[k]+G[k];
                for(int j=0;j<=k;++j)arb_add(a.H.at(k,j),a.H.at(k,j),C[k][j],pr);
            }
            for(int j=0;j<d;++j){
                int t=diag(j);
                for(int k=t-j;k<=t+1;++k){
                    arb_addmul(a.g[k],G[h],J[k],pr);
                    for(int z=0;z<h;++z)arb_addmul(a.H.at(k,z),C[z][h],J[k],pr);
                    B factor=C[h][h]*J[k];
                    for(int z=h;z<=k;++z)arb_addmul(a.H.at(k,z),factor,J[z],pr);
                    B coeff=G[h]*R[k];
                    for(int z=t-j;z<=k;++z)arb_addmul(a.H.at(k,z),coeff,R[z],pr);
                }
            }
        }
        for(int j=0;j<m;++j)for(int k=0;k<j;++k)arb_set(a.H.at(k,j),a.H.at(j,k));
        fin(a.value);
    }
    void derive(const V& x,Jet& a,V* weights=nullptr){
        if(f==4){Ordinary law(x[0],x[1],x[2],d);accumulate(x,a,law,weights);}
        else {Closed law(f,x[0],f==1?B():x[1],d);accumulate(x,a,law,weights);}
    }
    // Every geometry minimizer in the shape box solves the geometry
    // score equations, including one on a shape boundary. Bound its
    // displacement from x by the interval mean-value theorem.
    bool restrict_box(const V& x,V& box,Jet& c,Jet& all){
        const int t=m-h;Mat A(t),I(t);
        V rhs(t),z=box;
        for(int i=0;i<t;++i){
            rhs[i]=c.g[i+h];
            for(int j=0;j<h;++j)arb_addmul(rhs[i],all.H.at(i+h,j),box[j]-x[j],pr);
            for(int j=0;j<t;++j)arb_set(A.at(i,j),all.H.at(i+h,j+h));
        }
        if(!arb_mat_inv(I.m,A.m,pr))return false;
        B before,after;
        for(int i=0;i<t;++i){
            int k=i+h;
            B v=x[k];
            for(int j=0;j<t;++j)arb_submul(v,I.at(i,j),rhs[j],pr);
            if(!arb_intersection(z[k],v,box[k],pr))throw Miss();
            z[k]=hull(z[k],x[k]);
            before=large(before,high(box[k])-low(box[k]));
            after=large(after,high(z[k])-low(z[k]));
        }
        if(!arb_lt(after,B(.7)*before))return false;
        box.swap(z);return true;
    }
    // Eliminate any certified positive definite principal block in the
    // integral Taylor form. Keep remaining shape coordinates in bounds.
    B schur(int mask,const V& x,const V& box,Jet& c,Mat& H){
        std::vector<int> F,S;
        for(int i=0;i<m;++i){
            if(i<h&&(mask&(1<<i)))S.push_back(i);else F.push_back(i);
        }
        const int t=int(F.size()),r=int(S.size());
        Mat A(t),I(t),L(t);
        for(int i=0;i<t;++i)for(int j=0;j<t;++j)arb_set(A.at(i,j),H.at(F[i],F[j]));
        if(!arb_mat_cho(L.m,A.m,pr)||!arb_mat_inv(I.m,A.m,pr))throw Miss();
        V w(t),ds(r);
        for(int i=0;i<t;++i)for(int j=0;j<t;++j)
            arb_addmul(w[i],I.at(i,j),c.g[F[j]],pr);
        B out;
        for(int i=0;i<t;++i)arb_submul(out,w[i],c.g[F[i]],pr);
        out=low(B(.5)*out);
        for(int i=0;i<r;++i)ds[i]=box[S[i]]-x[S[i]];
        for(int i=0;i<r;++i){
            int k=S[i];
            B g=c.g[k];
            V a(t);
            for(int j=0;j<t;++j){
                arb_submul(g,H.at(k,F[j]),w[j],pr);
                for(int b=0;b<t;++b)arb_addmul(a[j],I.at(j,b),H.at(F[b],k),pr);
            }
            B slope=g;
            for(int j=0;j<r;++j){
                int l=S[j];B v=get(H,k,l);
                for(int b=0;b<t;++b)arb_submul(v,H.at(l,F[b]),a[b],pr);
                slope=slope+B(.5)*v*ds[j];
            }
            // Evaluate the signed linear bound at both true endpoints.
            out=out+small(low(slope*(lo[k]-x[k])),low(slope*(hi[k]-x[k])));
        }
        return low(c.value+out);
    }
    void proposal(V& x,V& weights,int* side){
        auto clip=[&](int i){
            side[i]=0;
            if(!arb_gt(x[i],lo[i])){x[i]=lo[i];side[i]=-1;}
            else if(!arb_lt(x[i],hi[i])){x[i]=hi[i];side[i]=1;}
        };
        for(int i=0;i<h;++i)clip(i);
        B tol(1);arb_mul_2exp_si(tol,tol,-pr/2-6);
        for(int it=0;it<11;++it){
            Jet a(m);
            derive(x,a,&weights);
            Mat I(m);
            bool lock[3]={};
            for(int k=0;k<h;++k){
                B width=hi[k]-lo[k];
                lock[k]=arb_contains_zero(width) ||
                    (side[k]<0 && arb_is_positive(a.g[k]))||
                    (side[k]>0 && arb_is_negative(a.g[k]))||
                    arb_gt(ab(a.g[k]),B(2)*width*ab(get(a.H,k,k)));
                if(lock[k]){
                    for(int j=0;j<m;++j){arb_zero(a.H.at(k,j));arb_zero(a.H.at(j,k));}
                    arb_one(a.H.at(k,k));
                }
            }
            V step(m);
            for(int k=0;k<h;++k)if(lock[k]){
                step[k]=x[k]-(arb_is_negative(a.g[k])?hi[k]:lo[k]);
                a.g[k]=B();
            }
            if(!arb_mat_inv(I.m,a.H.m,pr))break;
            B norm;
            for(int i=0;i<m;++i){
                if(i>=h||!lock[i])for(int j=0;j<m;++j)arb_addmul(step[i],I.at(i,j),a.g[j],pr);
                norm=large(norm,ab(step[i]));
                x[i]=point(x[i]-step[i]);
                if(i<h)clip(i);
            }
            for(int i=0;i<d;++i)pos(x[diag(i)]);
            if(arb_lt(norm,tol))break;
        }
    }
    List vertex(CharacterVector ls,bool tight=false,bool robust=false){
        if(f>2)throw Miss();
        V w=enc35::trial(f,n,d,Z,lo,lo);
        B floor=tangent(f,n,d,Z,pin,lo[0],f==1?B():lo[1],w);
        B avg=raw_mean(f,lo);
        if(tight && f==2){
            V wl(n),wh(n),pin2(n);
            Closed law(f,lo[0],lo[1],d);
            enclose(f,n,d,Z,pin,lo,lo,law,wl,wh,robust);
            for(int j=0;j<n;++j)pin2[j]=low(wl[j]/avg);
            floor=large(floor,tangent(f,n,d,Z,pin2,lo[0],lo[1],w,&wh,robust));
        }
        CharacterVector W(n);
        for(int i=0;i<n;++i){
            B z=point(w[i]/avg);pos(z);W[i]=endpt(z,false);w[i]=z*avg;
        }
        Fit fit(n,d,B(1),B(1),Z,V(n,B(1)));
        fit.project(w,fit.q1,true);
        B p(.5*d),k=lo[0]+p,v=f==1?B():lo[1];
        B J=B(n)*(p*logb(B(2)*pib())+lgb(lo[0])-lgb(k)+B(.5)*fit.det);
        for(int i=0;i<n;++i){
            B t=B(1)+fit.q1[i]-fit.b;
            J=J+k*logb(t)-logb(B(1)-v+v*k/(lo[0]*t));
        }
        if(arb_gt(floor,J))throw Miss();
        return List::create(_["lb"]=endpt(floor,false),_["ub"]=endpt(J,true),
            _["weights"]=W,_["shape"]=ls,_["axis"]=1);
    }
    List solve(CharacterVector ls,CharacterVector hs,bool robust=false){
        V box0=shape(),l(n),u(n);
        if(f==4){
            Ordinary law(box0[0],box0[1],box0[2],d);
            enclose(f,n,d,Z,pin,lo,hi,law,l,u,robust);
        } else {
            Closed law(f,box0[0],f==1?B():box0[1],d);
            enclose(f,n,d,Z,pin,lo,hi,law,l,u,robust);
        }
        V w(n),wide(n);
        B rho;
        for(int i=0;i<n;++i){
            pos(l[i]);w[i]=point((l[i]+u[i])*B(.5));pos(w[i]);wide[i]=hull(l[i],u[i]);
            rho=large(rho,high((u[i]-l[i])/(u[i]+l[i])));
        }
        if(!arb_lt(rho,B(.48)))throw Miss();
        whiten(w);
        V box=param(wide,box0),x=param(w,box0);
        for(int i=0;i<m;++i)x[i]=point(x[i]);
        int side[3]={};
        proposal(x,w,side);
        CharacterVector W(n),shapeOut(h);
        for(int i=0;i<h;++i){
            if(side[i])shapeOut[i]=side[i]<0?ls[i]:hs[i];
            else{
                if(!arb_gt(x[i],lo[i])||!arb_lt(x[i],hi[i]))throw Miss();
                shapeOut[i]=endpt(x[i],false);
            }
        }
        // Exact dyadic weights are exported in the mean-one convention.
        // Re-enter RAW coordinates, also for irrational ordinary means.
        B avg=raw_mean(f,x);pos(avg);
        for(int i=0;i<n;++i){
            B normalized=point(w[i]/avg);pos(normalized);
            W[i]=endpt(normalized,false);
            w[i]=normalized*avg;
        }
        x=param(w,x);
        for(int i=0;i<m;++i)box[i]=hull(box[i],x[i]);
        Jet c(m); derive(x,c);
        B bound;bool found=false;int best=-1,passes=0;
        for(;;){
            Jet full(m);derive(box,full);
            for(int k=0;k<(1<<h);++k){
                try{
                    B lb=schur(k,x,box,c,full.H);
                    if(!found||arb_gt(lb,bound)){best=k;bound=lb;}
                    found=true;
                }catch(const Miss&){}
            }
            if(passes>=3 || (found&&arb_lt(c.value-bound,B(1.e-32))) ||
               !restrict_box(x,box,c,full))break;
            ++passes;
        }
        if(!found||arb_gt(bound,c.value))throw Miss();
        int axis=0; B merit;
        for(int i=0;i<h;++i){
            B loss=ab((hi[i]-lo[i])*c.g[i])+sq33(hi[i]-lo[i])*ab(get(c.H,i,i));
            if(arb_gt(loss,merit)){merit=loss;axis=i;}
        }
        return List::create(_["lb"]=endpt(bound,false),_["ub"]=endpt(c.value,true),
            _["weights"]=W,_["shape"]=shapeOut,_["axis"]=axis+1,
            _["rho"]=endpt(rho,true),_["box_steps"]=passes,_["mask"]=best);
    }
};
inline List interpolate35(List req,int n,int d,int f){
    V lo=readvec(req["lo"]),hi=readvec(req["hi"]),w=readvec(req["bounds"]);
    if((f!=1&&f!=2)||lo.size()!=size_t(f)||hi.size()!=size_t(f)||w.size()!=size_t(1<<f))throw Miss();
    B a=lo[0],p(.5*d),N(n);
    B s=high(N*sq33(hi[0]-a)*(bb34::tri(a)-bb34::tri(a+p)));
    Line z;int axis=1;
    if(f==1)z=line(w[0],w[1],s);
    else {
        Line v[2];B cost;
        for(int k=0;k<2;++k){
            if(req.containsElementNamed("trace36")&&as<bool>(req["trace36"])){
                const B one(1),A=k?hi[0]:a,l=lo[1],h=hi[1],c=p/A;
                B M=large(one/(one-h),c/(one+c*l));
                B H=sq33(M);
                // At t's minimizing raw geometry, y_i=1/(1+r_i), w_i=(1+c)y_i-1.
                // A*mean(w) = mean(lambda_i*(1-y_i)), from the scatter trace.
                // Bound this mean by the scalar maximum at y=1/(1+sqrt(1+e)).
                if(arb_le(l*sq33(c), B(2)+c)){
                    B z=sqp(one+h*(one+c)/(one-h)),E=(z-one)/((z+one)*A);
                    B mp=sq33(c/(one+l*c)), mm=sq33(one/(one-h));
                    B C=(mp+c*mm+large(B(),mp-mm)*E)/(one+c);
                    H=small(H,C);
                }
                v[k]=line(w[2*k],w[2*k+1],high(N*H*sq33(hi[1]-lo[1])));
            }else{
                B M=large(B(1)/(B(1)-hi[1]),p/((k?hi[0]:a)+p*lo[1]));
                v[k]=line(w[2*k],w[2*k+1],high(N*sq33(M*(hi[1]-lo[1]))));
            }
            cost=large(cost,v[k].cost);
        }
        z=line(v[0].lb,v[1].lb,s);
        if(arb_gt(cost,z.cost))axis=2;
    }
    return List::create(_["lb"]=endpt(z.lb,false),_["axis"]=axis);
}
}
static List joint35(List req,int n,int d){
    try{
        int f=as<int>(req["family"]);
        if(req.containsElementNamed("bounds"))return j35::interpolate35(req,n,d,f);
        j35::Joint a(n,d,f,req);
        if(req.containsElementNamed("tangent"))return a.vertex(req["lo"],req.containsElementNamed("tight36"),req.containsElementNamed("linked37"));
        return a.solve(req["lo"],req["hi"],req.containsElementNamed("linked37"));
    }catch(const Miss&){return List::create();}
}
#endif
