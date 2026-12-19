// 9033. Both charts evaluate the actual likelihood. No dual probe grid.
// Included inside pn32, sharing its outward arithmetic and 9032 radial rule.
struct Radius33 {
    B logdet;
    std::vector<B> u;
    explicit Radius33(int m):u(m){}
};
inline B sq33(const B& v){ B s;arb_sqr(s,v,pr);fin(s);return s; }
inline B lower0(const B& v){return max32_radial(B(0),edge(v,false));}
inline B min33(const B& a,const B& b){return -max32_radial(-a,-b);}
// Interval triangular solve. Use the two positive endpoints separately
// to avoid an artificial zero in a very wide diagonal ball.
static Radius33 geom33(const std::vector<B>& box,const std::vector<B>& lo,
        const std::vector<B>& hi,int h,int m,int d,const std::vector<B>& Y,
        const B& jac,bool centre){
    Radius33 g(m);
    g.logdet=logb(jac);
    std::vector<B> y(d);
    for(int j=0;j<d;++j){
        int k=h+d+j*(j+1)/2+j;
        g.logdet=g.logdet+B(2)*logb(centre?box[k]:lo[k]);
    }
    for(int i=0;i<m;++i){
        B sum;
        for(int j=0;j<d;++j){
            B r=Y[d*i+j]-box[h+j];
            int k=h+d+j*(j+1)/2;
            for(int l=0;l<j;++l)r=r-box[k+l]*y[l];
            k+=j;
            y[j]=centre?r/box[k]:hull(r/lo[k],r/hi[k]);
            sum=sum+sq33(y[j]);
        }
        g.u[i]=centre?B(.5)*sum:lower0(B(.5)*sum);
    }
    return g;
}
// Weight chart, one variable per distinct observation, expressed in units
// of w (not w/D). The determinant is monotone in each individual weight.
static Radius33 group33(const std::vector<B>& box,const std::vector<B>& lo,
        int h,int m,int d,int n,const std::vector<B>& Q,const B& det2,
        const IntegerVector& count,bool centre){
    int D=d+1;
    Radius33 g(m);
    Mat M(D),inv(D),L(D);
    B total,small;
    for(int i=0;i<m;++i){
        B w=box[h+i]*B(count[i]),a=lo[h+i]*B(count[i]);
        total=total+w;small=small+a;
        for(int j=0;j<D;++j)for(int l=0;l<D;++l){
            B term=Q[D*i+j]*Q[D*i+l];
            arb_addmul(M.at(j,l),w,term,pr);
            if(!centre)arb_addmul(L.at(j,l),a,term,pr);
        }
    }
    g.logdet=logb(det2)-B(d)*logb(B(n))+
             (centre?logb(M.det())-logb(total):logb(L.det())-logb(small));
    if(!arb_mat_inv(inv.m,M.m,pr)){
        if(centre)throw Miss();
        return g; // zero lower radii
    }
    if(!arb_is_positive(total)){
        if(centre)throw Miss();
        return g;
    }
    for(int i=0;i<m;++i){
        B t;
        for(int j=0;j<D;++j)for(int l=0;l<D;++l)
            arb_addmul(t,inv.at(j,l),Q[D*i+j]*Q[D*i+l],pr);
        B u=B(.5*n)*(t-B(1)/total);
        g.u[i]=centre?u:lower0(u);
    }
    return g;
}
// The fixed-rule argument only needs a cofinal sequence of levels.
// A shifted parabola reduces cancellation for large shape parameters.
static B logA33(const Shape& th,const B& r,int lev){
    pos(r); if(th.f<3)return th.logA(r,0);
    bool have=false; B best;
    double a=arf_get_d(arb_midref(th.a.a),ARF_RND_NEAR);
    double de=arf_get_d(arb_midref(th.de.a),ARF_RND_NEAR);
    double rr=arf_get_d(arb_midref(r.a),ARF_RND_NEAR);
    double al=arf_get_d(arb_midref(th.al.a),ARF_RND_NEAR);
    double b=de+(a+.5*th.d)*al*std::max(0.,std::min(1.,rr));
    int rho=(b<2.25?1:(b<9?2:(b<36?4:8)));
    for(int j=0;;){
        try{
            B w=radial(th.f,th.a,th.v,th.de,th.al,r,th.d,j,rho,true).first;
            if(!have||mag_cmp(arb_radref(w.a),arb_radref(best.a))<0)best=w;
            have=true;
        }catch(const Miss&){}
        if(j>=lev || (j>0 && j>lev/2))break;
        j=(j==0?1:2*j);
    }
    if(!have)throw Miss();
    return best;
}
static List cell33(List req,int n,int d,int f,int h,int lev,
      const std::vector<B>& lo,const std::vector<B>& hi,
      const std::vector<B>& box,const std::vector<B>& mid){
    bool group=as<bool>(req["chart33"]),price=as<bool>(req["price"]);
    IntegerVector count=req["count"];
    int m=count.size(),s=0;
    if(m<1||m>n)stop("Invalid multiplicities.");
    for(int i:count){if(i<1||i>n)stop("Invalid multiplicity.");s+=i;}
    auto Q=readvec(req["design"]);
    if(s!=n||Q.size()!=size_t((d+int(group))*m)||
        box.size()!=size_t(h+(group?m:d*(d+3)/2)))stop("Chart dimensions.");
    B jac=rational(as<std::string>(req["jac"]));
    auto geom=[&](bool centre){
        const auto& z=centre?mid:box;
        return group?group33(z,lo,h,m,d,n,Q,jac,count,centre):
            geom33(z,lo,hi,h,m,d,Q,jac,centre);
    };
    const B p(.5*d),np=B(n)*p,half(.5),one(1),D(d+1),base=np*logb(B(2)*pib());
    List ans=List::create(_["lb"]=CharacterVector::create(NA_STRING),
        _["ub"]=CharacterVector::create(NA_STRING),_["radial"]=false);
    // The cheap envelope is valid on the full shape box. Reusing the
    // lower radius is rigorous because h'(u) > 0 at every finite u.
    bool detailed= f<3 || lev>=3;
    try{
        Radius33 g=geom(false);
        B J=base+B(n)*half*g.logdet,cheap=J;
        B ka=lo[0]+p;
        for(int i=0;i<m;++i){
            B w=p+half*D*logb((one+B(2)*g.u[i])/D)+one/B(970326);
            B t=p+ka*logb((lo[0]+g.u[i])/ka);
            cheap=cheap+B(count[i])*max32_radial(t,w);
        }
        ans["lb"]=endpt(cheap,false);
        if(detailed){
            Shape th(f,d,box);
            for(int i=0;i<m;++i){
                B r=one/(one+g.u[i]);
                J=J-B(count[i])*(th.k*logb(r)+logA33(th,r,lev));
            }
            ans["lb"]=endpt(max32_radial(cheap,J),false);
            ans["radial"]=true;
        }
    }catch(const Miss&){}
    if(price)try{
        Radius33 g=geom(true);
        Shape th(f,d,mid);
        B J=base+B(n)*half*g.logdet;
        for(int i=0;i<m;++i){
            B r=one/(one+g.u[i]);
            J=J-B(count[i])*(th.k*logb(r)+logA33(th,r,lev));
        }
        ans["ub"]=endpt(J,true);
    }catch(const Miss&){}
    return ans;
}
