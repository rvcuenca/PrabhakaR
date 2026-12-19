// Included within namespace pnfix, after Ball and PNOrd.
// Uniform ordinary positive-delta kernel. See ordinary-box.md.
#ifndef PN_BOX_ORDINARY_H
#define PN_BOX_ORDINARY_H
struct BoxOrdinary {
    Ball k,one,p,wu,lpmin,lpmax,aa[3],dd[3],al[3];
    slong bits;
    bool point;
    std::unique_ptr<PNOrd> core,ext;
    struct Cap { Ball c,nu; };
    std::vector<Cap> caps[2];

    // Indices 0 and 2 minimize and maximize the Levy density, respectively.
    void logM(arb_ptr out,int i,arb_srcptr s) const {
        Ball b,v,t,m;
        arb_mul(b,aa[i],al[i],bits); arb_add(b,b,dd[i],bits);
        arb_log(m,aa[i],bits); arb_lgamma(v,b,bits); arb_add(m,m,v,bits);
        arb_add(t,b,al[i],bits); arb_lgamma(t,t,bits); arb_sub(m,m,t,bits);
        arb_add(t,aa[i],s,bits); arb_lgamma(out,t,bits);
        arb_lgamma(t,aa[i],bits); arb_sub(out,out,t,bits); arb_add(out,out,v,bits);
        arb_mul(t,al[i],s,bits); arb_add(t,t,b,bits); arb_lgamma(t,t,bits);
        arb_sub(out,out,t,bits); arb_submul(out,m,s,bits); fin(out);
    }
    // sup_{z>=0} z^nu exp(-z) |(r-z)^2-r|.
    // All breakpoints are dyadics. The mesh only chooses the partition.
    void supQ(arb_ptr out,arb_srcptr r,arb_srcptr nu) const {
        Ball l,u,z,m,a,b,t,c,d;
        arb_add_ui(t,nu,2,bits); arb_max(t,t,r,bits); arb_add_ui(t,t,8,bits);
        double top=directed(t,true,bits);
        demand(top<4096);
        int n=static_cast<int>(top*4)+8;
        arb_zero(out);
        for(int j=0;j<n;++j) {
            arb_set_d(l,j*.25); arb_set_d(u,(j+1)*.25);
            arb_max(z,l,nu,bits); arb_min(z,u,z,bits);
            if(arb_is_zero(nu)) arb_one(m); else arb_pow(m,z,nu,bits);
            arb_neg(c,z); arb_exp(c,c,bits); arb_mul(m,m,c,bits);
            // Convex quadratic with minimum -r at r.
            arb_sub(a,l,r,bits); arb_mul(a,a,a,bits); arb_sub(a,a,r,bits);
            arb_sub(b,u,r,bits); arb_mul(b,b,b,bits); arb_sub(b,b,r,bits);
            arb_max(c,a,b,bits);
            if(arb_le(l,r)&&arb_le(r,u)) arb_set(d,r);
            else { arb_min(d,a,b,bits); arb_neg(d,d); }
            arb_max(c,c,d,bits); arb_mul(c,c,m,bits); arb_max(out,out,c,bits);
        }
        // On this half-line the quadratic is nonnegative and <= z^2.
        arb_add_ui(t,nu,2,bits); demand(arb_ge(u,t));
        arb_sub(d,u,r,bits); arb_mul(d,d,d,bits); demand(arb_ge(d,r));
        arb_pow(c,u,t,bits); arb_neg(m,u); arb_exp(m,m,bits); arb_mul(c,c,m,bits);
        arb_max(out,out,c,bits); pos(out);
    }
    void cap(int j,arb_srcptr q) {
        Ball r,s,v,w,b,f,t;
        arb_add_ui(r,p,j,bits); demand(arb_le(q,r));
        // At q=1 the measure mass is bounded by its value at s=1/2.
        arb_set(s,q); if(arb_equal(q,one)) arb_mul_2exp_si(s,one,-1);
        arb_sub_ui(t,s,1,bits); arb_mul(t,t,s,bits); arb_abs(t,t); pos(t);
        logM(v,0,s); logM(w,2,s); arb_sub(b,w,v,bits);
        arb_abs(b,b); arb_div(b,b,t,bits);
        logM(v,0,q); logM(w,2,q); arb_max(f,v,w,bits); arb_exp(f,f,bits);
        Cap a;
        arb_sub(a.nu,r,q,bits); demand(arb_is_exact(a.nu));
        supQ(a.c,r,a.nu); arb_mul(a.c,a.c,b,bits); arb_mul(a.c,a.c,f,bits);
        bound(a.c,a.c,true,bits); caps[j].push_back(a);
    }
    BoxOrdinary(const double *lo,const double *hi,int d,slong prec):
        bits(std::max<slong>(384,prec)),point(true) {
        demand(1<=d && d<=64);
        arb_one(one); arb_set_d(p,.5*d);
        Ball box[3],q,t,v,w;
        for(int i=0;i<3;++i) {
            demand(std::isfinite(lo[i])&&std::isfinite(hi[i])&&
                   lo[i]>0 && lo[i]<=hi[i] && (i!=2 || hi[i]<1));
            auto b=i==0?aa:(i==1?dd:al);
            arb_set_d(b[0],i==1?lo[i]:hi[i]); arb_set_d(b[2],i==1?hi[i]:lo[i]);
            arb_add(t,b[0],b[2],bits); arb_mul_2exp_si(b[1],t,-1);
            demand(arb_is_exact(b[1]));
            arb_union(box[i],b[0],b[2],bits);
            point=point&&(lo[i]==hi[i]);
        }
        arb_add(k,aa[2],p,bits); demand(arb_is_exact(k));
        arb_div(wu,k,aa[2],bits); bound(wu,wu,true,bits);
        logM(v,0,p); logM(w,2,p); arb_min(lpmin,v,w,bits); arb_max(lpmax,v,w,bits);
        core.reset(new PNOrd(aa[1],dd[1],al[1],p,bits));
        if(point) return;
        // The shifted contour can use shape balls directly at u>40.
        try { ext.reset(new PNOrd(box[0],box[1],box[2],p,bits)); }
        catch(const std::range_error&) { ext.reset(); }
        for(int j=0;j<2;++j) {
            arb_add_ui(q,p,j,bits); cap(j,q);
            if(arb_gt(q,one)) { arb_mul_2exp_si(q,one,-1); cap(j,q); }
            arb_mul_2exp_si(q,aa[2],-1); arb_neg(q,q); cap(j,q);
            arb_mul_ui(q,q,3,bits); arb_mul_2exp_si(q,q,-1); cap(j,q);
        }
    }
    void expand(arb_ptr g,int j,arb_srcptr u) const {
        Ball b,t;
        arb_set(b,caps[j][0].c);
        if(arb_is_positive(u)) for(size_t i=1;i<caps[j].size();++i) {
            const Cap& c=caps[j][i];
            arb_pow(t,u,c.nu,bits); arb_div(t,c.c,t,bits); arb_min(b,b,t,bits);
        }
        fin(b); arb_add_error(g,b);
    }
    std::unique_ptr<MellinFallback> fallback;
    bool scalar(arb_ptr y,arb_srcptr u,bool wh) {
        bool ok=wh?core->weight(y,u):core->h(y,u);
        if(arb_is_zero(u)||(ok&&arb_rel_accuracy_bits(y)>32)) return ok;
        if(!fallback)fallback.reset(new MellinFallback(aa[1],dd[1],al[1],p,bits));
        Ball v;
        if(fallback->eval(v,u,wh)) { arb_set(y,v); return true; }
        return ok;
    }
    bool center(arb_ptr y,arb_srcptr u,bool wh) {
        Ball h,w,g,t;
        if(point) return scalar(y,u,wh);
        arb_set_ui(t,40);
        if(arb_gt(u,t)&&ext) {
            if(wh?ext->weight(y,u):ext->h(y,u)) return true;
        }
        if(!scalar(h,u,false))return false;
        arb_neg(h,h); arb_exp(g,h,bits);
        if(wh){
            if(!scalar(w,u,true))return false;
            arb_mul(w,w,g,bits); expand(w,1,u);
        }
        expand(g,0,u);
        if(!arb_is_positive(g))return false;
        if(wh)arb_div(y,w,g,bits);
        else {arb_log(y,g,bits); arb_neg(y,y);}
        return arb_is_finite(y);
    }
    void eval(arb_ptr y,arb_srcptr u,bool wh) {
        fin(u); demand(arb_is_exact(u)&&arb_is_nonnegative(u));
        Ball z,l,r,b;
        arb_add(b,u,k,bits); arb_div(l,k,b,bits); arb_set(r,wu);
        if(!wh){
            arb_div(l,u,k,bits); arb_log1p(l,l,bits); arb_mul(l,l,k,bits);
            arb_sub(l,l,lpmax,bits); arb_mul(r,wu,u,bits); arb_sub(r,r,lpmin,bits);
        }
        if(center(z,u,wh)){
            arb_max(l,l,z,bits); arb_min(r,r,z,bits);
        }
        bound(l,l,false,bits); bound(r,r,true,bits); demand(arb_le(l,r));
        arb_union(y,l,r,bits); fin(y);
        if(wh)pos(y);
    }
    void tail(arb_ptr U,arb_srcptr target) {
        Ball d,t;
        pos(target); arb_sub(d,k,target,bits); pos(d);
        arb_mul(t,k,target,bits); arb_div(d,t,d,bits);
        arb_add_ui(d,d,1,bits); bound(U,d,true,bits);
        arb_sub(d,k,target,bits); arb_mul(d,d,U,bits); demand(arb_gt(d,t));
    }
};
#endif
