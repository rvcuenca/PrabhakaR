// Fourier inversion for ordinary and beta mixtures. All truncation and
// alias-correction errors below are absolute bounds on probabilities.
namespace prabhakar { namespace { namespace pq_fourier {
using moments::Law;
using Time = Clock::time_point;
using CP = Box<acb_poly_struct,acb_poly_init,acb_poly_clear>;

struct Table {
    const int L, p, k;
    const Time deadline;
    CP poly;
    P left, right;
    A pi, h, a, step, half, right_order, left_order;
    A spectral, left_error, right_error;
    Table(int period_half, int bits, int terms, Time stop):
        L(period_half),p(bits),k(terms),deadline(stop) {}

    // Sum alternating images j=1,2,... of exp(-v*j*L). Remainders,
    // unsigned, use 1/(exp(v*L)-1) in place of 1/(exp(v*L)+1).
    bool geometric(A& coeff,const A& v,bool error) const {
        A denom;
        arb_mul_ui(denom,v,L,p);
        if(error) arb_expm1(denom,denom,p);
        else {arb_exp(denom,denom,p); arb_add_ui(denom,denom,1,p);}
        if(!arb_is_positive(denom)) return false;
        arb_div(coeff,coeff,denom,p);
        return arb_is_finite(coeff);
    }

    // W=G_h/S, z=u/E[S]. Conditional integration of the first k terms
    // of exp(-v) on [0,z*S] gives F_W(z) with absolute error bounded
    // by the integrated kth term. All moments here are positive.
    //
    // For the opposite images use an independent S' of shape
    // (a+k,b+k,alpha). Then S = S' product_{j<k} B_j in distribution,
    // by the Mellin transforms near zero. B_j equals one with probability
    // alpha*(a+j)/(b+j), and is Beta(a+j,1) otherwise. Write w_j for
    // the latter probability. The sum of -log B_j has survival
    // sum c_j exp(-(a+j)t) for t>=0, by distinct exponential rates,
    // c_j=w_j product_{i!=j}(1+w_i*(a+j)/(i-j)).
    // Taking V=G_h/S', extend that formula to t=log(z/V) for all V.
    // Multiplying c_j by E[V^(a+j)] and cancelling the finite gamma
    // ratios gives the coefficients below, including exact zeros.
    // The extension only differs when V>z. Its integrated error is
    // <= (1+sum |c_j|)*E[V^r]*z^-r, r=a+k-1/2. Indeed on V>z,
    // 1 and (V/z)^(a+j) are both bounded by (V/z)^r. Also sum |c_j|
    // <= (2*(a+2k))^(k-1)/(k-1)! by bounding each numerator by a+2k
    // and summing the reciprocals of j!*(k-1-j)!.
    bool aliases(const Law& m,const A& alpha,const A& b,const A& pref) {
        Q delta,q;
        fmpq_mul(q,m.a,m.alpha); fmpq_sub(delta,m.b,q);
        A g,common,t,v,w,r;
        arb_add(g,h,a,p);
        arb_gamma(common,g,p); arb_mul(common,common,pref,p);
        for(int j=0;j<=k;++j){
            if(!(j%16) && Clock::now()>=deadline) return false;
            arb_add_ui(v,h,j,p);
            arb_mul(t,v,alpha,p); arb_add(t,t,b,p);
            arb_rgamma(t,t,p); arb_mul(t,t,common,p); arb_div(t,t,v,p);
            if(!geometric(t,v,j==k)) return false;
            if(j==k) {
                arb_set(left_error,t);
                arb_set(left_order,v);
                break;
            }
            if(j%2) arb_neg(t,t);
            arb_poly_set_coeff_arb(left,j,t);
            fmpq_mul_ui(q,m.alpha,j); fmpq_sub(q,delta,q);
            large_ray_rgamma(t,q,j,pi,p);
            arb_add_ui(v,a,j,p);
            arb_mul(t,t,common,p); arb_div(t,t,v,p);
            if(!geometric(t,v,false)) return false;
            if(j%2) arb_neg(t,t);
            arb_poly_set_coeff_arb(right,j,t);
            arb_add_ui(t,g,j,p); arb_mul(common,common,t,p);
            arb_div_ui(common,common,j+1,p);
        }
        arb_add_ui(t,a,2*k,p); arb_mul_2exp_si(t,t,1);
        arb_pow_ui(t,t,k-1,p); arb_fac_ui(w,k-1,p); arb_div(t,t,w,p);
        arb_add_ui(right_error,t,1,p);
        arb_add_ui(v,a,k,p); arb_sub(r,v,half,p);
        arb_set(right_order,r);
        arb_rgamma(v,v,p); arb_mul(right_error,right_error,v,p);
        arb_add(t,h,r,p); arb_gamma(t,t,p); arb_mul(right_error,right_error,t,p);
        arb_rgamma(t,h,p); arb_mul(right_error,right_error,t,p);
        arb_gamma(t,half,p); arb_mul(right_error,right_error,t,p);
        arb_add_ui(t,b,k,p); arb_gamma(t,t,p); arb_mul(right_error,right_error,t,p);
        // b+k-alpha*r=delta+k*(1-alpha)+alpha/2, form exactly.
        fmpq_one(q); fmpq_sub(q,q,m.alpha); fmpq_mul_ui(q,q,k);
        fmpq_add(q,q,delta);
        fmpq_div_2exp(delta,m.alpha,1); fmpq_add(q,q,delta);
        arb_set_fmpq(t,q,p); arb_rgamma(t,t,p);
        arb_mul(right_error,right_error,t,p);
        return geometric(right_error,r,true) && arb_is_finite(left_error);
    }

    bool prepare(const Law& m,int count){
        A b,alpha,pref,t,v,w,omega;
        arb_const_pi(pi,p); arb_div_ui(step,pi,L,p);
        arb_one(half); arb_mul_2exp_si(half,half,-1);
        arb_set_fmpq(h,m.h,p); arb_set_fmpq(a,m.a,p);
        arb_set_fmpq(alpha,m.alpha,p); arb_set_fmpq(b,m.b,p);
        arb_rgamma(pref,h,p); arb_rgamma(t,a,p); arb_mul(pref,pref,t,p);
        arb_gamma(t,b,p); arb_mul(pref,pref,t,p);
        if(!aliases(m,alpha,b,pref)) return false;
        // Uniformly bounded Fourier partial sums for the square wave
        // converge off its jumps. log W has a continuous distribution.
        // Rotating the gamma integral by pi/3 bounds |E[W^(it)]| by
        // 2^h*exp(-pi*|t|/3) since |E[S^(-it)]|<=1. Sum a geometric
        // bound starting with the first omitted odd frequency.
        const int n0=2*count+1;
        arb_mul(t,step,pi,p); arb_div_ui(t,t,3,p); arb_neg(t,t);
        arb_mul_ui(v,t,n0,p); arb_exp(v,v,p);
        arb_mul_2exp_si(t,t,1); arb_expm1(t,t,p); arb_neg(t,t);
        if(!arb_is_positive(t)) return false;
        arb_div(v,v,t,p); arb_div_ui(v,v,n0,p);
        arb_set_ui(t,2); arb_pow(t,t,h,p); arb_mul(v,v,t,p);
        arb_mul_2exp_si(v,v,1); arb_div(spectral,v,pi,p);
        if(!arb_is_finite(spectral)) return false;
        arb_mul_2exp_si(pref,pref,1); arb_div(pref,pref,pi,p);
        C num,den,tmp;
        for(int j=0;j<count;++j){
            if(!(j%8) && Clock::now()>=deadline) return false;
            const int n=2*j+1;
            arb_mul_ui(omega,step,n,p);
            acb_set_arb_arb(tmp,h,omega); acb_gamma(num,tmp,p);
            arb_neg(v,omega); acb_set_arb_arb(tmp,a,v); acb_gamma(den,tmp,p);
            acb_mul(num,num,den,p);
            arb_mul(w,v,alpha,p); acb_set_arb_arb(tmp,b,w); acb_rgamma(den,tmp,p);
            acb_mul(num,num,den,p); acb_mul_arb(num,num,pref,p);
            acb_div_ui(num,num,n,p);
            if(!acb_is_finite(num)) return false;
            acb_poly_set_coeff_acb(poly,j,num);
        }
        return true;
    }

    // For W and z above, B=Pr[sin(pi*log(W/z)/L)>0].
    // Pr[W>z] = B + sum_{j>=1} (-1)^(j-1)
    //                  *(Pr[W>z exp(jL)] - Pr[W<=z exp(-jL)]).
    // The derivative is only a Newton proposal, not an error certificate.
    bool sum(A& cdf,A& sf,A& deriv,const A& x) const {
        A angle,z,inv,ee,v,s,ds,t,err;
        C w,w2,f,df;
        arb_mul(angle,step,x,p); arb_neg(angle,angle);
        arb_sin_cos(acb_imagref(&w.value),acb_realref(&w.value),angle,p);
        acb_sqr(w2,w,p);
        acb_poly_evaluate2_rectangular(f,df,poly,w2,p);
        acb_mul(df,df,w2,p); acb_mul_2exp_si(df,df,1);
        acb_add(df,df,f,p); acb_mul(df,df,w,p);
        acb_mul(f,f,w,p);
        arb_mul(deriv,step,acb_realref(&df.value),p);
        arb_add(sf,half,acb_imagref(&f.value),p);
        arb_set(err,spectral);
        arb_exp(z,x,p); arb_inv(inv,z,p);
        for(int side=0;side<2;++side){
            const A& arg=side ? inv : z;
            const A& order=side ? a : h;
            const A& exponent=side ? right_order : left_order;
            const A& error=side ? right_error : left_error;
            const P& coeff=side ? right : left;
            arb_poly_evaluate2(s,ds,coeff,arg,p);
            arb_pow(v,arg,order,p);
            arb_mul(t,ds,arg,p); arb_addmul(t,order,s,p); arb_addmul(deriv,t,v,p);
            if(side) arb_addmul(sf,s,v,p);
            else arb_submul(sf,s,v,p);
            arb_pow(ee,arg,exponent,p); arb_addmul(err,ee,error,p);
        }
        if(!arb_is_finite(sf) || !arb_is_finite(err)) return false;
        arb_add_error(sf,err);
        arb_one(cdf); arb_sub(cdf,cdf,sf,p);
        if(!arb_is_positive(deriv) || !arb_is_finite(deriv)) arb_zero(deriv);
        return arb_is_finite(cdf) && arb_is_finite(sf) &&
               arb_is_positive(cdf) && arb_is_positive(sf);
    }
};

struct Plan {
    const Law& m;
    int p;
    Time deadline;
    A log_mean;
    bool valid=false;
    std::map<int,std::unique_ptr<Table>> tables;
    Plan(const Law& law,int bits,Time stop):m(law),p(bits),deadline(stop) {
        if(!(m.beta || m.ordinary) || p>4096 || fmpq_cmp_ui(m.a,4096)>0 ||
           fmpq_cmp_ui(m.b,4096)>0) return;
        A t;
        arb_set_fmpq(log_mean,m.a,p); arb_log(log_mean,log_mean,p);
        rad_density::log_shift(t,m.b,m.alpha,p);
        arb_sub(log_mean,log_mean,t,p);
        valid=arb_is_finite(log_mean);
    }
    bool evaluate(A& cdf,A& sf,A& deriv,const A& u){
        if(!valid || !arb_is_positive(u) || Clock::now()>=deadline) return false;
        A x;
        arb_log(x,u,p); arb_sub(x,x,log_mean,p);
        if(!arb_is_finite(x)) return false;
        // Midpoints select sizes only. The bounds use the full argument.
        const double mag=std::abs(arf_get_d(arb_midref(&x.value),ARF_RND_NEAR));
        if(!(mag<=256.0)) return false;
        const int goal=std::min(1536,2*p/3+6);
        const int band=std::max(8,8*static_cast<int>(std::ceil(mag/8)));
        const int length=band+14+goal/100;
        const int count=1+(length*(goal+40)*107)/1000;
        if(count>12000) return false;
        if(tables.size()>=3 && !tables.count(length)) tables.clear();
        auto& entry=tables[length];
        if(!entry){
            std::unique_ptr<Table> table(new Table(length,p,12+goal/10,deadline));
            if(!table->prepare(m,count)) return false;
            entry=std::move(table);
        }
        return entry->sum(cdf,sf,deriv,x);
    }
};
}}}
