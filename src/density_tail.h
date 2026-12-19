// Residue expansion with a shifted Mellin contour remainder for the density.
struct DensityTail {
    const MixShape& mix;
    Q half;
    Clock::time_point deadline;
    slong tail_bits=0;
    std::vector<std::unique_ptr<A>> residues;
    std::vector<std::unique_ptr<A>> tail_constants;

    DensityTail(const MixShape& m, int d, Clock::time_point t) : mix(m), deadline(t), tail_constants(49) {
        fmpq_set_si(half,d,2);
    }

    void prepare_tail(slong p) {
        if(tail_bits==p) return;
        tail_bits=p;
        residues.clear();
        for(auto& constant : tail_constants) constant.reset();
    }

    const A& tail_coefficient(unsigned int k, slong p) {
        while(residues.size()<=k) {
            const auto j=static_cast<ulong>(residues.size());
            auto coef=std::make_unique<A>();
            A h,a,b,logc,t;
            Q x,q;
            arb_set_fmpq(h,half,p); arb_set_fmpq(a,mix.a,p); arb_set_fmpq(b,mix.b,p);
            arb_add(t,h,a,p); arb_add_ui(t,t,j,p); arb_lgamma(logc,t,p);
            arb_lgamma(t,h,p); arb_sub(logc,logc,t,p);
            arb_lgamma(t,a,p); arb_sub(logc,logc,t,p);
            arb_lgamma(t,b,p); arb_add(logc,logc,t,p);
            arb_set_ui(t,j+1); arb_lgamma(t,t,p); arb_sub(logc,logc,t,p);
            arb_add_ui(t,a,j,p); arb_log(t,t,p); arb_sub(logc,logc,t,p);
            fmpq_mul_ui(q,mix.alpha,j); fmpq_sub(x,mix.nu,q);
            arb_set_fmpq(t,x,p); arb_rgamma(t,t,p);
            arb_exp(*coef,logc,p); arb_mul(*coef,*coef,t,p);
            if(j&1) arb_neg(*coef,*coef);
            residues.push_back(std::move(coef));
        }
        return *residues[k];
    }

    const A& shifted_bound(int n, slong p) {
        if(tail_constants[n]) return *tail_constants[n];
        auto bound=std::make_unique<A>();
        Q shift,x,y,q;
        fmpq_set_si(shift,2*n-1,2);
        fmpq_mul(q,mix.alpha,shift); fmpq_sub(x,mix.nu,q);
        fmpq_set(y,x);
        int m=0;
        while(fmpq_cmp_ui(y,1)<0) { ++m; fmpq_add_ui(y,y,1); }
        fmpq_add(shift,shift,mix.a);
        A s,h,a,b,alpha,pi,lambda,logc,t,v,r,base;
        arb_set_fmpq(s,shift,p); arb_set_fmpq(h,half,p); arb_set_fmpq(a,mix.a,p);
        arb_set_fmpq(b,mix.b,p); arb_set_fmpq(alpha,mix.alpha,p);
        arb_const_pi(pi,p);
        arb_set_ui(lambda,5); arb_div_ui(lambda,lambda,6,p);
        arb_mul_2exp_si(t,alpha,-1); arb_sub(lambda,lambda,t,p);
        arb_mul(lambda,lambda,pi,p);

        // Positive coefficients of the reciprocal-gamma recurrence envelope.
        auto coeff=std::make_unique<A[]>(m+2);
        arb_one(coeff[0]);
        for(int j=0;j<=m;++j) {
            if(j<m) {
                fmpq_add_ui(q,x,j); arb_set_fmpq(base,q,p); arb_abs(base,base);
                arb_set(r,alpha);
            } else {
                arb_one(base); arb_set_fmpq(r,y,p); arb_div(r,alpha,r,p);
            }
            for(int k=j+1;k>0;--k) {
                arb_mul(t,r,coeff[k-1],p);
                arb_mul(coeff[k],coeff[k],base,p);
                arb_add(coeff[k],coeff[k],t,p);
            }
            arb_mul(coeff[0],coeff[0],base,p);
        }
        arb_inv(r,lambda,p);
        A polynomial_integral;
        for(int k=0;k<=m+1;++k) {
            arb_mul(t,r,coeff[k],p);
            arb_add(polynomial_integral,polynomial_integral,t,p);
            arb_mul_ui(r,r,k+1,p); arb_div(r,r,lambda,p);
        }

        arb_add(v,h,s,p);
        arb_lgamma(logc,v,p);
        arb_const_log2(t,p); arb_mul(t,t,v,p); arb_add(logc,logc,t,p);
        arb_lgamma(t,b,p); arb_add(logc,logc,t,p);
        arb_lgamma(t,h,p); arb_sub(logc,logc,t,p);
        arb_lgamma(t,a,p); arb_sub(logc,logc,t,p);
        arb_set_si(t,2*n+1); arb_mul_2exp_si(t,t,-1);
        arb_lgamma(t,t,p); arb_sub(logc,logc,t,p);
        arb_set_fmpq(t,y,p); arb_lgamma(t,t,p); arb_sub(logc,logc,t,p);
        arb_log(t,s,p); arb_sub(logc,logc,t,p);
        // sqrt(2*pi)*Gamma(1/2)/pi = sqrt(2).
        arb_const_log2(t,p); arb_mul_2exp_si(t,t,-1); arb_add(logc,logc,t,p);
        arb_exp(*bound,logc,p); arb_mul(*bound,*bound,polynomial_integral,p);
        tail_constants[n]=std::move(bound);
        return *tail_constants[n];
    }

    bool shifted_tail(A& out, const A& u, bool upper, slong p, slong goal, bool density=false, bool extended=false) {
        if(arf_cmp_si(arb_midref(u),16)<0) return false;
        prepare_tail(p);
        A a,exponent,power,inv,root,sum,t,error,weight,density_factor;
        arb_set_fmpq(a,mix.a,p);
        arb_neg(exponent,a);
        arb_pow(power,u,exponent,p);
        arb_inv(inv,u,p); arb_sqrt(root,u,p);
        if(density) {
            arb_set_fmpq(weight,half,p);
            arb_gamma(density_factor,weight,p);
            arb_neg(exponent,weight);
            arb_pow(t,u,exponent,p); arb_mul(density_factor,density_factor,t,p);
        }
        int k=0;
        // The public total has an optional longer sequence, including for
        // MPFR. Other callers retain their original ceiling of 48.
        for(int n : {2,4,8,12,16,24,32,48,64,96,128,192,256,384}) {
            if(!extended && n>48) break;
            if(extended) Rcpp::checkUserInterrupt();
            if(n>=static_cast<int>(tail_constants.size())) tail_constants.resize(n+1);
            if(Clock::now()>=deadline) return false;
            for(;k<n;++k) {
                arb_mul(t,power,tail_coefficient(k,p),p);
                if(density) {
                    arb_add_ui(weight,a,k,p); arb_mul(t,t,weight,p);
                }
                arb_add(sum,sum,t,p);
                arb_mul(power,power,inv,p);
            }
            arb_mul(error,power,root,p);
            arb_mul(error,error,shifted_bound(n,p),p);
            if(density) {
                arb_add_ui(weight,a,n,p);
                arb_one(t); arb_mul_2exp_si(t,t,-1);
                arb_sub(weight,weight,t,p); arb_mul(error,error,weight,p);
            }
            arb_set(out,sum); arb_add_error(out,error);
            if(density) arb_mul(out,out,density_factor,p);
            else if(!upper) { arb_neg(out,out); arb_add_ui(out,out,1,p); }
            if(arb_is_positive(out) && arb_rel_accuracy_bits(out)>=goal) return true;
        }
        return false;
    }

};

bool density_tail(Input& in, const DensityNorm& norm, const Geometry& geometry,
                  Clock::time_point deadline) {
    MixShape mix;
    Q half;
    fmpq_set_si(half,geometry.d,2);
    fmpq_set(mix.alpha,in.a);
    fmpq_sub(mix.a,in.g,half);
    fmpq_set(mix.nu,in.delta);
    fmpq_mul(mix.b,mix.alpha,mix.a); fmpq_add(mix.b,mix.b,mix.nu);
    DensityTail radial(mix,geometry.d,deadline);
    for(slong p : {96,160,256}) {
        if(Clock::now()>=deadline) return false;
        A u,answer,scale,d;
        arb_set_fmpq(u,in.x,p);
        if(!radial.shifted_tail(answer,u,true,p,58,true)) continue;
        arb_log(answer,answer,p);
        arb_const_pi(scale,p); arb_mul_2exp_si(scale,scale,1); arb_log(scale,scale,p);
        arb_set_fmpq(d,half,p); arb_mul(scale,scale,d,p);
        arb_sub(answer,answer,scale,p);
        arb_set_fmpq(d,geometry.determinant,p); arb_log(d,d,p);
        arb_mul_2exp_si(d,d,-1); arb_sub(answer,answer,d,p);
        if(stored_density_log(in,norm,answer,p)) return true;
    }
    return false;
}

