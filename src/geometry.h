// Signed contrasts and observed standardized distances. All geometry in
// this file refers to the stored scatter, never to the covariance.
namespace prabhakar { namespace { namespace geometry {
using moments::required;
using Rcpp::Named;

// The two affine products are dyadic. Reserve every numerator bit before
// the one and only binary64 rounding, including the subnormal range.
double nearest(const Q& q) {
    mpfr_t x;
    mpfr_init2(x,2+fmpz_bits(fmpq_numref(&q.value)));
    int rc=fmpq_get_mpfr(x,q,MPFR_RNDN);
    double ans=mpfr_get_d(x,MPFR_RNDN);
    mpfr_clear(x);
    if(rc) Rcpp::stop("INTERNAL_ERROR: projected dyadic failed exact readback");
    if(!std::isfinite(ans))
        Rcpp::stop("REPRESENTATION_LIMIT: projected coordinate exceeds the binary64 range");
    return ans;
}

void subtract_exact(Q& residual,double y,const Q& x) {
    exact_double(residual,y);
    fmpq_sub(residual,residual,x);
}

// Compute L^-1 E L^-T by solving along both axes, without explicitly
// forming an inverse. With C=L D L^T, D^-1/2 L^-1 whitens C exactly.
void scatter_error(Q& result,const Geometry& C,Q* E) {
    int n=C.d;
    fmpq_zero(result);
    for(int axis=0;axis<2;++axis)
        for(int i=0;i<n;++i)
            for(int j=0;j<i;++j) {
                const Q& l=C.lower[i*n+j];
                if(fmpq_is_zero(l)) continue;
                for(int h=0;h<n;++h) {
                    Q& a=E[axis?h*n+i:i*n+h];
                    Q& b=E[axis?h*n+j:j*n+h];
                    if(!fmpq_is_zero(b)) fmpq_submul(a,l,b);
                }
            }
    Q t;
    for(int i=0;i<n;++i)
        for(int j=0;j<n;++j) {
            Q& e=E[i*n+j];
            if(fmpq_is_zero(e)) continue;
            fmpq_mul(t,e,e);
            fmpq_div(t,t,C.lower[i*n+i]);
            fmpq_div(t,t,C.lower[j*n+j]);
            fmpq_add(result,result,t);
        }
}

Rcpp::List project(const Rcpp::List& spec,const Geometry& source,SEXP omega) {
    SEXP map=spec["A"],offset=spec["b"];
    const int d=source.d;
    int k,c;
    required(plain_numeric(map) && matrix_dims(map,k,c) && k>=1 && k<=d && c==d &&
             plain_numeric(offset) && XLENGTH(offset)==k,"Invalid affine dimensions");
    auto a=std::make_unique<Q[]>(k*d);
    auto w=std::make_unique<Q[]>(d*d);
    auto aw=std::make_unique<Q[]>(k*d);
    auto E=std::make_unique<Q[]>(k*k);
    auto e=std::make_unique<Q[]>(k);
    Geometry C(k);
    double x;
    for(int i=0;i<d;++i)
        for(int j=0;j<d;++j) {
            required(number(omega,i+j*d,x),"Invalid scatter");
            exact_double(w[i*d+j],x);
        }
    for(int i=0;i<k;++i) {
        Rcpp::checkUserInterrupt();
        required(number(offset,i,x),"Invalid offset");
        exact_double(C.location[i],x);
        for(int j=0;j<d;++j) {
            required(number(map,i+j*k,x),"Invalid linear map");
            Q& v=a[i*d+j]; exact_double(v,x);
            if(!fmpq_sgn(v)) continue;
            fmpq_addmul(C.location[i],v,source.location[j]);
            for(int h=0;h<d;++h)
                if(!fmpq_is_zero(w[j*d+h])) fmpq_addmul(aw[i*d+h],v,w[j*d+h]);
        }
        for(int j=0;j<=i;++j)
            for(int h=0;h<d;++h)
                if(!fmpq_is_zero(a[j*d+h]))
                    fmpq_addmul(C.lower[i*k+j],aw[i*d+h],a[j*d+h]);
    }
    // Rank must be determined on the *unrounded* symmetric product.
    for(int i=0;i<k;++i)
        for(int j=0;j<=i;++j) fmpq_set(E[i*k+j],C.lower[i*k+j]);
    try { C.factor(); }
    catch(const InvalidPN&) {throw InvalidPN("A must have full row rank");}
    Rcpp::NumericVector mu(k);
    Rcpp::NumericMatrix S(k,k);
    bool any_error=false;
    Q exact;
    for(int i=0;i<k;++i) {
        mu[i]=nearest(C.location[i]);
        subtract_exact(e[i],mu[i],C.location[i]);
        for(int j=0;j<=i;++j) {
            fmpq_set(exact,E[i*k+j]);
            S(i,j)=S(j,i)=nearest(exact);
            subtract_exact(E[i*k+j],S(i,j),exact);
            if(i!=j) fmpq_set(E[j*k+i],E[i*k+j]);
            if(!fmpq_is_zero(E[i*k+j])) any_error=true;
        }
    }
    Q loc,sca,limit;
    C.half_radius(loc,e.get());
    fmpq_mul_2exp(loc,loc,1);
    if(any_error) scatter_error(sca,C,E.get());
    fmpq_set_si(limit,1,10); fmpq_pow_si(limit,limit,20);
    if(fmpq_cmp(loc,limit)>0)
        Rcpp::stop("REPRESENTATION_LIMIT: location error exceeds the absolute standardized limit");
    if(fmpq_cmp(sca,limit)>0)
        Rcpp::stop("REPRESENTATION_LIMIT: scatter error exceeds the relative limit");
    return Rcpp::List::create(Named("mu")=mu,Named("Omega")=S,
          Named("exact")=bool(!any_error && fmpq_is_zero(loc)),
          Named("location_error2")=fraction_text(loc),Named("scatter_error2")=fraction_text(sca));
}

Rcpp::List radius(const Rcpp::List& spec,const Geometry& source) {
    SEXP x=spec["x"], tol=spec["tol"];
    const int d=source.d;
    const int first=Rcpp::as<int>(spec["start"]), step=Rcpp::as<int>(spec["step"]),
              cap=Rcpp::as<int>(spec["cap"]), mode=Rcpp::as<int>(spec["mode"]);
    const bool logarithm=Rcpp::as<bool>(spec["log"]),sq=Rcpp::as<bool>(spec["squared"]);
    const double seconds=Rcpp::as<double>(spec["seconds"]);
    check_batch_limits(first,step,cap,mode,seconds);
    Q eps;
    required(XLENGTH(tol)==1 && read_batch_q(tol,0,eps) && fmpq_sgn(eps)>0,"Expected a positive scalar tolerance");
    required((XLENGTH(x)==0 || plain_vector(x)) && XLENGTH(x)<=4000000 && XLENGTH(x)%d==0 &&
             XLENGTH(x)/d<=1000000,"Invalid observation batch");
    const int n=static_cast<int>(XLENGTH(x)/d);
    Rcpp::NumericVector val(n),bound(n);
    Rcpp::IntegerVector state(n),bits(n),why(n);
    Rcpp::CharacterVector vm(n,NA_STRING),em(n,NA_STRING);
    auto residual=std::make_unique<Q[]>(d);
    std::size_t total=0;
    Q q,delta;
    const auto start=Clock::now();
    const auto expired=[&](){return std::chrono::duration<double>(Clock::now()-start).count()>seconds;};
    for(int i=0;i<n;++i) {
        if(!(i%128)) Rcpp::checkUserInterrupt();
        for(int j=0;j<d;++j) {
            if(!read_batch_q(x,i+j*n,residual[j]))
                Rcpp::stop("INVALID_INPUT: invalid observation at row %d, column %d",i+1,j+1);
            fmpq_sub(residual[j],residual[j],source.location[j]);
        }
        moments::Output v;
        if(expired()) v.reason=3;
        else {
            source.half_radius(q,residual.get());
            fmpq_mul_2exp(q,q,1);
            if(fmpq_sgn(q)<0) Rcpp::stop("INTERNAL_ERROR: negative quadratic form");
            if(fmpq_is_zero(q)) {
                v.state=v.reason=0; v.e=0; v.y=logarithm?R_NegInf:0;
            } else for(int p=first;;p=std::min(cap,p+step)) {
                if(expired()) {v.reason=3;break;}
                v.bits=p;
                A y;
                arb_set_fmpq(y,q,p);
                if(logarithm) {
                    // Form q-1 before rounding when q is close to one.
                    fmpq_sub_ui(delta,q,1);
                    Q half;
                    fmpq_set_si(half,1,2);
                    if(fmpq_cmp_si(q,2)<0 && fmpq_cmp(q,half)>0) {
                        arb_set_fmpq(y,delta,p);
                        arb_log1p(y,y,p);
                    } else arb_log(y,y,p);
                    if(!sq) arb_mul_2exp_si(y,y,-1);
                } else if(!sq) arb_sqrt(y,y,p);
                if(mode!=1 && moments::enclose(v,y,eps,p,false,logarithm)) break;
                if(mode!=0 && moments::enclose(v,y,eps,p,true,logarithm)) break;
                v.ym.clear(); v.em.clear();
                if(p==cap) break;
                if((p-first)/step%8==7) Rcpp::checkUserInterrupt();
            }
        }
        if(!v.ym.empty()) {
            account_batch_text(total,v.ym,v.em);
            vm[i]=v.ym; em[i]=v.em;
        }
        val[i]=v.y; bound[i]=v.e;
        state[i]=v.state; why[i]=v.reason; bits[i]=v.bits;
    }
    return Rcpp::List::create(Named("value")=val,Named("error")=bound,
        Named("mp_value")=vm,Named("mp_error")=em,Named("state")=state,
        Named("why")=why,Named("bits")=bits);
}

SEXP dispatch(const Rcpp::List& spec) {
    SEXP mu=spec["mu"],omega=spec["Omega"];
    int d=model_dimension(mu,omega,0);
    required(d>=1 && mu!=R_NilValue && omega!=R_NilValue,"Missing geometry");
    Geometry source(d,mu,omega);
    if(Rcpp::as<bool>(spec["project"])) return project(spec,source,omega);
    return radius(spec,source);
}
}}}

