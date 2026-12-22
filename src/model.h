// Shared exact shape and geometry for evaluation and simulation.
constexpr int max_pnd_dim=64;
constexpr int max_pnd_rows=1000000;

struct InvalidPN : std::runtime_error {
    explicit InvalidPN(const std::string& reason) : std::runtime_error("INVALID_INPUT: " + reason) {}
};
struct UnresolvedPN : std::runtime_error {
    explicit UnresolvedPN(const std::string& reason) : std::runtime_error("UNRESOLVED: " + reason) {}
};

void scalar_shape(SEXP x, Q& out, const char* label) {
    if(!plain_vector(x) || XLENGTH(x)!=1 || !readq(x,0,out))
        throw InvalidPN(std::string(label)+" must be a scalar exact number");
}

// Exact arithmetic on accepted chart coordinates can expand the numerator
// or denominator beyond the text limit for a user-supplied scalar.
void unified_scalar_shape(SEXP x, Q& out, const char* label) {
    if (TYPEOF(x)!=STRSXP || !plain_vector(x) || XLENGTH(x)!=1 ||
        STRING_ELT(x,0)==NA_STRING) {
        scalar_shape(x,out,label);
        return;
    }
    const std::string value=CHAR(STRING_ELT(x,0));
    if (value.size()>65536) throw InvalidPN(std::string(label)+" exceeds the rational text budget");
    const auto slash=value.find('/');
    const std::string num_text=value.substr(0,slash);
    const std::string den_text=slash==std::string::npos ? "1" : value.substr(slash+1);
    Z num,den;
    if (fmpz_set_str(num,num_text.c_str(),10)!=0 || fmpz_set_str(den,den_text.c_str(),10)!=0 ||
        fmpz_sgn(den)<=0)
        throw InvalidPN(std::string(label)+" must be a normalized rational");
    fmpq_set_fmpz_frac(out,num,den);
}

struct MixShape {
    Q alpha, a, nu, b;  // T=B^alpha D^(-alpha), B ~ Beta(alpha*a,nu).
    bool gaussian=false;
};

bool pnd_core_shape(Input& in, int d, SEXP alpha, SEXP beta, SEXP gamma) {
    scalar_shape(alpha,in.a,"alpha");
    if(gamma==R_NilValue) fmpq_set_si(in.g,d+6,2);
    else scalar_shape(gamma,in.g,"gamma");
    if(beta==R_NilValue) {
        fmpq_mul(in.b,in.a,in.g);
        fmpq_add_ui(in.b,in.b,1);
    } else scalar_shape(beta,in.b,"beta");
    if(!in.prepare_shape())
        throw InvalidPN("require 0 < alpha <= 1, gamma > 0 and beta >= alpha*gamma in exact input arithmetic");
    const bool canceled=fmpq_is_zero(in.delta);
    if(canceled && fmpq_is_one(in.a)) return true;
    if(canceled) {
        // The canceled law equals the law at (alpha,beta+1,gamma+1).
        fmpq_add_ui(in.b,in.b,1);
        fmpq_add_ui(in.g,in.g,1);
        in.prepare_shape();
    }
    Q half;
    fmpq_set_si(half,d,2);
    if(fmpq_cmp(in.g,half)<=0)
        throw InvalidPN(canceled ? "canceled shape requires gamma > d/2 - 1" :
                                  "noncanceled shape requires gamma > d/2");
    return false;
}

void pnd_shape(Input& in, MixShape& mix, int d, SEXP alpha, SEXP beta, SEXP gamma) {
    mix.gaussian=pnd_core_shape(in,d,alpha,beta,gamma);
    fmpq_set(mix.alpha,in.a);
    if(mix.gaussian) return;
    Q half;
    fmpq_set_si(half,d,2);
    fmpq_sub(mix.a,in.g,half);
    fmpq_set(mix.nu,in.delta);
    fmpq_mul(mix.b,mix.alpha,mix.a);
    fmpq_add(mix.b,mix.b,mix.nu);
}

int pnd_integer(SEXP x, int minimum, int maximum, const char* label) {
    double v;
    if(!fast_numeric(x) || !number(x,0,v) || v<minimum || v>maximum || std::floor(v)!=v)
        throw InvalidPN(std::string(label)+" must be a whole number between "+
                        std::to_string(minimum)+" and "+std::to_string(maximum));
    return static_cast<int>(v);
}

int model_dimension(SEXP mu, SEXP sigma, int inferred) {
    int d=inferred;
    if(mu!=R_NilValue) {
        if(!plain_numeric(mu) || Rf_getAttrib(mu,R_DimSymbol)!=R_NilValue ||
           XLENGTH(mu)<1 || XLENGTH(mu)>max_pnd_dim)
            throw InvalidPN("mu must be a finite numeric vector of supported length");
        const int k=static_cast<int>(XLENGTH(mu));
        if(d && d!=k) throw InvalidPN("mu has an inconsistent dimension");
        d=k;
    }
    if(sigma!=R_NilValue) {
        int nr=1,nc=1;
        if(!plain_numeric(sigma) ||
           (Rf_getAttrib(sigma,R_DimSymbol)==R_NilValue ? XLENGTH(sigma)!=1 :
            !matrix_dims(sigma,nr,nc) || nr!=nc || nc>max_pnd_dim))
            throw InvalidPN("Sigma must be a numeric square matrix, or a scalar in dimension one");
        if(d && d!=nc) throw InvalidPN("Sigma has an inconsistent dimension");
        d=nc;
    }
    return d;
}

struct Layout {
    int d,n;
    SEXP labels=R_NilValue;

    Layout(SEXP x, SEXP mu, SEXP sigma) {
        if(!plain_numeric(x)) throw InvalidPN("coordinates must be a numeric vector or matrix");
        const SEXP dim=Rf_getAttrib(x,R_DimSymbol);
        if(dim==R_NilValue) {
            if(XLENGTH(x)>max_pnd_rows) throw InvalidPN("too many observations");
            const int m=static_cast<int>(XLENGTH(x));
            d=model_dimension(mu,sigma,0);
            if(!d) d=1;
            if(d>max_pnd_dim) throw InvalidPN("observation dimension exceeds the native limit");
            if(d==1) { n=m; labels=Rf_getAttrib(x,R_NamesSymbol); }
            else if(m==d) n=1;
            else throw InvalidPN("a multivariate vector must have length d");
        } else {
            if(TYPEOF(dim)!=INTSXP || XLENGTH(dim)!=2)
                throw InvalidPN("coordinates must be a two-dimensional matrix");
            n=INTEGER_ELT(dim,0);
            d=INTEGER_ELT(dim,1);
            if(n<0 || n>max_pnd_rows || d<1 || d>max_pnd_dim ||
               static_cast<R_xlen_t>(n)*d!=XLENGTH(x))
                throw InvalidPN("coordinate matrix dimensions are outside the native limits");
            model_dimension(mu,sigma,d);
            const SEXP dn=Rf_getAttrib(x,R_DimNamesSymbol);
            if(TYPEOF(dn)==VECSXP && XLENGTH(dn)==2) labels=VECTOR_ELT(dn,0);
        }
        materialize(x);
    }
};

struct Geometry {
    int d;
    std::unique_ptr<Q[]> location, lower;
    bool diagonal = true;
    Q determinant;

    explicit Geometry(int dim) : d(dim), location(std::make_unique<Q[]>(d)),
        lower(std::make_unique<Q[]>(d*d)) {}

    Geometry(int dim, SEXP mu, SEXP sigma, bool reusable=false) : Geometry(dim) {
        if(mu!=R_NilValue) materialize(mu);
        if(sigma!=R_NilValue) materialize(sigma);
        for(int i=0;i<d;++i) {
            if(mu!=R_NilValue) {
                double m;
                if(!number(mu,i,m)) throw InvalidPN("mu must be finite");
                exact_double(location[i],m);
            }
            for(int j=0;j<=i;++j) {
                auto& entry=lower[i*d+j];
                if(sigma==R_NilValue) {
                    if(i==j) fmpq_one(entry);
                } else {
                    double l,u;
                    if(!number(sigma,i+j*d,l) || !number(sigma,j+i*d,u) || l!=u)
                        throw InvalidPN("Sigma must be finite and exactly symmetric");
                    exact_double(entry,l);
                }

            }
        }
        if (reusable) fit_factor(); else factor();
    }

    void fit_factor();
    void factor() {
        Q tmp,multiplier;
        fmpq_one(determinant);
        // Exact LDL. The diagonal stores pivots, the strict lower multipliers.
        for(int j=0;j<d;++j) {
            const Q& pivot=lower[j*d+j];
            if(fmpq_sgn(pivot)<=0) throw InvalidPN("Sigma must be positive definite");
            fmpq_mul(determinant,determinant,pivot);
            for(int i=j+1;i<d;++i) {
                Q& entry=lower[i*d+j];
                if(fmpq_is_zero(entry)) continue;
                diagonal = false;
                fmpq_div(multiplier,entry,pivot);
                for(int k=i;k<d;++k) {
                    fmpq_mul(tmp,multiplier,lower[k*d+j]);
                    fmpq_sub(lower[k*d+i],lower[k*d+i],tmp);
                }
                fmpq_set(entry,multiplier);
            }
        }
    }

    void half_radius(Q& u, Q* residual) const {
        Q tmp;
        fmpq_zero(u);
        for(int j=0;j<d;++j) {
            const Q& r=residual[j];
            if(fmpq_is_zero(r)) continue;
            fmpq_mul(tmp,r,r);
            if (!fmpq_is_one(lower[j*d+j])) fmpq_div(tmp,tmp,lower[j*d+j]);
            fmpq_add(u,u,tmp);
            if (diagonal) continue;
            for(int k=j+1;k<d;++k) {
                if(fmpq_is_zero(lower[k*d+j])) continue;
                fmpq_mul(tmp,lower[k*d+j],r);
                fmpq_sub(residual[k],residual[k],tmp);
            }
        }
        fmpq_div_2exp(u,u,1);
    }
};

// A fit can request the same scatter at several shapes, or again for the
// posterior and curvature. The key owns the complete exact lower triangle.
// Input symmetry is always checked first. No locations, data, R pointers,
// approximate factors or results are retained. Public fitting calls bracket
// the slot with on.exit cleanup. Reentrant calls can evict it harmlessly.
struct FitFactor {
    bool enabled=false;
    int d=0;
    double hits=0, misses=0;
    std::unique_ptr<Q[]> key;
    std::unique_ptr<Geometry> result;
    bool matches(const Geometry& x) const {
        if (!result || d!=x.d) return false;
        for(int i=0;i<d;++i) for(int j=0;j<=i;++j)
            if (!fmpq_equal(key[i*d+j],x.lower[i*d+j])) return false;
        return true;
    }
    static void copy(Geometry& dst, const Geometry& src) {
        dst.diagonal=src.diagonal;
        fmpq_set(dst.determinant,src.determinant);
        for(int i=0;i<src.d;++i) for(int j=0;j<=i;++j) {
            const int k=i*src.d+j;
            fmpq_set(dst.lower[k],src.lower[k]);
        }
    }
};
static thread_local FitFactor fit_slot;
void Geometry::fit_factor() {
    auto& slot=fit_slot;
    if (!slot.enabled || d<3 || d>16) { factor(); return; }
    if (slot.matches(*this)) {
        FitFactor::copy(*this,*slot.result);
        ++slot.hits;
        return;
    }
    ++slot.misses;
    // A failed factorization must leave the last complete entry intact.
    auto input=std::make_unique<Q[]>(d*d);
    for(int i=0;i<d;++i) for(int j=0;j<=i;++j)
        fmpq_set(input[i*d+j],lower[i*d+j]);
    factor();
    auto valid=std::make_unique<Geometry>(d);
    FitFactor::copy(*valid,*this);
    slot.key=std::move(input);
    slot.result=std::move(valid);
    slot.d=d;
}

double coordinate(SEXP x, R_xlen_t i) {
    if(TYPEOF(x)==REALSXP) return REAL_ELT(x,i);
    const int v=INTEGER_ELT(x,i);
    return v==NA_INTEGER ? NA_REAL : static_cast<double>(v);
}

#include "fit2_radius.h"

bool density_tail(Input& in, const DensityNorm& norm, const Geometry& geometry,
                  Clock::time_point deadline);

// A further proposal for the large-beta ordinary and beta densities. Near the
// Gamma saddle mu = beta, the gamma-scale kernel need not be recovered by
// cancellation on a contour far to its left. The full nonfixed contour
// error and the requested scale certification remain mandatory. See
// inst/density-batch.md.
bool density_saddle(Input& in, Clock::time_point deadline, ContourCache& local) {
    if (fmpq_cmp_ui(in.b,512)<=0 || fmpq_cmp_ui(in.b,2048)>0 ||
        fmpq_cmp_ui(in.g,16)>0 ||
        Clock::now()>=deadline) return false;
    // The half-angle bound in inst/density-batch.md holds through
    // alpha=1. Its polynomial exponent is strictly negative in this
    // box, so the nonfixed contour_error() already uses the right q.
    if (fmpq_sgn(in.a)<=0 || fmpq_cmp_ui(in.a,1)>0) return false;
    constexpr int bits=160;
    in.balls(bits);
    Mesh mesh;
    mesh.n=256;
    mesh.N=112;
    fmpq_set(mesh.mu,in.b);
    fmpq_set_si(mesh.h,1,256);
    fmpq_set_si(mesh.dp,1,16);
    fmpq_set_si(mesh.dm,1,16);
    A budget;
    if (in.log) {
        // Work screen only. The central kernel mass fixes a scale which
        // is independent of the volume of the scatter ellipsoid. Only
        // certify() and the final endpoint test can accept the result.
        A mass;
        arb_rgamma(mass,in.bb,bits);
        arb_set_fmpq(budget,in.leps,bits);
        arb_mul(budget,budget,mass,bits);
        arb_mul_2exp_si(budget,budget,-4);
    } else {
        arb_set_fmpq(budget,in.eps,bits);
        arb_mul_2exp_si(budget,budget,-2);
    }
    if (!arb_is_positive(budget) || !arb_is_finite(budget)) return false;
    return try_mesh(in,bits,bits,mesh,budget,deadline,&local);
}

SEXP density_impl(SEXP x, SEXP a, SEXP b, SEXP g, SEXP mu, SEXP scatter, SEXP eps,
                  SEXP leps, OutputMode mask, const Fit2RadiusDesign* design = nullptr,
                  const MixShape* reduced = nullptr, const Q* radius_scale = nullptr,
                  const Q* volume_scale = nullptr) {
    const Layout layout(x,mu,scatter);
    Input in;
    DensityNorm norm;
    bool gaussian=false;
    if (reduced) {
        Q half;
        fmpq_set_si(half,layout.d,2);
        fmpq_set(in.a,reduced->alpha);
        fmpq_add(in.g,reduced->a,half);
        fmpq_mul(in.b,in.a,half);
        fmpq_add(in.b,in.b,reduced->b);
        if (!in.prepare_shape()) throw InvalidPN("invalid reduced PN shape");
    } else gaussian=pnd_core_shape(in,layout.d,a,b,g);
    in.log=leps!=R_NilValue;
    in.value_required=!in.log;
    if(eps==R_NilValue) default_eps(norm.eps);
    else scalar_shape(eps,norm.eps,"eps_abs");
    if(fmpq_sgn(norm.eps)<=0) throw InvalidPN("eps_abs must be positive");
    if(in.log) {
        if(leps==R_NilValue) default_eps(in.leps);
        else scalar_shape(leps,in.leps,"eps_log");
        if(fmpq_sgn(in.leps)<=0) throw InvalidPN("eps_log must be positive");
    }
    Protect guard;
    Output out(guard,layout.n,mask,layout.labels);
    const auto deadline=Clock::now()+std::chrono::seconds(30);
    Geometry geometry(layout.d,mu,scatter);
    // With standardized precision, the determinant and radius scales can be
    // opposite outward endpoints of the same positive normalization constant.
    if (volume_scale) {
        Q factor;
        fmpq_pow_si(factor,*volume_scale,layout.d);
        fmpq_mul(geometry.determinant,geometry.determinant,factor);
    }
    std::unique_ptr<Fit2RadiusForm> form;
    if (design) form=std::make_unique<Fit2RadiusForm>(*design,geometry);
    auto residual=std::make_unique<Q[]>(layout.d);
    Q half;
    fmpq_set_si(half,layout.d,2);
    constexpr slong p=160;
    A normalizer;
    const bool norm_ready=density_norm(norm,normalizer,in,half,geometry.determinant,gaussian,p);
    Fit2RayCache fit_tail;
    if (design) in.fit_ray_cache=&fit_tail;
    BatchTaylor* batch = nullptr;
    const bool use_cache = layout.n >= 16 && !gaussian;
    if (!gaussian && layout.n > 0) {
        // A short half-normal erfc recurrence is already cheap at these shapes.
        Q half_shape;
        fmpq_set_si(half_shape, 1, 2);
        const bool half_recurrence = fmpq_equal(in.a, half_shape) &&
            (fmpq_equal(in.delta, half_shape) || fmpq_is_one(in.delta)) &&
            short_integer(in.g, 8) != 0;
        if (!half_recurrence) batch = shape_series(in, layout.n);
    }
    std::unique_ptr<GaussianOutput> gaussian_output;
    if (gaussian && norm_ready)
        gaussian_output = std::make_unique<GaussianOutput>(in.log ? in.leps : norm.eps, in.log);
    A log_value, argument;
    RadiusCache cache_by_radius;
    // The new mesh depends on beta, which is not part of the shared
    // mesh key. Never reuse its nodes across shapes or calls.
    ContourCache saddle_cache;
    auto& cache=mesh_cache();
    for(int i=0;i<layout.n;++i) {
        if(Clock::now()>=deadline) return R_NilValue;
        bool infinite=false;
        if (!form) for(int j=0;j<layout.d;++j) {
            const double v=coordinate(x,i+static_cast<R_xlen_t>(j)*layout.n);
            if(std::isnan(v)) {
                throw InvalidPN("x must not contain NA or NaN");
            }
            if(!std::isfinite(v)) {
                infinite=true;
            } else {
                exact_double(residual[j],v);
                if (!fmpq_is_zero(geometry.location[j]))
                    fmpq_sub(residual[j],residual[j],geometry.location[j]);
            }
        }
        if(infinite) {
            Result zero;
            zero.log_value=R_NegInf;
            out.put(i,zero);
            continue;
        }
        if (form) form->half_radius(in.x,i);
        else geometry.half_radius(in.x,residual.get());
        if (radius_scale) fmpq_div(in.x,in.x,*radius_scale);
        if (gaussian_output) {
            arb_set_fmpq(argument, in.x, p);
            arb_sub(log_value, normalizer, argument, p);
            if (!gaussian_output->store(in.result, log_value)) return R_NilValue;
            out.put(i, in.result);
            continue;
        }
        if (use_cache && cache_by_radius.lookup(in)) {
            out.put(i, in.result);
            continue;
        }
        const bool at_center=fmpq_is_zero(in.x);
        bool ok=gaussian || at_center ?
            density_direct(in,norm,normalizer,gaussian,p) :
            norm_ready && ((batch && batch->evaluate_row(in)) || evaluate(in,deadline,&cache));
        if(!ok && !gaussian && !at_center && fmpq_cmp_ui(in.x,16)>=0)
            ok=density_tail(in,norm,geometry,deadline);
        if(!ok && reduced && !design && norm_ready && !at_center)
            ok=density_saddle(in,deadline,saddle_cache);
        if(!ok) return R_NilValue;
        if (use_cache) cache_by_radius.remember(in);
        out.put(i,in.result);
    }
    if(Clock::now()>=deadline) return R_NilValue;
    return out.object;
}
