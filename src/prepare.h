// Included after core.cpp defines its exact binary64 and geometry helpers.
namespace prabhakar { namespace {
std::string fraction_text(const Q& x) {
    std::unique_ptr<char,decltype(&flint_free)> p(fmpq_get_str(nullptr,10,x),flint_free);
    return std::string(p.get());
}

// Input is ordered by name in R. Integer and double values are lifted
// independently, before any products, reciprocals or subtractions.
Rcpp::List active_law(const std::string& id, SEXP s) {
    using Rcpp::Named;
    if (id=="gaussian") return Rcpp::List::create(Named("family")=id);
    int n = id=="student" ? 1 :
        (id=="linked" || id=="linked_c" || id=="beta") ? 2 :
        (id=="ordinary" || id=="ordinary_b") ? 3 : 0;
    if (!n || !plain_numeric(s) || XLENGTH(s)!=n)
        throw InvalidPN("Invalid active shape");
    Q a,t,v,b,delta,weight;
    auto get=[&](Q& q, int i){
        double x;
        if(!number(s,i,x) || !(x>0)) throw InvalidPN("Shape coordinates must be positive");
        exact_double(q,x);
    };
    get(a,0);
    if(n==1 || id=="linked" || id=="linked_c"){
        if(n>1){
            get(t,1);
            if(id=="linked") fmpq_div(weight,a,t);
            else fmpq_mul(weight,a,t);
            if (fmpq_cmp_ui(weight,1)>=0) throw InvalidPN("Linked shape needs k > a");
        } else fmpq_zero(weight);
        return Rcpp::List::create(Named("family")=n==1 ? "student":"linked",
            Named("a")=fraction_text(a),Named("weight")=fraction_text(weight));
    }
    if (id=="beta") fmpq_one(t);
    else {
        get(t,1);
        if(fmpq_cmp_ui(t,1)>=0) throw InvalidPN("ordinary requires 0 < alpha < 1");
    }
    get(v,n-1);
    fmpq_mul(b,a,t);
    if (id=="ordinary_b"){
        fmpq_sub(delta,v,b);
        if(fmpq_sgn(delta)<=0) throw InvalidPN("delta must be positive");
        fmpq_set(b,v);
    } else {
        fmpq_set(delta,v);
        fmpq_add(b,b,delta);
    }
    return Rcpp::List::create(Named("family")=n==2 ? "beta":"ordinary",
        Named("alpha")=fraction_text(t), Named("a")=fraction_text(a),
        Named("b")=fraction_text(b),Named("delta")=fraction_text(delta));
}

// Exact positive definiteness of Omega is independent of optional
// normalized displays. For sampling, apply the same dyadic reserve
// as .draw_guard. Failure returns to R to distinguish an invalid
// matrix from a valid model with insufficient sampling resolution.
bool compact_geometry(int d, SEXP mu, SEXP sigma, bool draw) {
    Geometry test(d);
    Q t,buffer;
    for (int i=0;i<d;++i) {
        double m=0;
        if(!number(mu,i,m)) throw InvalidPN("Invalid location");
        for(int j=0;j<=i;++j) {
            double a,b;
            if(!number(sigma,i+j*d,a) || !number(sigma,j+i*d,b) || a!=b)
                throw InvalidPN("Invalid scatter matrix");
            // Binary64 equality can trigger the coordinate-level
            // sampling guard even when the exact LDL reserve is positive.
            if(draw && i==j && (!(a>0) || std::abs(m)*0x1p-52>=std::sqrt(a)))
                return false;
            exact_double(test.lower[i*d+j],a);
        }
        if(draw){
            auto& diag=test.lower[i*d+i];
            fmpq_mul_ui(t,diag,d);
            fmpq_div_2exp(buffer,t,84);
            exact_double(t,m);
            fmpq_mul(t,t,t);
            fmpq_div_2exp(t,t,104);
            fmpq_add(buffer,buffer,t);
            fmpq_sub(diag,diag,buffer);
        }
    }
    try { if (draw) test.factor(); else test.fit_factor(); }
    catch(const InvalidPN&) { return false; }
    return true;
}
}}

namespace prabhakar { namespace {
// This path builds no model for export. Only plain native lists without
// coordinate labels qualify. Any unrecognized field, class, tag or shape
// routes back to the general validator before using an RNG.
SEXP direct_law(SEXP model,bool draw) {
    if(TYPEOF(model)!=VECSXP || Rf_isObject(model) ||
       Rf_getAttrib(model,R_DimSymbol)!=R_NilValue) return R_NilValue;
    const auto n=XLENGTH(model);
    if(n!=3 && n!=4) return R_NilValue;
    SEXP fields=Rf_getAttrib(model,R_NamesSymbol);
    if(TYPEOF(fields)!=STRSXP || XLENGTH(fields)!=n) return R_NilValue;
    SEXP mu=R_NilValue, W=R_NilValue, family=R_NilValue, s=R_NilValue;
    int mask=0;
    for (int i=0;i<n;++i) {
        const char* tag=CHAR(STRING_ELT(fields,i));
        if(!std::strcmp(tag,"mu")) {mu=VECTOR_ELT(model,i); mask|=1;}
        else if(!std::strcmp(tag,"Omega")) {W=VECTOR_ELT(model,i); mask|=2;}
        else if(!std::strcmp(tag,"family")) {family=VECTOR_ELT(model,i); mask|=4;}
        else if(!std::strcmp(tag,"shape")) {s=VECTOR_ELT(model,i); mask|=8;}
        else return R_NilValue;
    }
    if(mask!=(n==3 ? 7:15) || TYPEOF(family)!=STRSXP || XLENGTH(family)!=1 ||
       !unadorned(family) || Rf_isObject(family) || STRING_ELT(family,0)==NA_STRING ||
       !plain_numeric(mu) || Rf_getAttrib(mu,R_NamesSymbol)!=R_NilValue ||
       Rf_getAttrib(mu,R_DimSymbol)!=R_NilValue || !plain_numeric(W) ||
       Rf_getAttrib(W,R_DimNamesSymbol)!=R_NilValue ||
       Rf_getAttrib(W,Rf_install("pnd_scatter"))!=R_NilValue) return R_NilValue;
    int d,nc;
    if(!matrix_dims(W,d,nc) || d!=nc || d>max_pnd_dim || XLENGTH(mu)!=d) return R_NilValue;
    const char* id=CHAR(STRING_ELT(family,0));
    if(!std::strcmp(id,"gaussian")) {
        if(s!=R_NilValue) return R_NilValue;
    } else {
        if(!plain_numeric(s) || Rf_getAttrib(s,R_DimSymbol)!=R_NilValue) return R_NilValue;
        auto keys=Rf_getAttrib(s,R_NamesSymbol);
        if(TYPEOF(keys)!=STRSXP || XLENGTH(s)!=XLENGTH(keys) ||
           XLENGTH(s)<1 || XLENGTH(s)>3 || std::strcmp(CHAR(STRING_ELT(keys,0)),"a"))
            return R_NilValue;
        auto is=[&](int j,const char* target){
            return j<XLENGTH(keys) && !std::strcmp(CHAR(STRING_ELT(keys,j)),target);
        };
        if(!std::strcmp(id,"student")) {
            if(XLENGTH(s)!=1) return R_NilValue;
        } else if(!std::strcmp(id,"linked")) {
            if(XLENGTH(s)!=2 || !is(1,"k")) return R_NilValue;
        } else if(!std::strcmp(id,"beta")) {
            if(XLENGTH(s)!=2 || !is(1,"delta")) return R_NilValue;
        } else if(!std::strcmp(id,"ordinary")) {
            if(XLENGTH(s)!=3 || !is(1,"alpha") || !is(2,"delta")) return R_NilValue;
        } else return R_NilValue;
    }
    if (!compact_geometry(d,mu,W,draw)) return R_NilValue;
    using Rcpp::Named;
    auto law=active_law(id,s);
    auto geom=Rcpp::List::create(Named("mu")=mu,Named("Omega")=W,Named("d")=d);
    return Rcpp::List::create(Named("law")=law,Named("m")=geom,
        Named("conversion")=Rcpp::List::create(Named("status")="native"));
}
}}
