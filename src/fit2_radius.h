// Included after Geometry and Layout in model.h. A finite binary64 observation
// and a trailing 1 are dyadics. For each row, store all products of their
// common-denominator integer numerators. This design is independent of theta.
struct Fit2RadiusDesign {
    int n, d, terms;
    std::unique_ptr<Z[]> monomials;
    std::vector<slong> twice_exponent;

    Fit2RadiusDesign(SEXP x, int rows, int dim) : n(rows), d(dim),
        terms((d+1)*(d+2)/2), monomials(std::make_unique<Z[]>(size_t(n)*terms)),
        twice_exponent(n) {
        const int k=d+1;
        auto row=std::make_unique<Z[]>(k);
        std::vector<int> exponent(k,0);
        for(int i=0;i<n;++i) {
            if ((i & 255)==0) Rcpp::checkUserInterrupt();
            int bits=0;
            for(int j=0;j<d;++j) {
                const double v=coordinate(x,i+static_cast<R_xlen_t>(n)*j);
                if(!std::isfinite(v)) throw InvalidPN("fitter requires finite observations");
                Q q;
                exact_double(q,v);
                exponent[j]=static_cast<int>(fmpz_bits(fmpq_denref(q))-1);
                bits=std::max(bits,exponent[j]);
                fmpz_set(row[j],fmpq_numref(q));
            }
            fmpz_one(row[d]);
            for(int j=0;j<k;++j) fmpz_mul_2exp(row[j],row[j],bits-exponent[j]);
            twice_exponent[i]=2L*bits;
            int at=0;
            for(int j=0;j<k;++j) for(int l=0;l<=j;++l) {
                fmpz_mul(monomials[size_t(i)*terms+at],row[j],row[l]);
                ++at;
            }
        }
    }
};

// L D L' = Sigma. With M=[I,-mu], u is the homogeneous quadratic
// form x_aug' M' L^(-T) D^(-1) L^(-1) M x_aug / 2.
// All operations including the final reduction are exact. Off-diagonal
// coefficients are doubled because each monomial is stored only once.
struct Fit2RadiusForm {
    const Fit2RadiusDesign& design;
    std::unique_ptr<Z[]> coefficient;
    Z denominator;
    explicit Fit2RadiusForm(const Fit2RadiusDesign& X,const Geometry& g) :
        design(X), coefficient(std::make_unique<Z[]>(X.terms)) {
        const int d=X.d,k=d+1;
        auto forward=std::make_unique<Q[]>(d*k);
        Q t;
        for(int j=0;j<d;++j) {
            fmpq_one(forward[j*k+j]);
            fmpq_neg(forward[j*k+d],g.location[j]);
            for(int l=0;l<j;++l) for(int h=0;h<k;++h) {
                fmpq_mul(t,g.lower[j*d+l],forward[l*k+h]);
                fmpq_sub(forward[j*k+h],forward[j*k+h],t);
            }
        }
        auto coeff=std::make_unique<Q[]>(X.terms);
        fmpz_one(denominator);
        int at=0;
        for(int j=0;j<k;++j) for(int l=0;l<=j;++l) {
            for(int h=0;h<d;++h) {
                fmpq_mul(t,forward[h*k+j],forward[h*k+l]);
                fmpq_div(t,t,g.lower[h*d+h]);
                fmpq_add(coeff[at],coeff[at],t);
            }
            if(j==l) fmpq_div_2exp(coeff[at],coeff[at],1);
            fmpz_lcm(denominator,denominator,fmpq_denref(coeff[at]));
            ++at;
        }
        for(int j=0;j<X.terms;++j) {
            fmpz_divexact(coefficient[j],denominator,fmpq_denref(coeff[j]));
            fmpz_mul(coefficient[j],coefficient[j],fmpq_numref(coeff[j]));
        }
    }
    void half_radius(Q& out,int i) const {
        Z numerator,den;
        const Z* monomials=design.monomials.get()+size_t(i)*design.terms;
        for(int j=0;j<design.terms;++j) fmpz_addmul(numerator,monomials[j],coefficient[j]);
        fmpz_mul_2exp(den,denominator,design.twice_exponent[i]);
        fmpq_set_fmpz_frac(out,numerator,den);
    }
};
