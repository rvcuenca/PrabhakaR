// Directed elementary bounds for the guarded R fitter. No FLINT objects pass
// through this interface. All input fractions are base ten, all outputs exact.
#include <Rcpp.h>
#include <gmp.h>
#include <mpfr.h>
#include <vector>
#include <string>

namespace {
struct FitReal {
    mpfr_t value;
    explicit FitReal(int bits) { mpfr_init2(value, bits); }
    ~FitReal() { mpfr_clear(value); }
    FitReal(const FitReal&) = delete;
};
struct FitFraction {
    mpq_t value;
    FitFraction() { mpq_init(value); }
    ~FitFraction() { mpq_clear(value); }
    FitFraction(const FitFraction&) = delete;
    std::string text() const {
        std::vector<char> out(mpz_sizeinbase(mpq_numref(value), 10) +
                              mpz_sizeinbase(mpq_denref(value), 10) + 4);
        return mpq_get_str(out.data(), 10, value);
    }
};
}
// [[Rcpp::export(rng = false)]]
Rcpp::CharacterVector fit_mpfr_endpoint(Rcpp::CharacterVector inputs, std::string op,
                                        bool upper, int bits) {
    if (bits < 64 || bits > 1048576) Rcpp::stop("Invalid endpoint precision.");
    const auto rnd = upper ? MPFR_RNDU : MPFR_RNDD;
    FitReal z(bits);
    FitFraction q;
    Rcpp::CharacterVector out(inputs.size());
    for (R_xlen_t i = 0; i < inputs.size(); ++i) {
        if (i % 256 == 0) Rcpp::checkUserInterrupt();
        if (Rcpp::CharacterVector::is_na(inputs[i])) Rcpp::stop("Missing rational.");
        const std::string text = Rcpp::as<std::string>(inputs[i]);
        if (mpq_set_str(q.value, text.c_str(), 10) != 0 || mpz_sgn(mpq_denref(q.value)) <= 0)
            Rcpp::stop("Invalid rational for directed endpoint.");
        mpq_canonicalize(q.value);
        mpfr_set_q(z.value, q.value, rnd);
        if (op == "log2pi" || op == "logpi") {
            mpfr_const_pi(z.value, rnd);
            if (op == "log2pi") mpfr_mul_2ui(z.value, z.value, 1, rnd);
            mpfr_log(z.value, z.value, rnd);
        } else if (op == "log" && mpq_sgn(q.value) > 0) {
            mpfr_log(z.value, z.value, rnd);
        } else if (op == "log1p" && mpq_cmp_si(q.value, -1, 1) > 0) {
            mpfr_log1p(z.value, z.value, rnd);
        } else if (op == "exp") {
            mpfr_exp(z.value, z.value, rnd);
        } else if (op == "lgamma2" && mpq_cmp_ui(q.value, 2, 1) >= 0) {
            // log Gamma is increasing for x >= 2. Smaller arguments are
            // translated using the exact gamma recurrence in R.
            mpfr_lngamma(z.value, z.value, rnd);
        } else Rcpp::stop("Invalid operation or domain for a directed endpoint.");
        if (!mpfr_number_p(z.value) || (op == "exp" && mpfr_zero_p(z.value)))
            Rcpp::stop("Elementary endpoint outside materialization budget.");
        if (!mpfr_zero_p(z.value) &&
            (mpfr_get_exp(z.value) > 1000000 || mpfr_get_exp(z.value) < -1000000))
            Rcpp::stop("Elementary endpoint outside materialization budget.");
        mpfr_get_q(q.value, z.value);
        out[i] = q.text();
    }
    return out;
}
