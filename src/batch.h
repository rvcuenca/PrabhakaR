// For fixed positive CM shape the even Taylor polynomial is an upper bound,
// and subtracting the next (positive) monomial gives a lower bound. These
// inequalities follow by integrating the Taylor remainder of exp(-x*t)
// against the positive Bernstein measure, without comparing consecutive terms.
class BatchTaylor {
    static constexpr slong bits = 160;
    static constexpr std::array<int, 4> degrees = {12, 28, 60, 124};
    std::array<std::unique_ptr<P>, 4> polys;
    std::array<A, 4> next_coef;
    std::array<double, 4> log_coef{};
    A rise;
    P coefficients;
    int computed = -1;
    bool initialized = false;

    void prepare(const Input& in) {
        const double a = fmpq_get_d(in.a);
        const double b = fmpq_get_d(in.b);
        const double g = fmpq_get_d(in.g);
        for (std::size_t j = 0; j < degrees.size(); ++j) {
            const int k = degrees[j] + 1;
            log_coef[j] = std::lgamma(g + k) - std::lgamma(g) -
                std::lgamma(k + 1) - std::lgamma(b + a * k);
        }
        arb_one(rise);
        initialized = true;
    }

    void extend(const Input& in, std::size_t index) {
        if (polys[index]) return;
        A coefficient, factor;
        Q argument;
        const int k_max = degrees[index] + 1;
        for (int k = computed + 1; k <= k_max; ++k) {
            if (k > 0) {
                fmpq_add_ui(argument, in.g, k - 1);
                arb_set_fmpq(factor, argument, bits);
                arb_mul(rise, rise, factor, bits);
                arb_div_ui(rise, rise, k, bits);
            }
            fmpq_mul_ui(argument, in.a, k);
            fmpq_add(argument, argument, in.b);
            arb_set_fmpq(factor, argument, bits);
            arb_rgamma(coefficient, factor, bits);
            arb_mul(coefficient, coefficient, rise, bits);
            arb_poly_set_coeff_arb(coefficients, k, coefficient);
        }
        computed = std::max(computed, k_max);
        polys[index] = std::make_unique<P>();
        arb_poly_set_trunc(*polys[index], coefficients, k_max);
        arb_poly_get_coeff_arb(next_coef[index], coefficients, k_max);
    }

public:
    bool evaluate_row(Input& in) {
        if (fmpq_sgn(in.x) <= 0 || fmpq_cmp_ui(in.x, 8) > 0 ||
            fmpq_cmp_ui(in.b, 256) > 0 || fmpq_cmp_ui(in.g, 256) > 0) return false;
        if (!initialized) prepare(in);
        const double log_x = std::log(fmpq_get_d(in.x));
        const double log_tol = std::log(fmpq_get_d(in.eps));
        for (std::size_t j = 0; j < degrees.size(); ++j) {
            const int k = degrees[j] + 1;
            // Only a work estimate. A candidate must pass certify() on its
            // actual outward enclosure and the requested output scale.
            if (!(log_coef[j] + k * log_x <= log_tol + 1)) continue;
            extend(in, j);
            A x, negative_x, even, odd, term;
            arb_set_fmpq(x, in.x, bits);
            arb_neg(negative_x, x);
            arb_poly_evaluate(even, *polys[j], negative_x, bits);
            arb_pow_ui(term, x, k, bits);
            arb_mul(term, term, next_coef[j], bits);
            arb_sub(odd, even, term, bits);
            if (!arb_is_finite(odd) || !arb_is_finite(even)) return false;
            I interval;
            arb_get_lbound_arf(interval.lo, odd, bits);
            arb_get_ubound_arf(interval.hi, even, bits);
            if (arf_sgn(interval.lo) < 0) arf_zero(interval.lo);
            if (certify(in, interval, nullptr, bits)) return true;
        }
        return false;
    }
};

// Retain at most one shape's 160-bit coefficient enclosures between R calls.
// The density may share coefficients with the kernel after canonicalization.
// Geometry, tolerance, scale, point values, and results remain call-local.
class ShapeSeriesCache {
    bool keyed = false;
    Q alpha, beta, gamma;
    std::unique_ptr<BatchTaylor> table;
public:
    BatchTaylor* select(const Input& in, bool large_batch) {
        const bool same = keyed && fmpq_equal(alpha, in.a) &&
            fmpq_equal(beta, in.b) && fmpq_equal(gamma, in.g);
        if (!same) {
            table.reset();
            fmpq_set(alpha, in.a);
            fmpq_set(beta, in.b);
            fmpq_set(gamma, in.g);
            keyed = true;
        }
        // An isolated short call uses the scalar evaluator. Build only when
        // requested by a batch or the same exact shape is requested again.
        if ((same || large_batch) && !table) table = std::make_unique<BatchTaylor>();
        return table.get();
    }
};

BatchTaylor* shape_series(const Input& in, R_xlen_t size) {
    static ShapeSeriesCache cache;
    return cache.select(in, size >= 16);
}

// Fixed-shape batches may revisit a radius (including antipodal points).
// A hash of the low limbs only indexes the table. The exact rational comparison decides
// whether a previously certified result can be reused.
class RadiusCache {
    struct Entry {
        Q radius;
        Result result;
    };
    std::unordered_map<std::uint64_t, std::unique_ptr<Entry>> rows;

    static std::uint64_t key(const Q& radius) {
        const auto* q = static_cast<const fmpq*>(radius);
        const std::uint64_t numerator = fmpz_get_ui(fmpq_numref(q));
        const std::uint64_t denominator = fmpz_get_ui(fmpq_denref(q));
        return numerator * UINT64_C(11400714819323198485) + denominator;
    }
public:
    bool lookup(Input& in) const {
        auto it = rows.find(key(in.x));
        if (it == rows.end() || !fmpq_equal(it->second->radius, in.x)) return false;
        in.result = it->second->result;
        return true;
    }
    void remember(const Input& in) {
        if (rows.size() >= 512) return;
        auto& slot = rows[key(in.x)];
        if (!slot) slot = std::make_unique<Entry>();
        fmpq_set(slot->radius, in.x);
        slot->result = in.result;
    }
};
