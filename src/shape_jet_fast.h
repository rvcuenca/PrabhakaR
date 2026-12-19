// Included inside sj. Coefficients are balls in ascending powers of -q.
// A prepared table is immutable during evaluation. Only exact binary64 q
// values inside the source plan's certified radius may reach this kernel.
template<unsigned N> struct FastHornerFor {
    using Row = std::array<double, N>;

    template<class Plan>
    void prepare(const Plan& plan, double qmax_upper) {
        coeff.clear();
        ready = false;
        if (!std::isfinite(qmax_upper) || qmax_upper < 0 || subnormal(qmax_upper) || plan.coef.empty())
            return;
        max_q = qmax_upper;
        scale = 0;
        const double zmax = std::frexp(max_q, &scale);
        // Bound k*scale before casting to the native FLINT signed word.
        if (plan.coef.size() > static_cast<std::size_t>(
                std::numeric_limits<slong>::max() / 1075)) return;

        coeff.resize(plan.coef.size());
        // Tiers give tighter absolute roundoff bounds for smaller radii.
        // Each tier is valid everywhere up to its own upper endpoint.
        for (unsigned tier = 0; tier < tiers; ++tier)
            z_limit[tier] = std::ldexp(zmax, -static_cast<int>(tier));

        A scaled, rounded, difference;
        D bound;
        Magnitude z, size, error, absolute, uncertainty, operation_error, margin, tail;
        // At each Horner step allow four smallest normal numbers. This also
        // covers subnormal intermediates on machines flushing them to zero.
        mag_set_ui_2exp_si(margin.x, 4, -1022);
        for (unsigned j = 0; j < N; ++j) {
            for (unsigned tier = 0; tier < tiers; ++tier) {
                mag_set_d(z.x, z_limit[tier]);
                mag_zero(size.x);
                mag_zero(error.x);
                for (std::size_t k = coeff.size(); k-- > 0;) {
                    arb_mul_2exp_si(scaled, plan.coef[k][j],
                                    static_cast<slong>(k) * scale);
                    const double c = arf_get_d(arb_midref(static_cast<arb_ptr>(scaled)), ARF_RND_NEAR);
                    if (!std::isfinite(c)) return;
                    coeff[k][j] = c;
                    arb_set_d(rounded, c);
                    arb_sub(difference, scaled, rounded, 96);
                    arb_get_mag(uncertainty.x, difference);
                    mag_set_d(absolute.x, std::fabs(c));
                    mag_mul(size.x, size.x, z.x);
                    mag_add(size.x, size.x, absolute.x);
                    // size bounds |c|+zmax*|computed previous value|.
                    // Keep multiplication, addition, and rounded result finite.
                    if (mag_cmp_2exp_si(size.x, 1022) > 0) return;
                    mag_mul_2exp_si(operation_error.x, size.x, -50);
                    mag_add(operation_error.x, operation_error.x, margin.x);
                    mag_add(size.x, size.x, operation_error.x);
                    mag_mul(error.x, error.x, z.x);
                    mag_add(error.x, error.x, uncertainty.x);
                    mag_add(error.x, error.x, operation_error.x);
                }
                arb_get_mag(tail.x, plan.remainder(j));
                mag_add(error.x, error.x, tail.x);
                arf_set_mag(bound, error.x);
                bounds[tier][j] = arf_get_d(bound, ARF_RND_CEIL);
                if (!std::isfinite(bounds[tier][j])) return;
            }
        }
        ready = true;
    }

    bool eval(double q, double eps_lower, double value[12], double error[12],
              int first = 0, int last = N) const {
        if (first < 0 || last > int(N) || first >= last) return false;
        if (!ready || !std::isfinite(q) || subnormal(q) || q < 0 || q > max_q || !(eps_lower > 0))
            return false;
        const double z = std::scalbn(q, -scale);
        // Multiplication by a power of two must be exact. A subnormal z
        // could be treated as zero in the subsequent hardware product.
        if (q != 0 && (z == 0 || subnormal(z) || std::scalbn(z, scale) != q))
            return false;
        if (z > z_limit[0]) return false;
        unsigned tier = 0;
        while (tier + 1 < tiers && z <= z_limit[tier + 1]) ++tier;
        for (int j = first; j < last; ++j)
            if (!(bounds[tier][j] <= eps_lower)) return false;
        Row y = coeff.back();
        for (std::size_t k = coeff.size() - 1; k-- > 0;)
            for (int j = first; j < last; ++j)
                y[j] = coeff[k][j] - z * y[j];
        for (int j = first; j < last; ++j) {
            if (!std::isfinite(y[j])) return false;
            value[j] = y[j];
            error[j] = bounds[tier][j];
        }
        return true;
    }

private:
    static bool subnormal(double x) {
        std::uint64_t bits;
        std::memcpy(&bits, &x, sizeof(bits));
        bits &= UINT64_C(0x7fffffffffffffff);
        return bits != 0 && bits < UINT64_C(0x0010000000000000);
    }
    struct Magnitude {
        mag_t x;
        Magnitude() { mag_init(x); }
        ~Magnitude() { mag_clear(x); }
        Magnitude(const Magnitude&) = delete;
        Magnitude& operator=(const Magnitude&) = delete;
    };
    static constexpr unsigned tiers = 4;
    std::vector<Row> coeff;
    std::array<Row, tiers> bounds;
    std::array<double, tiers> z_limit;
    double max_q = 0;
    int scale = 0;
    bool ready = false;
};

using FastHorner=FastHornerFor<12>;
