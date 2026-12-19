// Included inside namespace pn32. The shape box is physical and 0 <= r <= 1.
// r=1/(1+u). The returned pair is (log A_0, A_1/A_0), where
// A_j = g_j(u)/r^(a+d/2+j), with the continuous extension at r=0. With only0, the unused ratio is 1.
struct Z32 {
    acb_t z;
    Z32() { acb_init(z); }
    ~Z32() { acb_clear(z); }
    Z32(const Z32&) = delete;
    Z32& operator=(const Z32&) = delete;
};

inline void check32_complex(const Z32& z) {
    if (!acb_is_finite(z.z)) throw Miss();
}

inline void principal32_log(Z32& out, const Z32& arg) {
    check32_complex(arg);
    if (arb_contains_zero(acb_imagref(arg.z)) &&
        !arb_is_positive(acb_realref(arg.z))) throw Miss();
    acb_log(out.z, arg.z, pr);
    check32_complex(out);
}

inline B max32_radial(const B& a, const B& b) {
    B v;
    arb_max(v, a, b, pr);
    fin(v);
    return v;
}

// For w = rho + i x, f_K = exp(w^2) w^(1-2 delta)
//                     * (1-r+r m w^(2 alpha))^(-K).
// This returns H(rho) such that |f_K| <= exp(H(rho)-x^2/2).
inline B strip32_radial(const B& rho, const B& K, const B& one_minus_r,
                        const B& rm, const B& twice_alpha, const B& power) {
    const B rho2 = rho*rho;
    const B lower = one_minus_r + rm*powb(rho,twice_alpha);
    pos(lower);
    const B w = max32_radial(rho2,K+power);
    pos(w);
    const B y = rho2 + power*logb(rho) - K*logb(lower) +
                B(0.5)*(w*logb(w/rho2)+rho2-w);
    fin(y);
    return y;
}

inline std::pair<B,B> radial(int family, const B& a, const B& v,
                             const B& delta, const B& alpha, const B& r,
                             int d, int level, int rho=1, bool only0=false) {
    if (d<1 || level<0 || family<1 || family>4) throw Miss();
    pos(a);
    fin(r);
    const B one(1), two(2), K = a+B(0.5*d);
    const B one_minus_r = one-r;
    // Student and linked. The linked shape is v=ac, and the raw mixing
    // distribution has gamma(a,1) and gamma(a+1,1) masses 1-v and v.
    if (family<=2) {
        const B mix = family==1 ? B(0) : v;
        const B m = a+mix;
        pos(m);
        const B rm = r*m;
        const B P = one_minus_r+rm;
        pos(P);
        const B shift = (mix/a)*(rm/P);
        const B H0 = one-mix+K*shift;
        pos(H0);
        const B logA = lgb(K)-lgb(a)+a*logb(m)-K*logb(P)+logb(H0);
        const B ratio = (K/P)*(one+shift/H0);
        fin(logA);
        pos(ratio);
        return {logA,ratio};
    }

    // Ordinary and beta share the same parabolic inversion at the selected positive shift.
    const B al = family==3 ? one : alpha;
    pos(al);
    pos(delta);
    const B b = al*a+delta;
    const B logm = logb(a)+lgb(b)-lgb(b+al);
    const B rm = r*expb(logm);
    const B twice_alpha = two*al;
    const B power = one-two*delta;
    const B negK = -K;
    const B pi = pib();

    // With 32-bit level, every node index is < 2^52. Casting these
    // integers to binary64 is exact, and all nonintegral work uses balls.
    static_assert(sizeof(int)<=4, "Use exact integer conversion for wider int");
    const unsigned long long ell = 12ULL+4ULL*static_cast<unsigned>(level);
    unsigned long long T = 1;
    while (T*T < 8ULL*ell) ++T;
    const unsigned long long N = T*ell;
    const B step = one/B(static_cast<double>(ell));
    const B shift(rho);
    const B cutoff(static_cast<double>(T));
    B alias_denom;
    arb_expm1(alias_denom,(shift*pi)/step,pr);
    pos(alias_denom);
    auto error = [&](const B& exponent) {
        auto H = [&](double rho) {
            return strip32_radial(B(rho),exponent,one_minus_r,rm,twice_alpha,power);
        };
        const B edge = max32_radial(H(0.5*rho),H(1.5*rho));
        const B e = B(6)*expb(edge)/alias_denom +
                    two*expb(H(rho)-B(0.5)*cutoff*cutoff)/cutoff;
        fin(e);
        return e;
    };
    const B err0 = error(K), err1 = only0?B():error(K+one);
    B I0, I1;
    Z32 w, lw, w2a, Q, LQ, tmp, exponent, f0, f1;
    for (unsigned long long i=0; i<=N; ++i) {
        const B t = step*B(static_cast<double>(i));
        acb_set_arb_arb(w.z,shift,t);
        principal32_log(lw,w);
        acb_mul_arb(tmp.z,lw.z,twice_alpha,pr);
        acb_exp(w2a.z,tmp.z,pr);
        check32_complex(w2a);
        acb_mul_arb(Q.z,w2a.z,rm,pr);
        acb_add_arb(Q.z,Q.z,one_minus_r,pr);
        principal32_log(LQ,Q);
        acb_set_arb_arb(exponent.z,shift*shift-t*t,two*shift*t);
        acb_addmul_arb(exponent.z,lw.z,power,pr);
        acb_addmul_arb(exponent.z,LQ.z,negK,pr);
        check32_complex(exponent);
        acb_exp(f0.z,exponent.z,pr);
        check32_complex(f0);
        if(!only0)acb_div(f1.z,f0.z,Q.z,pr);
        check32_complex(f1);
        const B& weight = i ? two : one;
        arb_addmul(I0,acb_realref(f0.z),weight,pr);
        arb_addmul(I1,acb_realref(f1.z),weight,pr);
    }
    I0 = I0*step;
    I1 = I1*step;
    arb_add_error(I0,err0);
    arb_add_error(I1,err1);
    pos(I0);
    if(!only0)pos(I1);
    const B logA = lgb(K)+lgb(b)-lgb(a)+a*logm-logb(pi)+logb(I0);
    const B ratio = only0?one:K*I1/I0;
    fin(logA);
    pos(ratio);
    return {logA,ratio};
}
