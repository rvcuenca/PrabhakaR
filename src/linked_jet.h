// Included in the native evaluator's private namespace after the Arb aliases.
#ifndef PRABHAKAR_LINKED_JET_H
#define PRABHAKAR_LINKED_JET_H
namespace linked_jet {

struct Ball {
    A value;
    slong bits;
    explicit Ball(slong precision) : bits(precision) {}
    Ball(slong precision, slong integer) : bits(precision) { arb_set_si(value, integer); }
    Ball(slong precision, const Q& rational) : bits(precision) {
        arb_set_fmpq(value, rational, precision);
    }
    Ball(const Ball& other) : bits(other.bits) { arb_set(value, other.value); }
    Ball& operator=(const Ball& other) {
        bits = other.bits;
        arb_set(value, other.value);
        return *this;
    }
};
inline Ball operator+(const Ball& x, const Ball& y) {
    Ball z(x.bits); arb_add(z.value, x.value, y.value, x.bits); return z;
}
inline Ball operator-(const Ball& x, const Ball& y) {
    Ball z(x.bits); arb_sub(z.value, x.value, y.value, x.bits); return z;
}
inline Ball operator-(const Ball& x) {
    Ball z(x.bits); arb_neg(z.value, x.value); return z;
}
inline Ball operator*(const Ball& x, const Ball& y) {
    Ball z(x.bits); arb_mul(z.value, x.value, y.value, x.bits); return z;
}
inline Ball operator/(const Ball& x, const Ball& y) {
    Ball z(x.bits); arb_div(z.value, x.value, y.value, x.bits); return z;
}
inline Ball log_ball(const Ball& x) {
    Ball z(x.bits); arb_log(z.value, x.value, x.bits); return z;
}
inline Ball exp_ball(const Ball& x) {
    Ball z(x.bits); arb_exp(z.value, x.value, x.bits); return z;
}

// log (a)_s, its first derivative and its second derivative in a.
inline std::array<Ball,3> rising_log(const Ball& a, int d) {
    const Ball one(a.bits, 1), two(a.bits, 2);
    std::array<Ball,3> result{Ball(a.bits), Ball(a.bits), Ball(a.bits)};
    if (d % 2 == 0) {
        Ball product(one);
        for (int k = 0; k < d/2; ++k) {
            const Ball ak = a + Ball(a.bits, k);
            const Ball inv = one / ak;
            product = product * ak;
            result[1] = result[1] + inv;
            result[2] = result[2] - inv * inv;
        }
        result[0] = log_ball(product);
        return result;
    }
    const Ball s = Ball(a.bits, d) / two;
    const Ball as = a + s;
    P argument, left, right;
    arb_poly_set_coeff_si(argument, 1, 1);
    arb_poly_set_coeff_arb(argument, 0, a.value);
    arb_poly_lgamma_series(left, argument, 3, a.bits);
    arb_poly_set_coeff_arb(argument, 0, as.value);
    arb_poly_lgamma_series(right, argument, 3, a.bits);
    for (int i = 0; i < 3; ++i) {
        Ball l(a.bits), r(a.bits);
        arb_poly_get_coeff_arb(l.value, left, i);
        arb_poly_get_coeff_arb(r.value, right, i);
        result[i] = r - l;
    }
    result[2] = two * result[2];
    return result;
}

} // namespace linked_jet

// E[T^s exp(-qT)] at s=d/2 and s+1, with T of unit mean.
// The lower-dimensional linked law supplies all tangential derivatives.
// A gamma-normalization correction supplies the inward second u derivative.
inline void linked_shape_row(std::array<A,12>& out, const Q& rho_input,
                             const Q& v_input, const Q& radius_input,
                             int d, slong bits) {
    using linked_jet::Ball;
    using linked_jet::log_ball;
    using linked_jet::exp_ball;
    const Ball one(bits, 1), two(bits, 2);
    const Ball rho(bits, rho_input), c(bits, v_input), q(bits, radius_input);
    const Ball s = Ball(bits, d)/two;
    const Ball a = one/rho, ma = one+c, mc = a, m = a*ma, h = m+q;
    const Ball invh = one/h, t = q/h, th = t/h;
    const Ball a_r = -a*a, a_rr = two*a*a*a;
    auto rising = linked_jet::rising_log(a, d);
    const Ball log_ratio = log_ball(m/h);
    Ball g = exp_ball(rising[0] + a*log_ratio - s*log_ball(h));
    Ball psi = rising[1];
    std::array<Ball,3> y{Ball(bits), Ball(bits), Ball(bits)};
    for (int j = 0; j <= 2; ++j) {
        const Ball z = s + Ball(bits, j), az = a+z;
        const Ball D = z-az*t, w = one+c*D;
        y[j] = g*w;
        if (j == 2) break;

        // L = log g. Derivatives of L(a,m) followed by m=a(1+c).
        const Ball lm = a/m - az*invh;
        const Ball la = psi + log_ratio + lm*ma, lc = lm*mc;
        const Ball da = -t + az*th*ma, dc = az*th*mc;
        const Ball wa = c*da, wc = D+c*dc;
        const Ball ya = g*(w*la+wa), yc = g*(w*lc+wc);
        const Ball yr = ya*a_r;
        arb_set(out[3*j], yr.value);
        arb_set(out[3*j+1], yc.value);
        arb_set(out[3*j+2], yc.value);

        if (j == 0) {
            const Ball lam = one/m-invh;
            const Ball lmm = -(a/(m*m)) + az*invh*invh;
            const Ball laa = rising[2] + two*lam*ma + lmm*ma*ma;
            const Ball lac = lam*mc + lmm*ma*mc + lm, lcc = lmm*mc*mc;
            const Ball dmm = -two*az*th*invh;
            const Ball waa = c*(two*th*ma+dmm*ma*ma);
            const Ball wac = da+c*(th*mc+dmm*ma*mc+az*th);
            const Ball wcc = two*dc+c*dmm*mc*mc;
            const Ball yaa = g*(w*(laa+la*la)+two*wa*la+waa);
            const Ball yac = g*(w*(lac+la*lc)+wa*lc+wc*la+wac);
            const Ball ycc = g*(w*(lcc+lc*lc)+two*wc*lc+wcc);
            const Ball yrr = yaa*a_r*a_r+ya*a_rr, yrc = yac*a_r;
            arb_set(out[6], yrr.value);
            arb_set(out[7], yrc.value);
            arb_set(out[8], yrc.value);
            arb_set(out[9], ycc.value);
            arb_set(out[10], ycc.value);
            arb_set(out[11], ycc.value);
        }
        g = g*az*invh;
        psi = psi+one/az;
    }
    // (s+q*d/dq)(s-1+q*d/dq)Y_s transforms the factor z(z-1).
    const Ball shifted = s*(s-one)*y[0] - two*s*q*y[1] + q*q*y[2];
    Ball zeta2(bits);
    arb_zeta_ui(zeta2.value, 2, bits);
    const Ball correction = zeta2*shifted/(c*c);
    arb_sub(out[9], out[9], correction.value, bits);
}
// Relative first derivative on the Student axis and at the Gaussian vertex.
// Only entries 0..5 are produced. No Hessian is defined by this function.
inline void axis_gradient_row(std::array<A,12>& out, const Q& rho_input,
                              const Q& radius_input, int dim, slong bits) {
    using linked_jet::Ball;
    using linked_jet::log_ball;
    using linked_jet::exp_ball;
    const Ball one(bits, 1), two(bits, 2);
    const Ball s = Ball(bits, dim)/two, q(bits, radius_input);
    if (fmpq_is_zero(rho_input)) {
        const Ball weight = exp_ball(-q)/two;
        for (int j=0; j<2; ++j) {
            const Ball z = s+Ball(bits,j);
            const Ball coefficient = weight*(z*(z-one)-two*z*q+q*q);
            arb_set(out[3*j], coefficient.value);
            arb_neg(out[3*j+1], coefficient.value);
            arb_zero(out[3*j+2]);
        }
        return;
    }
    const Ball a = one/Ball(bits,rho_input), h = a+q;
    const Ball log_ratio = log_ball(a/h);
    auto rising = linked_jet::rising_log(a, dim);
    Ball y = exp_ball(rising[0]+a*log_ratio-s*log_ball(h)), psi = rising[1];
    for (int j=0; j<2; ++j) {
        const Ball z = s+Ball(bits,j), az = a+z;
        const Ball next = y*az/h, next2 = next*(az+one)/h;
        const Ball dr = -a*a*y*(psi+log_ratio+one-az/h);
        const Ball du = -(z*(z-one)*y-two*z*q*next+q*q*next2)/two;
        arb_set(out[3*j], dr.value);
        arb_set(out[3*j+1], du.value);
        arb_zero(out[3*j+2]);
        y = next;
        psi = psi+one/az;
    }
}
#endif
