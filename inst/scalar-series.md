# Scalar ordinary likelihood

This optimization applies to public point likelihoods of order zero in the
ordinary family. Direct nllPN calls opt in with accelerated = TRUE.
Fitting invokes it for scalar trials. The default direct call retains
the prior path and the previous rounding behavior. The generator required by row i is

    F(q) = E[T^h exp(-q T)],  h = d/2,  T = S/m,  m = E[S].

Here q is half the squared scatter distance. The three exact canonical
coordinates are rho, u and v. Write a = 1/rho, alpha = u/(u+v),
b = alpha/(u+v) and m = a Gamma(b)/Gamma(b+alpha). The normalized
precision has E[T]=1. No approximation of a shape or boundary is used
to select an integer recurrence.

## Finite expansion with an absolute remainder

Let c_k = E[T^(h+k)]/k!. For nonnegative q and N >= 1,

    c_k = Gamma(b) Gamma(a+h+k) /
          (Gamma(a) Gamma(b+alpha*(h+k)) m^(h+k) k!),
    |F(q) - sum_{k=0}^{N-1} c_k (-q)^k| <= c_N q^N.

The inequality follows by applying Taylor's theorem to exp(-x) for x >= 0
and integrating the bound x^N/N! against T^h with x=qT. All needed
positive moments exist. No exchange of an infinite sum and an integral,
alternating-term monotonicity, or numerical ratio test is required.

Separate c_k into a numerator U_k and 1/Gamma(y_k), with
y_k=b+alpha*(h+k). The update is U_(k+1)=U_k(a+h+k)/(m(k+1)).
If alpha is exactly r/s in lowest terms and s <= 16, the reciprocal
gamma at k+s equals the reciprocal gamma at k divided by the rising
factorial (y_k)_r. Otherwise evaluate reciprocal gamma directly.
The initialized coefficient table belongs to one model and one precision
tier in this evaluation. It is never shared between public calls.

For q in [l,u] with 0 <= l <= u, F(u) <= F(q) <= F(l) because T is
positive. Enclose the two endpoint polynomials in Arb arithmetic, add
c_N u^N to each radius and take a hull. At q=0 only c_0 is required.
If h=1 and q=0, use the exact value one. Form a logarithm only for a
strictly positive enclosure. The early test on the last term at the
work cap is a cost heuristic. It has no role in accepting an answer.

## Limits and fallback

At outer precisions P from 96 through 512 bits, try the scalar method
for q <= 32. The inner coefficient precision is P or min(P+384,
precision_max). It is rebuilt from the exact shape. Both endpoints
come from the original radius enclosure. A pass uses at most 2,049
coefficients per table including the error term. A failed or excessively
wide series never supplies a partial point estimate.

For finite q > 3 and q >= 16m the existing shifted-contour density
enclosure can be tried first at a stricter relative accuracy. It uses
the exact shape and the same normalization as the prior scalar
tail recovery. The early contour and polynomial routes each require
a finite log enclosure with radius at most 2^(-floor(P/2)-4).
Outside their range or on failure the fused evaluator remains available.
The returned precision_bits denotes the precision of accumulation and
serialization. The final total still has to pass its requested absolute
storage tolerance. On the regular schedule, if a shortcut contributes and storage fails, repeat
the original path at the same outer precision before escalation or refusal.
Elapsed-time exhaustion can still halt work.

See derivative-series.md for the additional precision trial and the
separate opt-in derivative method. Regional bounds and individual posterior
requests continue to use their original methods. Different valid enclosures can
round to adjacent floating-point values or affect a close descent decision.
No timing limit or global optimality claim follows from these error bounds.

## Shared scalar contour in 9025

After a scalar series miss at 1 <= q <= 32, a point of dimension at most
16 at P = 128 through 512 bits may try scalar_midpoint_mellin. This method
uses one shared table per shape and precision pass. The term count reports
the number of nonnegative nodes per row, including the origin. Cache reuse
does not imply independent node construction for each such row. Both the
table and the row evaluation honor the soft deadline. The precision
trial described in derivative-series.md includes this shortcut.

Let c = (a+h)/2, B = b+alpha(h-c), and l = log(m/q). By Mellin inversion
of exp(-x) and the precision moment formula, F(q) equals

    Gamma(b) exp(c l) Gamma(c)^2 / (Gamma(a) m^h Gamma(B)) times J,
    J = integral H(t) dt / (2 pi) over the real line,
    H(t) = Gamma(c+i t) Gamma(c-i t) Gamma(B) exp(i t l) /
           (Gamma(c)^2 Gamma(B-i alpha t)).

Here 0 < c < a+h, so E[T^(h-c)] is finite. This moment and integrability
of Gamma(c+i t) justify Fubini. At real t the two numerator gamma values
are conjugates. Their product is exp(2 Re log Gamma(c+i t)), even when the
chosen log includes an integer multiple of 2 pi i. The exact c remains
enclosed in Arb throughout. H(0)=1. Only the unit phase varies between
rows in J. The algorithm requires |l| <= 8 before using the table.

Take w = 15c/16. For |x| <= w put D = B-alpha x. Both c +/- x are
positive and D >= b-alpha a+alpha(c-w) > 0. On the line t-i x, H is
analytic and bounded in modulus by

    K(x) (1+|t|) exp(-lambda |t|),  lambda = pi(5/6-alpha/2),
    K(x) = 4^(2c) Gamma(c+x) Gamma(c-x) Gamma(B) exp(8|x|)
           max(1,alpha/D) / (Gamma(c)^2 Gamma(D)).

Indeed rotating Euler's gamma integral toward the sign of the imaginary
part by 5 pi/12 gives a factor sec(5 pi/12)^r < 4^r and exponential
decay exp(-5 pi |t|/12) at real part r > 0. For the reciprocal gamma,
the Weierstrass product for Gamma(D)/|Gamma(D+i y)| gives the first
factor sqrt(1+(y/D)^2) and a remaining product bounded by
sqrt(sinh(pi |y|)/(pi |y|)) <= exp(pi |y|/2). The first factor is at
most 1+|y|/D. Substitute y = -alpha t. All bounds are uniform on the
strip since its width is strictly less than c.

Write I(u)=exp(-lambda u)(1+u+1/lambda)/(pi lambda) for u >= 0.
For spacing r > 0 and nonnegative node indices 0 through N, the absolute
errors for J are bounded separately by

    discretization <= (K(w)+K(-w)) I(0) / expm1(2 pi w/r),
    truncation     <= K(0) I(Nr), provided lambda(1+Nr) > 1.

For the first bound, periodize H with period r and integrate its Fourier
coefficients on the two shifted lines. The bound above justifies contour
shifts and absolute convergence. The nonconstant modes of either sign
are then bounded by the corresponding edge integral times the geometric
sequence exp(-2 pi w k/r), k >= 1. For the second, the central envelope
is decreasing after Nr, so the omitted positive and negative sums are
bounded by the two integrals. The code checks both error bounds at the
actual dyadic spacing, charges their sum to the computed Arb enclosure,
and requires a strictly positive result before taking its logarithm.
The final log radius limit is 2^(-floor(P/2)-4). Failure leaves the usual
fallback routes available. Neither the heuristic shape limits nor an
agreement between successive approximations supplies a certificate.
