# Mixed density batches and the large-index contour

For non-Gaussian models the unified native calculation returns a complete
result or signals a numerical decline with `NULL`. A decline at one radius
does not rule out success at another. After a multirow decline, the
portable driver groups finite rows by their exact squared radii.
For each representative it
first requests a native value and bound for the original row, scale,
shape, scatter and tolerance. A second decline leaves the original
portable calculation available. An exception propagates. The driver
checks the shared soft deadline before and after each singleton call.
A single call can overrun this soft deadline. This retry applies under
default controls with at most 64 dimensions and at most 1,000,000 rows.

This retry is within the requested method. Cross-method recovery
remains limited to the two documented log-density resource conditions.
The method and error receipt travel together. Infinities retain their
original results. The exact-radius index maps both successful results
and alternate-method records back to observation numbers.

## Extra parabolic proposal

For a reduced ordinary or beta model let p = d/2, beta = b + alpha p,
gamma = a + p, delta = beta - alpha gamma and x >= 0 be the scaled
kernel argument. The new work screen only considers

    512 < beta <= 2048,   0 < gamma <= 16,   0 < alpha <= 1.

Use the beta family at alpha = 1, with b = a + delta. The ordinary
family uses 0 < alpha < 1. The beta and gamma cutoffs bound the
extra work. The branch runs after the standard density evaluation
and any eligible tail attempt decline. It is local to density evaluation.
A standalone kernel call may
therefore have different coverage. See src/model.h and src/core.cpp.

The inverse Laplace representation at time one, on the parabolic
contour s = mu (1 + i t)^2 with mu = beta, has integrand

    F(t) = (mu/pi) (1 + i t) exp(s) s^(-delta) (s^alpha + x)^(-gamma).

Use principal branches. The transform follows by expanding at large
positive s and integrating the defining Prabhakar series against the
Laplace kernel. On a vertical line sufficiently far to the right, the
integral of the absolute series is finite by the binomial series.
The vertical contour can be moved to the parabola without crossing
the negative real axis. On horizontal connectors at imaginary heights
+/-Y, the real part is bounded above, the length is O(Y^2), and
the power factors are O(Y^(-beta)) as Y increases. Thus the connectors
vanish in this regime. The same inverse transform and trapezoid bounds
are used in the package's general contour method.

For t = u + i v, |v| <= D = 1/16, put A = 1 - v, s0 = mu A^2,
theta = atan(|u|/A) and R = sec(theta). Then 0 <= theta < pi/2,
|s| = s0 R^2 and arg(s) = 2 sign(u) theta. For u nonzero the
imaginary parts of s and of s^alpha + x have the sign of u. Both
bases are positive for u = 0. This proves analyticity throughout a
neighborhood of the closed strip, also for alpha = 1.

Above alpha = 1/2 the real part of s^alpha need not stay positive.
Project s^alpha + x onto the direction with angle sign(u) alpha theta.
The projection of each summand equals its length times cos(alpha theta).
Consequently

    |s^alpha + x| >= (|s|^alpha + x) cos(alpha theta)
                   >= (s0^alpha + x) R^(-alpha).

Indeed, log cos is concave on [0,pi/2) and vanishes at 0, so
cos(alpha theta) >= cos(theta)^alpha. There is no division by
cos(alpha pi/2). Using |1+i t| = A R gives

    |F(u+i v)| <= L(A) exp(-mu u^2) (1+u^2/A^2)^q0
                <= L(A) exp(-lambda u^2),
    L(A) = mu A exp(s0) s0^(-delta) (s0^alpha+x)^(-gamma) / pi,
    lambda = 9 mu/10,   q0 = (1 + alpha gamma - 2 delta)/2.

Here delta = beta - alpha gamma > 496 and alpha gamma <= 16.
Thus q0 < -975/2. The nonfixed `contour_error()` uses `q = max(0,q0) = 0`,
and `line()` applies no polynomial correction. The bound decays
uniformly because L is continuous on the compact interval of A.
For h = 1/256, D = 1/16 and N = 112 the absolute error is at most

    sqrt(pi/lambda) [L(1-D)+L(1+D)] / expm1(2 pi D/h)
      + L(1) exp(-lambda (N h)^2) / (lambda N h).

The first term is the analytic-strip trapezoid inequality applied
to both boundary integrals. The second follows by bounding the omitted
two Gaussian sums by twice the integral from N h to infinity. See
the proof of Theorem 5.1, especially equation (5.15), in Trefethen
and Weideman (2014), doi:10.1137/130932132. Keep the two line
bounds separate when estimating the two integrals.
The nonfixed mesh path computes these quantities in ball arithmetic
and adds the outward error to the enclosure of the finite sum.
The new nodes are reused only inside one density endpoint calculation.
In particular, the shared cache keyed by alpha and delta is not used
for a vertex that depends on beta.

For ordinary values the preliminary error screen uses one quarter of
the internal kernel budget. For log values it uses tol/(16 Gamma(beta))
to avoid arbitrary dependence on scatter volume. Neither plan selection
nor passing this screen certifies an output. A logarithm requires a
strictly positive lower endpoint. The usual certify() and stored_pair()
tests still include normalization and readback of the returned
binary64 pair. For alpha < 1 the reduction combines opposite mean
endpoints. For alpha = 1 it uses the exact mean a/b. A failure cannot be
converted into a return without a separate successful enclosure.

The portable step predictor also checks three positive rational envelope
constants against the largest finite double before proposing steps.
A range excess selects the existing fixed candidates. Each step still
requires verification by the exact-bound calculation.

## Independent reference intervals for the regression test

The six bounds in `tests/density-mixed-batch.R` cover density and log
density at three univariate points. The location is zero, the scatter
is one, a = 3 and b = 750. The pairs (alpha, observation) are (1/4, 12),
(5/8, 3.5) and (1, 3.5). For this section write y for the observation.
Define the following constants, with B the shifted second index.

    A = a + 1/2,   B = b + alpha/2,   m = a Gamma(b)/Gamma(b + alpha),
    Q = y^2/(2 m b^alpha),   r = Q/(1+Q),
    C = Gamma(A) Gamma(b) / (Gamma(a) Gamma(B) sqrt(2 pi m)),
    K = Gamma(B) exp(b) b^(1-B)/(2 pi).

For an independent calculation, take the vertical inversion line
s = b z with z = 1 + i t. Substitution in the normalized inverse
transform gives

    f(y) = C K integral_R exp(i b t) z^(-B) (1 + Q z^(-alpha))^(-A) dt.

Expand the last factor in w = 1 - z^(-alpha). The coefficients
(1-r)^A (A)_n r^n/n! are nonnegative and sum to one, where (A)_n is
the rising factorial. For theta = atan(|t|), the same log-cosine
inequality gives |w|^2 <= 1 - cos(theta)^(2 alpha) <= t^2/(1+t^2).
The omitted series from n = N onward is therefore bounded by |w|^N.
Expanding each retained w^n and using the inverse gamma integral
for each power of z yields

    u_j = b^(alpha j) Gamma(B) / Gamma(B + alpha j),
    D_n = sum_{j=0}^n (-1)^j binom(n,j) u_j,
    f_N = C (1-r)^A sum_{n=0}^{N-1} (A)_n r^n D_n / n!.

For |t| <= 1/2 the integrand of the remainder has modulus at most
2^(-N) before multiplication by C K. For the exterior, integrate
|t|^N (1+t^2)^(-(N+B)/2) over the entire real line as an upper bound.
The resulting absolute error bound is

    C K [2^(-N) + Beta((N+1)/2, (B-1)/2)].

For reproduction, evaluate with N = 512 using 1,152-bit ball arithmetic.
Include the remainder before taking the logarithm of the positive
interval. Both the reference and package use FLINT/Arb arithmetic.
The reference uses a different contour and truncation estimate.
For each scale, the integer k in the test gives the outward bracket
[k, k+1] divided by 10^48. Exact rational comparisons require the
reported interval to contain this entire bracket.
