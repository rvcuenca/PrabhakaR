# Native recovery of ordinary point derivatives

This applies to nllPN at order one or two with fast_derivatives enabled,
including the ordinary search path. The direct default is unchanged.
No regional, posterior or scalar evaluation is routed through this code.

## How the row is evaluated

Within the existing derivative prepass (at most 4,096 rows, dimension
16 and outer precision p from 96 to 512 bits), retain each successful
table. Both new methods require at least 128 outer bits. If any component
of an original triangular solve contains zero without being exactly zero,
the entire batch keeps its previous routes. These guards reduce sensitivity
to early termination and cancellation in small mixed partials.

When the full upper band fails, discard the largest outward upper
endpoint and sort the remaining distinct dyadic upper endpoints from
that band. Try the largest remaining rank, then repeatedly halve the
rank with downward rounding. There are at most 12 extra attempts.
Each failed tail check precedes coefficient generation. Build at most
one replacement table with guard precision min(p+256,precision_max),
strictly above p, using the same five remainder checks as in
derivative-series.md, with target exponent at least floor(p/2)+32.
The degree cannot exceed min(max_terms,1024). Rebuild eligible distances
from exact LDL factors and require the complete new ball to fit the table.
The original row order and geometry for joint differentiation are retained.
For a recovered degree N, the R reader checks the necessary inequality
3^N / N! < 2^(-floor(p/2)-32) with exact integers. The upper endpoint
exceeds three and Jensen gives E[T^(h+N)] >= 1. The first omitted
absolute term must itself fall below the target. This check rejects
impossible short tables. It does not authenticate an entire calculation.

On a normal pass, if a row still needs evaluation, binary64 requests at
128 through 192 outer bits may try an unrotated residue expansion with
6 <= q < 1024. Its derivative tail must satisfy the original relative
stopping rule in at most min(max_terms,192) terms. The underlying point
kernel also requires q >= 16 or q*rho >= 4. Its proof follows below.

For **both** new routes the normalized slots used by the joint evaluator
must be finite with absolute radii at most 2^(-floor(p/2)-4). The zeroth
transform must be positive and the conditional variance must admit a
nonnegative value. A miss leaves the original point evaluator available
on the ordinary schedule. A failed precision trial restarts that schedule.
Guard bits, series lengths and contour node counts have distinct limits.
The term count names the accepted method's work, excluding prior probes.
All attempts use the same native deadline. Polling is cooperative and
cannot preempt a single arithmetic operation. Automatic MPFR retry uses
the remaining time measured by the caller.

No partial sample is serialized. Each row enters the same Arb accumulation,
symmetry, inertia and storage checks. A complete derivative request either
passes its usual componentwise tolerance or declines. A tighter numerical
approximation can change a stored center or a nearly tied decision. Interval
inclusion relative to a previous implementation is an empirical check on
specified cases, not a universal invariant.

## Independent check of the ordinary derivative remainder

This review concerns the early, unrotated bound for one ordinary point row. It uses the moment law in `scalar-series.md` and the intrinsic shape derivatives in `src/shape_jet.h`. The argument is conditional on that moment law and on correctly rounded interval primitives. It does not establish pointwise domination of any other numerical method's returned radii.

### Contour and signs

Let \(h=d/2\), \(q>0\), \(a>0\), \(0<\alpha<1\), \(b>\alpha a\), and \(m=a\Gamma(b)/\Gamma(b+\alpha)\). Write \(F_j=\mathbb E[T^{h+j}e^{-qT}]\) for the normalized precision. On an initial line \(0<\Re s<h\), Mellin inversion of the exponential and the moment law give
\[
 q^j F_j = \frac{1}{2\pi i}\int
 (s)_j\frac{\Gamma(b)}{\Gamma(a)}
 \frac{\Gamma(s)\Gamma(-t)}{\Gamma(b-\alpha(a+t))}
 m^{a+t}q^{-s}\,ds, \qquad t=s-a-h .
\]
The initial interchange follows from the finite moment of order \(h-\Re s\) and absolute integrability of \(\Gamma(s)\). The shifts follow from \((-1)^j q^j\partial_q^j F_0\). Shift right to \(t=n-1/2+iy\). Vertical-strip Stirling bounds give exponential decay of order \(e^{-\pi(2-\alpha)|y|/2}\) times a polynomial on the horizontal connectors. The clockwise closure and the negative sign in \(-t\) yield the terms
\[
 (a+h+k)_j\frac{(-1)^k\Gamma(b)\Gamma(a+h+k)m^{a+k}}
 {k!\,\Gamma(a)\Gamma(b-\alpha(a+k))q^{a+h+k}}, \qquad 0\le k<n.
\]
The reciprocal gamma is entire. Its zeros can cancel a residue value without canceling the shape derivatives. The argument requires the differentiated reciprocal gamma even at a zero.

### Remainder majorant

Hold \(t\) fixed while taking intrinsic derivatives. Write \(\tau=n-1/2\), \(A=a+h+\tau\), \(B=b-\alpha(a+\tau)\), \(Y=B+M>0\) for a fixed integer \(0\le M\le n\), and \(L=\log\Gamma(b)-\log\Gamma(a)+(a+\tau)\log m-A\log q\). The code's integer shift is distinct from the mean \(m\). For \(r=|y|\),

- Euler's gamma integral gives \(|\Gamma(A+iy)|\le\Gamma(A)\). This removes the angle cost \(2^A\) and its associated exponential decay together.
- Reflection gives \(|\Gamma(1/2-iy)|=\sqrt{\pi/\cosh(\pi y)}\le\sqrt{2\pi}e^{-\pi r/2}\).
- The squared ratio \(\Gamma(Y)^2/|\Gamma(Y-i\alpha y)|^2\) equals \(\prod_{k\ge0}(1+(\alpha r/(Y+k))^2)\) by the gamma product. Separate the first factor. The remaining log sum is bounded by \(\int_0^\infty \log(1+(\alpha r/x)^2)\,dx=\pi\alpha r\), by monotonicity and integration by parts. Taking the square root gives a factor at most \((1+\alpha r/Y)e^{\pi\alpha r/2}\).
- For \(k<M\) pair the numerator \(B+k-i\alpha y\) with the denominator of modulus \(|H_k+iy|\), \(H_k=n-k-1/2\). The ratio is bounded by \(\max(|B+k|/H_k,\alpha)\) by squaring. The identical inequality applies to the differentiated numerator using the corresponding derivatives of its intercept and slope. The denominator is independent of shape. For each unpaired \(k\ge M\), divide by \(H_k\). Reversing this unpaired sequence is harmless when \(M=0\). Using \(k+1/2\) in place of \(H_k\) for only the unpaired suffix would give an unsafe bound when \(0<M<n\).

Both half-lines and the inversion constant give \(\sqrt{2/\pi}\). Before the paired factors, derivatives and shifts, the resulting integrated absolute majorant uses
\[
 K=\sqrt{2/\pi}\,e^L\frac{\Gamma(A)}{\Gamma(Y)}
 \frac{\max(1,\alpha/Y)}{\prod_{k=M}^{n-1}H_k},\qquad
 \lambda=\pi(1-\alpha)/2>0 .
\]
The integrand bound has factor \((1+r)e^{-\lambda r}\). The strict positivity of \(A,Y,\lambda\) must be verified on the actual balls.

### Differentiation, shifts and storage

For \(x>0\), the trigamma series gives \(|\psi_1(x+iz)|\le x^{-2}+x^{-1}\). Monotonicity, recurrence and \(\psi(1)>-1\) give the lower bound \(\psi(x)>-1-1/x\), while Jensen gives \(\psi(x)\le\log x\). Integration along the vertical segment therefore bounds \(|\psi(x+icy)|\) by \(\max(1+x+1/x,|c|(x^{-2}+x^{-1}))(1+r)\). The log derivatives of first and second order each cost at most \((1+r)^2\), with the constants \(G,H\) in `Line::bounds`. Exponentiation adds the product of first derivatives. Degree four thus covers all smooth derivatives through order two. Each paired factor adds no degree and composition uses the ordinary product rule including both cross terms. The two shifts \(s,s+1\) require at most two more powers, including derivatives through \(A\). This proves degree seven overall. The common envelope persists locally at strict positivity, which justifies differentiation of the shifted integral with fixed \(n,M\).

Use \(I_0=1/\lambda\) and \(I_k=(1+kI_{k-1})/\lambda\) for the integral of \((1+r)^ke^{-\lambda r}\) over the positive half-line. Multiply \(K I_7\) by the derivative, paired-factor and shift majorants. Add the absolute bounds to the corresponding finite sums **before** dividing by \(q^j\). A relative stopping test alone cannot certify normalized derivatives. Require strict positivity of the enclosed \(F_0\), finite requested components, a valid nonnegative conditional variance enclosure, and the original joint checks after native aggregation. An ambiguous or nonpositive decay rate requires fallback. In particular the unrotated rate degenerates at \(\alpha=1\).

The derivation supports the specified early route under these conditions. Any claim about final interval inclusion, curvature, or speed requires separate comparisons on actual workloads.
