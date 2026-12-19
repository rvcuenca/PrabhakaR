# Accelerated native geometry at ordinary vertices

The package retains the degree-23 contour polynomials and the proof in
vertex.md. The spacing and truncation heuristics and dyadic segment sizes
are adjusted. Every analytical error is recomputed with the actual chosen
parameters before using a polynomial. This note details the additional
accelerations in ordinary_vertex.h.

## One lower seed for all shapes

Write \(m=d+1\), \(p=d/2\), \(k=a+p\), \(k_0=m/2\), and
\(w_0=W(0)\). At stationarity set \(v_i=w_i/w_0\).
By homogeneity \(u_i(v)=w_0 u_i(w)\), where
\(u_i(v)=q_i(v)-1/(2\bar v)\). The radial inequality in UNIFORM.md implies

\[
 1\ge v_i\ge\frac{k}{k+u_i(v)}
           \ge\frac{k_0}{k_0+u_i(v)},\qquad
 \bar v\ge\frac a{k}\ge\frac1m .
\]

The pinned frames give a simultaneous initial lower vector L for v.
Apply the cross-leverage bounds from contract.h on the interval
\([L,\mathbf 1]\), with normalized mean bounds \([1/m,1]\). For each
verified upper radius \(U_i\), raise the lower endpoint to at least a
downward rounding of \(k_0/(k_0+U_i)\). Keep the upper endpoint at one.
Each intersection preserves every possible v. This procedure runs once
per data matrix for at most 100 steps. The resulting L can be rescaled
by the downward endpoint of \(w_0\) for any new shape. A loose stopping
rule can only reduce the gain.

## Fast endpoint moment matrices

Let A be the unit-weight augmented moment matrix. Whiten the augmented
vectors \(z_i\) by its exact Cholesky factor, writing the transformed
vectors as \(y_i\). Any common nonsingular change of basis preserves all
quadratic forms \(q_i\), since the moment matrix changes by congruence.
The scalar subtraction \(1/(2\bar w)\) is still computed from the sum
of the original weights.

For each i and lower triangular coordinate \(j,l\), enclose
\(P_{ijl}=y_{ij}y_{il}\) by real balls and convert outward to an
interval with lower endpoint \(p_{ijl}\). Let Z bound the magnitudes of
all endpoints and E bound all interval widths. Both are computed by
outward arithmetic. For a proposed endpoint vector w, sum
\(p_{ijl}w_i\) using ordinary binary64. The absolute error in each
element of \(H=\sum_i w_i y_i y_i^\top\) is bounded by

\[
 (E+10^{-12}Z)\sum_i w_i + 10^{-200}.
\]

The first term covers the uncertainty of the stored products. The
roundoff contribution follows from the standard product-of-errors
bound \((1-2^{-53})^{-4096}-1<10^{-12}\) applied to absolute sums,
since \(n\le2048\) and the dot products use at most \(2n\) operations.
The extra term covers additive subnormal errors of these short sums.
In this computation \(0<w_i<10\), \(Z\le10^4\) and the result has a
guarded finite magnitude. The bound itself uses the checked interval
operations from beta_vertex.h.

Enclose \(H^{-1}\) by interval Gauss-Jordan elimination with positive
pivot checks. Define \(D_{jl}=n(H^{-1})_{jl}\) off the diagonal and
\(D_{jj}=n(H^{-1})_{jj}/2\). The true inverse is symmetric. If
\([l_{jl},h_{jl}]\) encloses D, estimate
\(q_i=\sum_{j\ge l} D_{jl}P_{ijl}\) by binary64 summation of
\(l_{jl}p_{ijl}\). For the absolute error use

\[
 \sum_{j\ge l}
 \left[(h_{jl}-l_{jl})Z+|l_{jl}|(E+10^{-12}Z)\right]+10^{-200}.
\]

This follows by adding and subtracting \(l_{jl}P_{ijl}\) in each
term. There are at most 45 terms and every coefficient is guarded below
\(10^{50}\) in magnitude. The same arithmetic assumptions apply.
The final upper and lower radius updates use the appropriate endpoint
of each enclosure. The final geometry price, log determinant and
matrix regret remain fully evaluated in ball arithmetic.

## Schedule and comparison scope

The native loop checks for slow progress after five iterations. During
the first 80 updates it can interleave a single cross-leverage step
with cheaper endpoint steps. After that it can spend the remaining
iterations on cross-leverage contraction. Each update independently
encloses the entire stationary set. Neither the order of these updates
nor the stopping tolerance is used as evidence of accuracy.

The stand-alone rational test harness and the optimized native build
use separate geometry loops. The native radial and exact weighted-center
checks must therefore be run on the actual package header. Process CPU
time for a list of vertices excludes frame construction, data loading,
the shape search and independent verification. Such measurements cannot
be substituted for the end-to-end elapsed-time budget.
