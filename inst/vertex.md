# Ordinary vertices with unrestricted location and scatter

## Certificate and scope

Fix \(a\ge 1/2,\ \delta>0,\ 0<\alpha<1\), write \(p=d/2\), \(k=a+p\),
\(b=\alpha a+\delta\), \(\beta=\alpha k+\delta\) and
\(m=a\Gamma(b)/\Gamma(b+\alpha)\). The mean-one precision T has moments

\[
M(s)=\frac{\Gamma(a+s)\Gamma(b)}
{\Gamma(a)\Gamma(b+\alpha s)m^s},\qquad s>-a.
\]

For \(j=0,1\), define \(g_j(u)=\mathbb E[T^{p+j}e^{-uT}]\), the radial loss
\(h(u)=-\log g_0(u)\), and the stationary weight \(W(u)=g_1(u)/g_0(u)\).
For a closed sample of n finite rows in full affine dimension the kernel attempts
to enclose the minimum of the total negative log-likelihood

\[
F=np\log(2\pi)+\frac n2\log\det\Omega+
\sum_{i=1}^n h(u_i),\qquad
u_i=\frac12(x_i-\mu)^\top\Omega^{-1}(x_i-\mu).
\]

A successful vertex evaluation returns a lower endpoint L, an upper endpoint U,
the number of contraction steps, the final maximum relative weight radius and
a geometry regret bound. The upper bound prices the exact weighted geometry
at the exact midpoint of the two binary64 endpoint vectors. It can be used as
a feasible family price only if the vertex belongs to the intended family domain.
A rounded model would require separate pricing. The endpoints bound a value
with unrestricted location and positive-definite scatter. They do not certify
uniqueness of a minimizing geometry, a neighborhood of shapes or the joint
optimality of any supplied model.

The package uses binary64 coordinates \((a,r,\alpha)\) and computes
\(\delta=r\alpha\) inside ball arithmetic. The separate Python harness uses
exact rational \((a,\delta,\alpha)\). A floating-point argument denotes its
represented number. A rational argument must be passed directly if rounding
would move the intended vertex. The implementation can refuse a shape, sample
or proof. In particular, a valid positive matrix need not satisfy all numerical
guards. An inconclusive result supplies no new lower endpoint.

## Parabolic inversion and a compact radius

For every real \(c>0\) and complex v,

\[
\frac{1}{\Gamma(v)}
 =\frac{1}{\pi}\int_{\mathbb R}
 e^{(c+it)^2}(c+it)^{1-2v}\,dt.
\]

For real \(v>1/2\), insert the gamma integral for
\((c+it)^{-(2v-1)}\) and interchange the two absolutely convergent
integrals. The integral in t becomes
\(\sqrt\pi\exp(-s^2/4)\), where s is the inserted integration variable.
The remaining expression is
\(2^{2v-2}\Gamma(v-1/2)/(\sqrt\pi\Gamma(2v-1))\).
Duplication gives the result. Both sides extend to entire functions of v
by Gaussian domination on compact subsets.

Let \(C=c^{2\alpha}\), \(S=mC\), \(x=u/(u+S)\) and
\(A(t)=(1+it/c)^{2\alpha}\). With principal branches put

\[
Q(t,x)=A(t)+(1-A(t))x,\quad
f_j(t,x)=e^{2ict-t^2}(1+it/c)^{1-2\delta}Q(t,x)^{-k-j},
\qquad
J_j(x)=\frac12\int_{\mathbb R}f_j(t,x)\,dt.
\]

The integrals are real by conjugate symmetry. The identities used for pricing
and contraction are

\[
g_0(u)=\frac{2\Gamma(k)\Gamma(b)}{\pi\Gamma(a)m^p}
 e^{c^2}c^{1-2\beta}(1+u/S)^{-k} J_0(x),\qquad
W(u)=\frac{k}{S+u}\frac{J_1(x)}{J_0(x)}.
\]

To verify them, expand the Laplace kernel at zero. Absolute convergence
for any fixed radius follows by the moment ratio and the gamma ratio
asymptotic at positive infinity. Insert the reciprocal gamma integral with
\(v=\beta+\alpha(j+l)\) for term l. For \(|u|<S\) the binomial series
inside is absolutely dominated because
\(|(c+it)^{2\alpha}|\ge C\). Its sum yields the displayed expressions
for the two moments. The argument of \((c+it)^{2\alpha}\) is bounded
in absolute value by \(\pi\alpha<\pi\). Thus the unscaled integrand is
holomorphic and locally dominated around every positive radius, by sector
separation and Gaussian decay. Analytic continuation extends the equalities
to the whole positive half-line. At \(x=1\) the formula for J itself is
continuous and serves as a closed endpoint for interval computations.

## Uniform contour error

For a complex shift of t by \(i(c-r)\) with \(r>0\), let
\(\theta=\arg(r+it)\) for real t. Before projection onto the direction
at angle \(\alpha\theta\), Q is a convex combination of 1 and a vector
at angle \(2\alpha\theta\). Hence

\[
 |Q|\ge \cos(\alpha\theta)
       \min\{1,(r/c)^{2\alpha}\}
 \ge (1+t^2/r^2)^{-1/2}\min\{1,(r/c)^{2\alpha}\}.
\]

Put \(w=\max\{r^2,k+2-2\delta\}\). Both shifted kernels satisfy
\( |f_j(t+i(c-r),x)|\le e^{H(r)-t^2/2}\), where

\[
 H(r)=r^2-c^2+(1-2\delta)\log(r/c)
 -2\alpha(k+1)\min\{0,\log(r/c)\}
 +\tfrac12\{w\log(w/r^2)+r^2-w\}.
\]

The last term maximizes
\((k+2-2\delta)\log(1+t^2/r^2)/2-t^2/2\).
This estimate holds on \(0\le x\le1\) and on every horizontal line within
the strip \(|\operatorname{Im} t|\le c/2\). The integrand is holomorphic
there since Q avoids the nonpositive real axis.

Let the trapezoidal spacing be \(h_t>0\), truncate at \(T=Nh_t\)
and put \(H_* =\max(H(c/2),H(3c/2))\). The error for the half-integral
J is bounded by

\[
 \frac{3e^{H_*}}{\exp(\pi c/h_t)-1}
 +\frac{e^{H(c)-T^2/2}}{T}.
\]

Indeed periodizing with period \(h_t\) gives Fourier coefficients equal to
the Fourier transforms at \(2\pi l/h_t\), divided by the period. Shifting
by the appropriate boundary of the strip bounds each nonzero transform by
\(\sqrt{2\pi}e^{H_* - |l|\pi c/h_t}\). The Gaussian majorant justifies
both unfolding and contour shifting. The coefficients are absolutely summable,
so Fourier evaluation at zero gives the infinite trapezoidal error by the
geometric series, using \(\sqrt{2\pi}<3\) and the factor one-half.
The second term follows by comparison of the omitted lattice points to the
Gaussian tail integral. The code chooses \(c,h_t,N\) heuristically and
encloses both errors for their actual represented values.

## Polynomial enclosure on dyadic intervals

The positive node weight in the trapezoidal rule is \(h_t\), halved at zero.
Include this weight and the numerator of f in \(V\). For a segment with exact
center \(x_0\) and half-width \(d_x\), write \(Q_0=Q(t,x_0)\),
\(D=(A(t)-1)/Q_0\), \(K=k+j\), \(q=d_x|D|\).
The order-i Taylor coefficient at the node is

\[
 V Q_0^{-K}D^i (K)_i/i!.
\]

Only real parts are summed. For j=1 the factor
\(Q_0^{-1}=1-(1-x_0)D\) reuses the same powers of D as the first series.
Degree 23 is retained. With \(N_0=24\),
\(\lambda=q(K+N_0)/(N_0+1)\), the absolute remainder is at most

\[
 |VQ_0^{-K}| q^{N_0}\frac{(K)_{N_0}}{N_0!}
 \begin{cases}
 (1-\lambda)^{-1},& \lambda<1,\\
 (|Q_0|/Q_*)^{K+N_0},&\text{otherwise},
 \end{cases}
\]

where \(Q_*=\max\{c/\sqrt{c^2+t^2}, |Q_0|(1-q)\}\).
The first bound uses a decreasing ratio because \(K\ge1\).
The second uses the integral Taylor remainder along the real segment and
the proved lower bound for Q. It remains valid if the Taylor series does
not converge throughout the segment. Ball arithmetic encloses the coefficient
sums and adds all the absolute tail and contour errors. Narrow intervals at
x near one help control steep tails. The code assembles a consecutive dyadic
partition of [0,1] and considers every segment intersecting the radius enclosure.
The mesh influences work and tightness only.

## Numerical conditions

Complex constants, interval sums, gamma functions, logarithms, moment matrices
for the final price and regret bounds use FLINT ball arithmetic. The acceleration
also requires ordinary IEEE binary64 operations in round-to-nearest mode, gradual
underflow and no reassociation. Use no fast math and disable contraction. Finite,
bounded intermediate values are guarded. For the primitive closed intervals in
beta_vertex.h, each binary operation is inflated on both sides by a relative
\(10^{-15}\) plus \(10^{-290}\). The margins exceed round-to-nearest error
even after rounding the inflation steps. Division uses an enclosed reciprocal
with a positive denominator.

For a narrow local argument interval of computed width below
\(5\cdot10^{-13}\), the polynomial is evaluated by Horner at a clamped
argument. The clamped value differs by less than \(10^{-12}\) from every
true argument in that interval. For coefficients enclosed in \([l_i,r_i]\)
add the following absolute allowance to the analytical truncation error.

\[
 \sum_i(r_i-l_i)d_x^i
 +10^{-13}\sum_i |l_i|d_x^i
 +10^{-12}\sum_{i\ge1}i|l_i|d_x^{i-1}
 +10^{-200}.
\]

The first term bounds uncertainty of the lower-endpoint polynomial.
The second bounds at most 46 rounding steps, since
\((1-2^{-53})^{-46}-1<10^{-13}\). The third follows by the mean
value theorem. The last covers subnormal roundoff, which cannot grow through
the Horner multiplications since \(d_x\le1/4\). The auxiliary sums are
enclosed by interval Horner recursions. A wider argument uses interval Horner
directly. Failure to establish positivity of a price denominator causes refusal.
For a weight enclosure alone the fallback is the proved full range
\([k/(u+k),k/a]\). An empty intersection is a failed check.

## Enclosure of stationary geometry

The pinned frames in UNIFORM.md establish coercivity, including at
\(a=1/2\). With the notation there, seed the lower endpoint with
\(W(0)L_i\) rounded down and the upper endpoint with \(W(0)\) rounded up.
These frames are verified once per sample. A stationary geometry has
\(w_i=W(u_i)\) and \(\sum_i u_i w_i=np\). The global bound
\(W(u)\ge k/(u+k/W(0))\) implies
\(\bar w\ge aW(0)/k\).

For small a the contour polynomials also supply a mean upper bound.
Over each full dyadic segment form the interval enclosure of

\[
 E(x)=\frac{[x+(a/S)(1-x)]J_1(x)-J_0(x)}{J_0(x)}.
\]

Combine numerator coefficients before taking intervals, carrying both
remainder terms. If no positive lower bound for the denominator is available,
retain the prior upper bound \(W(0)\). Otherwise use
\(E_*\ge\max(0,\sup E)\). The formula for W gives
\((u+a)W(u)=k[1+E(x)]\), and averaging proves
\(\bar w\le 1+k E_*/a\).

The first iteration uses endpoint moment matrices to enclose
\(u_i=q_i(w)-1/(2\bar w)\). Intersect the updated monotone weights with
the previous enclosure. On slow contraction, the optional cross-leverage
bounds in contract.h give a stronger enclosure. At termination the midpoint
geometry is priced by the contour formulas and its maximum regret is bounded
using the smaller of the two matrix inequalities in moving-box.md. Thus,
for every successful return,

\[
 L\le F(\text{midpoint geometry})-\text{regret bound}
 \le \min_{\mu,\Omega}F\le F(\text{midpoint geometry})\le U.
\]

The iteration limit and the tolerance influence the reported interval width.
They confer no guarantee that any requested gap will be achieved.

## Checks and replay

The auxiliary solver in vertex.py exposes endpoints and weight vectors.
The audit challenges all seven matrices using a one-step stop, a full
contraction and a higher-precision evaluation after row permutation,
coordinate reversal, sign changes and exact coordinate rescalings by
powers of two. If the absolute determinant is \(2^z\), the objective
must change by \(nz\log 2\), while stationary weights transform by
the row permutation. Both price intervals and all weight envelopes must
intersect after adjustment. Malformed shapes, unsupported inputs, rank
deficiency, invalid limits, copied native objects and closed solvers are
also challenged. This test shares the implementation. Separate radial
and midpoint checks provide distinct numerical comparisons.

For replay, use the archive's compiler and Python environment with an
absolute package source path in SRC and the evidence root as current directory.
A new destination CSV is required.

    bash qa/vertex/build.sh "$SRC"
    python3 -B qa/vertex/audit.py --qa qa --seed 249815203 --bits 160 --out vertices.csv

If verifying a frozen manifest, first copy the vertex and contract directories
to sibling scratch directories and run the copied scripts. The build places
the shared library beside vertex.py.
