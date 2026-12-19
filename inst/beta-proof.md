# Full beta rectangle with unrestricted geometry

The target uses the raw precision $S\sim\operatorname{Beta}(a,\delta)$ with
$1/2\le a\le32$, $1/32\le\delta\le32$. Write $p=d/2$, $k=a+p$,
$u_i=(x_i-\mu)^\top V^{-1}(x_i-\mu)/2$ and
$h(u)=-\log E[S^p e^{-uS}]$. Minimize
$F=np\log(2\pi)+(n/2)\log\det V+\sum_i h(u_i)$.
Normalized scatter is $\Omega=V(a+\delta)/a$.
The upper certificate specifies exact binary64 shape and weight values.
These define $\mu=\sum w_i x_i/\sum w_i$ and
$V=\sum w_i(x_i-\mu)(x_i-\mu)^\top/n$ *exactly*.
Rounding $\mu,V$ before use would need another upper price.

## Geometry, compactness and the critical face

Set $z_i=(x_i-x_1,1)$, $M(w)=\sum w_i z_i z_i^\top/n$,
$q_i=z_i^\top M(w)^{-1}z_i/2$ and $b=1/(2\bar w)$.
A positive proposal $v$ must certify $M(v)\succ0$ and
$$
 c=\max_{i\ne j}v_i q_i(v+e_j)<p+1/2=:k_0,
 \qquad e=\min_{i\ne j}q_i(v+e_j)>0 .
$$
The code uses upper and lower enclosures respectively. Here $e_j$ is
a coordinate vector in weight space. Sherman–Morrison subtracts
$(z_i^\top M(v)^{-1}z_j)^2/[2(n+2q_j(v))]$ from $q_i(v)$.

For any positive $t$, slopes $r_i=t_iq_i(t)$ sum to $nk_0$.
For every shift $s>0$ the frame inequality is
$$
 \tfrac n2\log\det V\ge
 \tfrac n2\log(2s\det M(t))+\sum_i r_i\log\{q_i(t)/(u_i+s)\}.
$$
Indeed the augmented precision matrix $A$ of the translated quadratic
has $z_i^\top A z_i=2(u_i+s)$ and $\det A=2s/\det V$.
Normalize $M^{-1/2}z_i$ to unit vectors and weight by $2r_i/n$.
Their weighted projectors sum to identity. Apply scalar log Jensen
to each direction in the eigenbasis of $M^{1/2}AM^{1/2}$ and sum.

Uniformly $h(u)\ge k_0\log(1+2u)-C$. Split the beta integral at
$1/2$. On the left use a constant times $S^{k_0-1}$ in the integral,
on the right the exponential factor is at most $e^{-u/2}$,
and the normalizer is bounded on the compact parameter rectangle.
Take $j$ nearest in radius and apply the frame inequality with
$t=v+e_j$, $s=1/2$. Then
$$
 F\ge C'+\sum_{i\ne j}(k_0-r_i)
 \log\{(1+2u_i)/(1+2u_j)\}.
$$
The coefficients are strictly positive. On a finite sublevel the
largest and smallest $1+2u_i$ consequently have bounded ratio.
The sample covariance $S_X$ satisfies $0\prec S_X\preceq2u_{\max} V$.
Thus $F\ge C''+n(k_0-p)\log(1+2u_{\max})$, bounding the radii.
The lower bound on $V$ and the upper bound on $\det V$ then bound
both extreme eigenvalues and $\mu$. This proves attainment
simultaneously over the whole rectangle and on every fixed shape.

At a global minimum in geometry, $w_i=W(u_i)=h'(u_i)$ and the
stationary geometry is exactly the weighted geometry above. Block
inversion gives $u_i=q_i(w)-b(w)$ and $\sum w_i u_i=np$.
The tilted density is proportional to $s^{k-1}(1-s)^{\delta-1}e^{-us}$.
Integration by parts gives
$k=(k+\delta)W+u(W-E_uS^2)$, so $\bar w\ge a/(k+\delta)$.
Also $W\le W(0)=k/(k+\delta)$ by negative tilted variance.
For $\delta>1$, another integration by parts gives
$k=uW+(\delta-1)E_u[S/(1-S)]$.
Jensen after averaging implies $b\ge (a+\delta-1)/(2a)$.
For $\delta\le1$ the latter right hand side is at most $1/2$,
already implied by $W\le1$.

## Crossing lemma, initial weights and contraction

For $s>0$ put $Y=(u+s)W$. At $Y=r$ with $0<r<k$,
$$
 u(u+s) Y'=(k-r)u^2+
 [r(1+r-k-\delta-s)+2ks]u+s[ks-r(k+\delta)] .
$$
This follows from $uW'=uW^2-(u+k+\delta)W+k$.
If $r\le sW(0)$, the constant is nonnegative and the linear term is
at least $r(1+r)+s(k-r)>0$. When equality holds at zero,
$Y'(0)=W(0)[1-s\delta/((k+\delta)(k+\delta+1))]>0$
since $r<k$. Hence $Y>r$ for all positive radii in this case.
If $r>sW(0)$, the polynomial switches once from negative to positive.
A first contact from below cannot occur where the derivative is negative,
nor at its zero, where differentiation of the ODE forces $Y''>0$.
Any crossing is consequently upward, with no return.
Also $W\ge k/(u+k+\delta)$ by the preceding integration identity,
so eventually $Y>r$.

Take a verified $s\le b$ and $U>0$ with $(U+s)W(U)>c$.
If $t=\min w_i/v_i$ is at most
$\epsilon=\min\{e/(U+s), a/[(k+\delta)(1+\max v)]\}$,
choose attaining $i$ and a $j$ with $w_j\ge a/(k+\delta)$.
Then $j\ne i$ and $w/t\ge v+e_j$.
Hence $u_i\le q_i(v+e_j)/t-s=:R$ with $R\ge U$,
and $w_i\ge W(R)>ct/q_i(v+e_j)\ge tv_i$, impossible.
The case $s=0$ uses $Uk/(U+k+\delta)>c$ directly.

Start with $\epsilon v\le w\le W(0)\mathbf1$. For a current
box $l\le w\le H$, use inverse matrix order, the bounds on $b$
and $q_i(H)-b(l)\le u_i\le q_i(l)-b(H)$.
Intersect each weight with the decreasing $W$ image using old
endpoints simultaneously. For the represented midpoint proposal $w^0$
bound $|w_i/w_i^0-1|\le\rho<1$. This gives
$(1-\rho)M(w^0)\preceq M(w)\preceq(1+\rho)M(w^0)$.
By the tangent of concave $h$, regret is bounded by the increase
of the weighted Gaussian objective with weights $w$ held fixed.
After centering at $\mu(w^0)$, $M(w^0)$ becomes
$\operatorname{diag}(V(w^0),\bar w^0)$. Applying
$D(B)=\operatorname{tr} B-\log\det B-\dim B$ to the relative
moment matrix $B=M(w^0)^{-1/2}M(w)M(w^0)^{-1/2}$,
the increase equals $n[D(B)-D(\bar w/\bar w^0)]/2$.
Thus regret is at most $n(d+1)[-\rho-\log(1-\rho)]/2$.

## Determinant alternative

At large $\delta$ use the frame inequality directly.
Ensure every minimizing radius is below $10^{40}$ from
$q_i(v)/\epsilon$ with $s=0$ in the seed argument.
Use a new shift $10^{-6}\le s\le10^6$.
At a chosen $0\le l_i<10^{40}$, certify
$0<\lambda_i=(l_i+s)W(l_i)<k$. At zero a smaller positive
$\lambda_i\le sW(0)$ below $k$ also works.
By the crossing lemma,
$h(u)\ge h(l_i)+\lambda_i\log[(u+s)/(l_i+s)]$.
Add this to the frame term, yielding
$$
 h(l_i)+r_i\log\{q_i(t)/(l_i+s)\}
 -120|r_i-\lambda_i|
$$
as a lower bound for the combined row contribution.
Indeed $|\log[(u+s)/(l_i+s)]|<120$ at every minimizer.
All slope discrepancies are charged, including the $a=1/2$ face.
Floating root and anchor searches propose trial values only.

## Interpolation over the complete shape rectangle

For a fixed geometry $h-\log B(a,\delta)$ is jointly concave by
Hölder on the unnormalized integral.
Let $C_D(t)=\log\Gamma(t)-\log\Gamma(t+D)$, convex because
$C_D''(t)=\psi'(t)-\psi'(t+D)>0$ by the decreasing trigamma series.
On an interval $[l,r]$ of either coordinate, the profiled objective
minus $n C_D$ remains concave whenever $D$ bounds the other coordinate
above. Indeed the excess curvature $C_D''-C_{\text{other}}''$
is nonnegative, and taking an infimum of concave functions preserves
concavity. For verified endpoint floors $L_l,L_r$, take any tangent
$T\le C_D$. Then
$$
 \min_{j\in\{l,r\}}[L_j+n(T(j)-C_D(j))]
$$
is a valid floor over the interval, by interpolating the two terms
using a single common shape proportion for every observation.
First apply this to $\delta$ at each endpoint of $a$. Next apply
it to $a$ with $D=\delta_{\max}$, profiling over the whole
$\delta$ interval. The floating search for tangent contact has
no role in the validity of the final Arb subtraction.

For $0<\delta\le1$, set $x=\log\delta$.
The positive expansion of $e^{u(1-S)}$ gives
$$
 h=C_p(a)-C_p(a+\delta)+u
 -\log\sum_{j\ge0}\frac{(\delta)_j}{(k+\delta)_j}\frac{u^j}{j!}.
$$
The second $x$ derivative of the log Pochhammer ratio is
$\delta\sum_{i=0}^{j-1}\{i/(i+\delta)^2-(k+i)/(k+i+\delta)^2\}$.
For $i\ge1$ each difference is nonnegative, and the $i=0$
term gives a lower bound $-\delta/k$ for the derivative.
The same lower bound holds for the log sum by convexity of
log-sum-exp, first for partial sums, then with a uniform quadratic
correction $\delta_{\max}/k$ in the pointwise limit.
The zero-radius case contains only the constant term.
Also $[-C_p(a+\delta)]_{xx}
\le \delta[\psi(a+\delta+p)-\psi(a+\delta)]$.
Consequently a constant upper curvature bound for the total loss is
$$
 H=n\delta_{\max}[\psi(a+\delta_{\min}+p)-\psi(a+\delta_{\min})+1/k].
$$
Writing $r=H(\log\delta_{\max}-\log\delta_{\min})^2$, the
interpolated floor at proportion $z$ is bounded below by
$(1-z)L_0+zL_1-rz(1-z)/2$. A tangent at any proportion $m$ gives
$\min\{L_0-rm^2/2,L_1-r(1-m)^2/2\}$. Take the stronger of
the two valid $\delta$ floors.

The initial closed rectangles have cuts at $a=0.625$,
$\delta=1.6,2.55$ interpreted at their binary64 values.
The stationary and determinant methods can have complementary
weak regions. The cuts use pilot results to permit a single
interpolation across the difficult low-$a$ region.
No pilot objective or fitted geometry goes into a bound.
Both children share their exact represented split and inherit the
parent floor. A stopping threshold on the split heuristic can
leave an open gap. Only the smallest surviving floor and the
best feasible upper endpoint are used in the certification decision.

## Numerical enclosures

This implementation assumes binary64 IEEE arithmetic in round-to-nearest
with gradual underflow, no excess evaluation precision or reassociation.
The interval LDL calculation expands each elementary endpoint by
$10^{-15}|y|+10^{-290}$, with $y$ the computed result. This dominates
the single-operation rounding error, including subnormals and rounding
of the expansion itself. Nonfinite or unresolved calculations abort.
FLINT/Arb verifies positive definiteness, the frame, log determinants,
Kummer values and price arithmetic at the requested precision. The
binary64 stage only handles elementary operations.

For any $K\ge k$ write $W_K$ for the tilted mean with first beta
parameter $K$ and set $R_K=1-W_K$. The integration identity above
and $E_u S^2=W_KW_{K+1}$ give
$$
 R_K=\frac{\delta+uR_{K+1}}{K+\delta+uR_{K+1}},\qquad
 W_k=\frac{k}{k+\delta+uR_{k+1}}.
$$
The first map is increasing and the second decreasing. Start from
$\delta/(k+N+\delta)\le R_{k+N}\le1$ and propagate both endpoints
in reverse. A choice of truncation depth only affects width.

For the rounded positive recurrence, let $\epsilon=2^{-53}$.
In log scale each map of the incoming value is 1-Lipschitz
(absolute elasticity at most one). Holding the incoming value fixed,
forming $K=a+p+j$ introduces at most $4\epsilon$ log error.
Forming $H=\delta+uR$ introduces at most $4\epsilon$,
using that each positive summand contributes at most its relative
error to the relative error of a sum. Even for subnormal $uR$,
its absolute rounding error divided by $\delta\ge1/32$ is negligible
and falls within this allowance. In computing $H/(K+H)$ the
repeated $H$ is the same floating number, and the exact quotient as
a function of $H,K$ has absolute elasticities at most one.
The extra rounded addition and division each cost at most
$2\epsilon$ in log scale. Thus $20\epsilon$ is conservative per
step, also for the starting value and final $W_k$.
No non-negligible positive intermediate underflows, since $N\le2048$,
$1\le k\le36$, $1/32\le\delta\le32$ and $0\le u\le10^{100}$.
The total log error is below $20(2050)\epsilon<5\times10^{-12}$.
The final factors $1\pm10^{-10}$ include their own rounding.
The proof uses no unverified asymptotic convergence of this recurrence.

## Reproduction and audit

Install FLINT with headers and linkable MPFR/GMP, a C++17 compiler,
Python with numpy, rdata and python-flint, and set one BLAS thread.
From the directory containing this file, run

```sh
bash build.sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B verifybeta.py --root /path/to/qa/bounded --out /path/to/new-results --bits 160 --seed 123
```

Use a fresh output directory. To also audit native package outputs, append
`--native /path/to/native-output`. This expects B001.bin through B007.bin,
each little-endian binary64 with $n,d$, original column-major $X$,
$a,\delta$, $\mu$, column-major mean-one $\Omega$, reported lower,
upper and gap. The native result must use the original archived row
order. The comparison solve uses a seeded random permutation.

Each JSON result records all vertex calculations, every inserted
rectangle and the final cover. The structural test reconstructs
parentage from exact shared faces and requires the surviving cover
to match. Vertex rows contain $a,\delta,L,U$ followed by iteration
count ($-1$ for the determinant test), the relative width or maximum
slope clipping, the initial seed or upper radius, then three unused
zeros. This is a computational trace. Reproduction of the numerical
proof requires executing the solver, not just testing the JSON structure.
The independently run search targets $1/250$ total NLL with a 180-second
soft verifier budget per input. Its reported elapsed time includes the
search, excluding file I/O, compilation and separate attacks.
The script requires the separately proved lower endpoint to be no
smaller than the native lower endpoint. It reprices each candidate
using exact rational matrices, the positive Kummer transformation
and 576-bit scalar enclosures, and checks 212 recurrence probes per
case against direct Kummer ratios. An omitted leaf, a one-ulp seam
edit, malformed shapes and modified native inputs must fail.

The package port and the separate search share the C++ vertex
implementation and FLINT arithmetic. The Python interpolation,
priority queue, affine-rank proposal, rational repricing and
partition audit are separate. This is not independent evidence for
every line of the shared vertex implementation. A failed proof
or budget cutoff must never be interpreted as a certified value.
