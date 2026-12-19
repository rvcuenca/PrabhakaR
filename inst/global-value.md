# Global total negative log-likelihood certificates

All fixed-shape and Student calls first apply the affine dispersion
screen in likelihood-theory.md. For Student, screen at $a=1/2$. The
strict inequalities at this endpoint imply attainment there and coercivity
in the free location and scatter. These properties hold uniformly for the
shape family in the following sense. For $u\ge p$ the radial derivative
$(a+p)/(a+u)$ is increasing in $a$ and hence dominates its value at $1/2$,
including for Gaussian precision. On $[0,p]$ the difference from the
Cauchy radial loss has a common lower bound by continuity on the
compactified shape interval (the gamma ratio limit is one after scaling).
Thus every sublevel lies in a compact geometry set. The profile attains
its minimum over either specified closed shape domain, possibly at
the added Gaussian endpoint in the extended domain.

Without the lower limit on Student $a$, choose $\mu=x_1$,
$\Omega=tI$ and $a=d/(4n)$. If $m\ge1$ observations coincide with $x_1$,
the total NLL equals $[mp-(n-m)a]\log t+O(1)$ as $t$ decreases to zero.
The coefficient is positive. The unrestricted union has no finite MLE.

The API replays all calculations from scratch. No minimality claim for
the exact binary coordinates is made. Distinct shape domains cannot
be interchanged. See the source for resource and numerical refusals.

## 1. Independent point identity

With $p=d/2$, the precision-mean-one Student $t$ density with $2a$ degrees of freedom gives the loss

\[
 F=n[p\log(2\pi)+\log\Gamma(a)-\log\Gamma(a+p)-a\log a]
 +\frac n2\log|\Omega|+(a+p)\sum_i \log(a+u_i),
\qquad u_i=\frac12(x_i-\mu)'\Omega^{-1}(x_i-\mu).
\]

The C++ price uses an Arb Cholesky proof of the candidate and triangular solves. Every floating candidate is interpreted at its actual binary64 location and scatter. The verification script uses exact rationals for $V=2a\Omega$, recomputes all leading principal minors, and evaluates

\[
 n[p\log\pi+\tfrac12\log |V|+\log\Gamma(a)-\log\Gamma(a+p)]
 +(a+p)\sum_i\log(1+(x_i-\mu)'V^{-1}(x_i-\mu))
\]

with 512-bit real balls. Thus the normalization, factor of two and transform between the two scatter conventions are all exercised. Prices must fit inside the stored lower and upper bounds.

## 2. Lower bound for every geometry when a exceeds one half

Take any positive trial weights, rescaled by their exact sum to total $n$. Write $z_i=(x_i,1)$, $M=\sum_i w_i z_i z_i'$, $y_i^0=(n/2)z_i'M^{-1}z_i$ and $r_i=w_i y_i^0$. A common translation used before forming $M$ is a determinant-one congruence. Let $A$ be the block precision satisfying $z_i'Az_i=1+2u_i$ and $|A|=1/|\Omega|$. For an orthonormal eigenbasis of $B=M^{1/2}AM^{1/2}/n$, take squared projections of each unit vector $e_i=M^{-1/2}z_i/\lVert M^{-1/2}z_i\rVert$ as probability weights. The frame identity $\sum_i(2r_i/n)e_i e_i'=I$ implies that these projections, after summing with weights $2r_i/n$, give one in each eigenvector direction. Concavity of the logarithm gives

\[
 \frac n2\log|\Omega|\ \ge\ \frac n2\log|M/n|
       +\sum_i r_i\log(y_i^0/y_i),\qquad y_i=u_i+1/2.
\]

The scalar term after combining the likelihood and this inequality is $k\log(s+y)-r_i\log y$, where $k=a+p$ and $s=a-1/2$. Its derivative has sign $(k-r_i)y-r_i s$. Consequently $y=\max(1/2,sr_i/(k-r_i))$ minimizes it when $0<r_i<k$. The evaluation explicitly checks the strict inequalities. This use of independently minimized radii is conservative.

When a leverage estimate reaches the cap, the code combines the entire determinant bound with the valid Cauchy floor $L_c-C_c-(p+1/2)\sum_i\log y_i$, where $C_c$ is the Cauchy loss constant from Section 1. The mixture coefficient $\eta$ is checked inside $[0,1]$, and the replacement slope $(1-\eta)r_i+\eta(p+1/2)$ must pass the strict test before division. The earlier $r_i\log y_i^0$ contribution is scaled by $1-\eta$. No clipped coefficient is used in isolation. A rounded proposal, robust restart or unit-weight fallback can change tightness but cannot change the inequality.

## 3. Endpoint at a equal to one half

At $m=d+1$, $b=m/2$, use the positive block scatter with top left $\Omega+\mu\mu'$, cross column $\mu$ and lower right one. The lifted loss is scale invariant. Every competitor is on a ray $L\exp(tD)L'$ after positive rescaling, with $t\ge0$, $\mathrm{tr}(D)=0$ and Frobenius norm one. Here $L$ is the anchor's block Cholesky factor. Let $P_i$ be the orthogonal projector onto $L^{-1}z_i$ and $S$ have columns $\mathrm{svec}(P_i-I/m)$ with off-diagonal entries multiplied by $\sqrt{2}$. The directional derivative at zero has modulus at most $g=\lVert b\sum_i(P_i-I/m)\rVert_F$. The second derivative at zero is

\[
 b\sum_i [\mathrm{tr}(P_i D^2)-\mathrm{tr}(P_iD)^2]
 \ \ge\ n/2-g-b\lVert S\rVert_2^2 .
\]

The code upper-bounds $g$ and checks by verified Cholesky that $(n/2-g-\lambda)I-bK$ is positive definite. Here $K$ is the smaller of $S'S$ and $SS'$. This replaces the historical floating eigensystem proposals with a direct positive-definiteness test.

On each ray the scalar Hessian is a sum of variances of slopes in a log-sum-exp. The range of the eigenvalues of $D$ is at most $\sqrt{2}$ by the Frobenius norm. Each tilted mass at $t$ is at least $\exp(-\sqrt{2}t)$ times its mass at zero. Since variance is the minimum mean squared deviation about a common center, curvature on $[0,1/2]$ is at least $c=\lambda\exp(-\sqrt{2}/2)$. The checked inequality $g\le c/2$ implies a nonnegative derivative at $1/2$. Convexity along the entire ray then precludes a better point farther out. The possible loss decrease is at most $g^2/(2c)$. Failure of the positive-definiteness or derivative test gives no success.

## 4. Shape cover and outer tail

The change $V=2a\Omega$ in Section 1 leaves the same unrestricted geometry domain for every $a$. After subtracting $nC(a)$, where $C(a)=\log\Gamma(a)-\log\Gamma(a+p)$, the profiled loss is an infimum of affine functions and hence concave. A chord through two endpoint lower bounds after subtraction lies below this function. Add a supporting tangent to $nC$ at any positive point, justified since the trigamma function decreases. The resulting affine minimum is at an endpoint. Bisection merely proposes a tangent point. This protects against nonmonotone switches of the minimizing geometry.

For the extended domain choose $A=65536$. If $T_a$ has gamma shape and rate $a$, then for $a>A$, $T_a$ times an independent mean-one rescaling of a Beta$(A,a-A)$ variable has gamma shape and rate $A$. At $a=A$ use multiplier one, and at the Gaussian limit use $T_A$ itself. Thus $\mathbb E e^{z T_a}\le(1-z/A)^{-A}$ for $z<A$, including negative $z$. Choose $z=A(p-u)/(A+p)$ and maximize $t^p e^{-(u+z)t}$ to obtain $g_a(u)\le e^{-p}[(A+p)/(A+u)]^{A+p}$. Taking the ratio to $g_A$ gives the uniform loss correction $n[-p+(A+p)\log(A+p)-A\log A+C(A)]$. The outer half-line is represented separately. If its lower bound becomes decisive while the gap is too large, the call stays open.

## 5. Rounding and failure paths

- The lower and upper endpoints are directed out to binary64 via ARF. Certification uses the upward-rounded difference of those public endpoints and checks $100\,\mathrm{gap}\le1$ in Arb. The sign is explicitly checked.
- Each interval split is strictly inside its parent. Both child bounds are evaluated before the parent is replaced, and each child inherits the maximum with the verified parent floor. One minimum over all live intervals and the extended tail supplies the global floor. No mesh points are silently removed.
- A timeout, resource refusal or failure to certify is distinct from success. The clock is cooperative and includes the native entry path. The R caller must separately enforce its public timing requirement. The cost of an individual matrix operation can exceed a remaining allowance.
- Dimensions are checked before multiplication or matrix access. The admission limits are $n\le10^6$, $d\le64$, $100\le\mathrm{bits}\le1024$, at most $10^6$ nodes and an estimated workspace threshold of 256 MiB including the cover. This is a conservative preallocation heuristic rather than a process memory guarantee. The C ABI requires an outer caller to allocate appropriate buffers. A registered length-checked R wrapper is necessary. Neither Cholesky failure nor a critical concentration boundary is automatically interpreted as a divergence proof.
- The stored mesh and selected model are not a self-contained proof transcript. Replay requires recomputation with the original data, domain and code. The ABI implements only a value certificate. Rank and attainment belong to the outer controller.

## Global value at one fixed beta, linked or ordinary shape

A successful native calculation encloses the minimum of the **total**
negative log likelihood over every $\mu\in\mathbb R^d$ and every symmetric
$\Omega\succ0$. It also proves attainment. The represented sample and
shape stay fixed throughout. The argument makes no claim about nearby
shapes, uniqueness, or the unrestricted union of families.

### Objective and derivatives

Let $p=d/2$, $k=a+p$, and let $T=S/m$ be the mean-one precision, where
$m=\mathbb E S$. For $j=0,1,2$, put

$$
g_j(u)=\mathbb E[T^{p+j}e^{-uT}],\qquad
h(u)=-\log g_0(u),\qquad W(u)=g_1(u)/g_0(u).
$$

The moment laws below give finite positive moments of every positive
order. Differentiation under the expectation gives $h'=W>0$ and
$W'=W^2-g_2/g_0\le0$ by Cauchy-Schwarz. With $r_i=x_i-\mu$ and
$u_i=r_i^\top\Omega^{-1}r_i/2$, the objective is

$$
F=np\log(2\pi)+\frac n2\log\det\Omega+\sum_i h(u_i).
$$

Writing $w_i=W(u_i)$, the location and symmetric-matrix gradients are

$$
\nabla_\mu F=-\Omega^{-1}\sum_i w_i r_i,\qquad
\nabla_\Omega F=\frac12\Omega^{-1}
\left(n\Omega-\sum_i w_i r_i r_i^\top\right)\Omega^{-1}.
$$

Thus every stationary point has location $\mu(w)=\sum_i w_i x_i/\sum_i w_i$
and scatter $\Omega(w)=\sum_i w_i(x_i-\mu(w))(x_i-\mu(w))^\top/n$.
Taking the trace after multiplying the scatter equation by $\Omega^{-1}$
gives $\sum_i w_i u_i=np$.

### A finite witness for attainment

For $z_i=(x_i^\top,1)^\top$ and positive weights $v$, define

$$
M(v)=\frac1n\sum_i v_i z_i z_i^\top,\qquad
q_i(v)=\frac12 z_i^\top M(v)^{-1}z_i,\qquad
b(v)=\frac{n}{2\sum_i v_i}.
$$

The code searches for an anchor $v$ and verifies $M(v)\succ0$ and

$$
\max_i v_i q_i(v)<\eta<k,\qquad
u W(u)>\eta\quad\text{for all }u\ge U>0.
$$

The family-specific tests below establish the second inequality.
The average of $v_i q_i(v)$ is $(d+1)/2$, so this method requires
$a>1/2$. Failure to find the witness is inconclusive.

To prove compactness of sublevel sets, write $M=M(v)$,
$e_i=M^{-1/2}z_i/\sqrt{2q_i(v)}$ and $\lambda_i=2v_i q_i(v)/n$.
The $e_i$ are unit vectors with $\sum_i\lambda_i e_i e_i^\top=I$.
Let $D$ map $(x,t)$ to $(x-t\mu,t)$ and set
$A=D^\top\operatorname{diag}(\Omega^{-1},1)D$,
$B=M^{1/2}AM^{1/2}$. Then $z_i^\top A z_i=1+2u_i$ and
$\det A=1/\det\Omega$. Apply scalar Jensen to the eigenvalues of $B$
with weights given by the squared coordinates of each $e_i$ in its
orthonormal eigenbasis. Summing gives

$$
\sum_i\lambda_i\log\frac{1+2u_i}{2q_i(v)}
\ \ge\ \sum_i\lambda_i e_i^\top(\log B)e_i
=\log\det M-\log\det\Omega .
$$

Integrating the tail bound and using continuity on $[0,U]$ yields
$h(u)\ge\eta\log(1+2u)-C$. Hence

$$
F\ \ge\ C_*+\sum_i(\eta-v_i q_i(v))\log(1+2u_i).
$$

Every coefficient is strictly positive. Each sublevel set therefore
has a finite common bound $R>0$ on all radii. Full affine rank follows
from $M\succ0$. The empirical covariance with divisor $n$ is positive
definite and bounded above by $n^{-1}\sum_i r_i r_i^\top\preceq 2R\Omega$.
This bounds the smallest eigenvalue of $\Omega$ away from zero.
Since $h(u)\ge h(0)$, the sublevel also bounds $\det\Omega$ above,
and hence the largest eigenvalue. The radius bound now bounds $\mu$.
Continuity gives compact sublevels and an attained interior minimum.
Every global minimizer consequently satisfies the gradient equations.

### Enclosing all stationary points

The Schur complement of the last entry of $M(w)$ is $\Omega(w)$.
Block inversion gives $u_i=q_i(w)-b(w)$ at stationarity.
Choose $0<\varepsilon\le\min_i q_i(v)/U$. If
$t=\min_i w_i/v_i\le\varepsilon$, then $M(w)\succeq tM(v)$
and $u_i\le q_i(v)/t$. At an index attaining the minimum this implies

$$
w_i\ge W(q_i(v)/t)>\eta t/q_i(v)>t v_i,
$$

a contradiction. The initial bounds are $L_i=\varepsilon v_i$ and
$H_i=W(0)$. Given $L\le w\le H$, inversion reverses the matrix order,
so all stationary radii lie between

$$
u_i^-=\max\{0,q_i(H)-b(L)\},\qquad u_i^+=q_i(L)-b(H).
$$

Intersect each old interval with $[W(u_i^+),W(u_i^-)]$, computing all
radii from the same old bounds. This preserves every stationary point at
every iteration. The intervals can stall. No convergence theorem is
needed for the finite test that follows.

### Bounding the returned candidate's error

The midpoint weights suggest a location and scatter. The code checks
positive definiteness and evaluates the rounded candidate $c$ anew.
Let $\star$ denote any global minimizer. Schur complements preserve
the order $\Omega(L)\preceq\Omega(w^\star)$, since each quadratic
form of a Schur complement minimizes the full quadratic form over the
last coordinate. Concavity of $h$ gives
$h(u_i^c)-h(u_i^\star)\le w_i^\star(u_i^c-u_i^\star)$.
Using $u_i^c\ge0$ and the trace identity yields

$$
0\le F(c)-F(\star)\le
\frac n2\left(\log\det\Omega_c-\log\det\Omega(L)\right)
+\sum_i H_i u_i^c-np=:E .
$$

The lower endpoint bounds $F(c)-E$ from below. The upper endpoint
bounds $F(c)$ from above. The native success test requires the outward
width of these exported endpoints to be at most $1/100$.

### Radial and uniform tail tests

Write $K=k+j$. The three kernels use the same $u$ and $T$ conventions.

**Beta.** Here $S\sim\operatorname{Beta}(a,\delta)$, $\delta>0$,
$m=a/(a+\delta)$, and the beta integral gives

$$
g_j(u)=
\frac{\Gamma(a+\delta)\Gamma(K)}
{\Gamma(a)\Gamma(K+\delta)m^{p+j}}
{}_1F_1(K;K+\delta;-u/m).
$$

Kummer's equation gives
$u g_0''+(k+\delta+u/m)g_0'+k g_0/m=0$. Thus $V=uW$ satisfies

$$
uV'=V(V+1-k-\delta)+(k-V)u/m .
$$

The code verifies $V(U)>\eta$ and
$\eta(\eta+1-k-\delta)+(k-\eta)U/m>0$.
At any subsequent first contact with $\eta$ from above, the derivative
would have to be nonpositive. The equation forces it to be positive
because $k>\eta$.

**Linked.** The raw law mixes unit-rate gamma shapes $a$ and $a+1$
with weights $1-\omega$ and $\omega=ac\in(0,1)$, where $c$ here is
the linked shape parameter. Let $m=a+\omega$ and $z=m/(m+u)$. Then

$$
g_j(u)=\frac{\Gamma(K)z^K}{\Gamma(a)m^{p+j}}
(1-\omega+cKz),\qquad
W(u)=\frac{k+ckz/(1-\omega+ckz)}{m+u}.
$$

Consequently $uW(u)\ge ku/(m+u)>\eta$ for $u\ge U$ if
$(k-\eta)U>m\eta$.

**Ordinary.** Let $0<\alpha<1$, $\delta>0$, $b=\alpha a+\delta$,
$m=a\Gamma(b)/\Gamma(b+\alpha)$, and
$C_j=\Gamma(b)/(\Gamma(a)m^{p+j})$.
The raw moment law for $\Re s>-a$ is

$$
\mathbb E S^s=\frac{\Gamma(a+s)\Gamma(b)}
{\Gamma(a)\Gamma(b+\alpha s)} .
$$

For $u\le40$, the degree $N-1$ and $N$ Taylor polynomials of $e^{-uT}$
bracket it pointwise for even $N$. Integration gives corresponding
truncations of

$$
C_j\sum_{i\ge0}\frac{\Gamma(K+i)(-u/m)^i}
{i!\,\Gamma(\delta+\alpha(K+i))}.
$$

This bound uses the pointwise Taylor remainder sign and requires no
infinite summation. The code encloses both truncations in one Horner evaluation
by including zero in the last coefficient interval. It chooses among
$N=64,128,256,512$.

For the large-radius evaluation and tail proof, write $x=m/u>0$.
Mellin inversion on $0<\Re s<K$ gives

$$
g_j(u)=\frac{C_j}{2\pi i}\int
\frac{\Gamma(s)\Gamma(K-s)}{\Gamma(\delta+\alpha(K-s))}
x^s\,ds .
$$

The interchange follows from the finite moment at $p+j-\Re s$ and
integrability of $\lvert\Gamma(\Re s+it)\rvert$. Shift the line right
to $\Re s=K+\tau$ with $J=36$ and $\tau=J-1/2$. Stirling's formula
on this fixed strip gives exponential decay in the imaginary direction
up to polynomial factors. The residues give

$$
g_j(u)=C_jx^K\left(\sum_{i=0}^{J-1}c_{j,i}x^i+R_j(x)\right),
\qquad c_{j,i}=\frac{(-1)^i\Gamma(K+i)}{i!\,\Gamma(\delta-\alpha i)} .
$$

Reciprocal gamma zeros cancel the corresponding poles. Set
$B_0=\delta-\alpha\tau$, $y=B_0+J>0$ and
$\lambda=\pi(1-\alpha)/2$. The native absolute remainder bound is

$$
\begin{aligned}
\lvert R_j(x)\rvert&\le D_j x^\tau,\\
D_j&=\sqrt{\frac{2}{\pi}}\,
\frac{\Gamma(K+\tau)}{\Gamma(y)\lambda}
\left(1+\frac{\alpha}{y\lambda}\right)
\prod_{i=0}^{J-1}\max\left\{\alpha,\frac{\lvert B_0+i\rvert}{\tau-i}\right\}.
\end{aligned}
$$

Indeed, on the shifted line gamma recurrence reduces the quotient
$\Gamma(-\tau-it)/\Gamma(B_0-i\alpha t)$ to
$\Gamma(1/2-it)/\Gamma(y-i\alpha t)$ times factors bounded by the
displayed maxima. Reflection gives
$\lvert\Gamma(1/2-it)\rvert\le\sqrt{2\pi}\,e^{-\pi\lvert t\rvert/2}$.
For real $v$, the gamma product formula gives

$$
\frac{\Gamma(y)}{\lvert\Gamma(y-iv)\rvert}
=\prod_{\ell=0}^\infty \sqrt{1+\frac{v^2}{(y+\ell)^2}}
\le (1+\lvert v\rvert/y)e^{\pi\lvert v\rvert/2}.
$$

For this inequality separate $\ell=0$, replace $y+\ell$ by $\ell$
for $\ell\ge1$, and use the product for $\sinh(\pi v)/(\pi v)$,
with its continuous value at zero. Bounding the other gamma factor by
$\Gamma(K+\tau)$ and integrating
$(1+\alpha\lvert t\rvert/y)e^{-\lambda\lvert t\rvert}$ over both
half-lines proves the bound.

Finally let $X=m/U$ and $d_i=c_{1,i}-\eta c_{0,i}$.
Since $uC_1x^{k+1}=C_0 x^k$, the code establishes $uW(u)>\eta$
for every $u\ge U$ by verifying

$$
d_0-\sum_{i=1}^{J-1}\lvert d_i\rvert X^i-(D_1+kD_0)X^\tau>0 .
$$

Here $k>\eta$ permits the larger coefficient on the remainder.
This is a uniform test over the entire tail.

### Numerical scope

Binary64 inputs are interpreted as exact dyadics. FLINT/Arb ball
arithmetic encloses the proof operations, including Cholesky factors,
triangular solves, special functions and endpoint conversions. A common
translation of all observations is used in the lifted system. The
candidate is evaluated in the original coordinates. Exported weight bounds
are rounded outward before the final determinant and error calculation.
Monotonicity of $h$ allows endpoint evaluation of radius intervals.
Unproved inequalities, failed positivity checks, resource limits or an
excessive final width can prevent certification. The clock is checked
between computations and cannot interrupt an individual library call.
There is no guarantee of a particular run time or precision requirement.
