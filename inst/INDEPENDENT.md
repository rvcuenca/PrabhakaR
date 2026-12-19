# Independent verification of the seven moving boxes

## Scope and data

This checker independently bounds the infimum on each declared box with unrestricted location and positive-definite scatter. It requires a strict lower shape endpoint above 1/2 and additional successful tail and leverage tests. A verified neighborhood covers only its input box. It cannot establish the gap over other families or over the remainder of the bounded prototype.

Run the checker in a fresh process. The example assumes that the earlier fixed-shape audit modules and the archived matrices are in `qa`, the seven native buffers are in `run` and the new output directory is `verified`.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B independent.py --qa qa --run run --out verified --bits 224
```

Each of `M001.bin` through `M007.bin` uses little-endian binary64 values, with matrices in column-major order. The entries in sequence are

1. Number of rows, dimension and family code (1 beta, 2 linked, 3 ordinary).
2. The original data matrix, the low shape vector, the high shape vector and the fitted shape vector.
3. Location, normalized scatter, lower and upper vectors of mean-one stationary weights.
4. Total lower bound, total upper bound and outward gap.

Shape coordinates are $(a,\delta)$, $(a,c)$ or $(a,\delta,\alpha)$. Data, family, original-case order and containment of the archived shape are checked. The native verifier separately binds the exact box to the caller's requested problem. No archived fitted geometry is used. The input digest, fitted shape and box are retained in the JSON record.

Each fit is independently repriced at its exact dyadic parameters. Exact rational linear algebra checks symmetry and every leading principal minor, then computes the determinant and every radius. Arb evaluates scalar functions at 640 or more bits, with integrated odd/even Taylor brackets through degree 400 for beta and ordinary, or an explicit sum of the two gamma components for linked. The input reader rejects truncated or nonfinite buffers. Nine negative controls per case target changed data, shape, endpoints, gap, reversed or forged weights, singular scatter and false price claims.

## Global lower bounds independent of the native weights

Let $p=d/2$, $k=a+p$ and $S$ denote the unnormalized precision. Write $m=\mathbb E S$ and $T=S/m$. The raw scatter $V=m\Omega$ ranges over the same positive-definite cone as $\Omega$ for each shape. At raw radius $r=(x-\mu)^\top V^{-1}(x-\mu)/2$ the loss term is
\[
 h(r)=-\log\mathbb E[S^p e^{-rS}].
\]
The log determinant term now uses $V$. Write $J(s)$ for the global infimum at shape $s$. Separate fixed-shape enclosures of $J$ come from the earlier Python implementation in `weights/stationary.py` and `radial/pn_radial.py`, including its own proof of the tail, attainment and stationary-weight enclosure. Every physical corner and the fitted shape are solved. Two additional linked vertices from an enclosing rectangle are also solved. The independent global minimizer weight intervals at the physical test shapes must all be contained in their native mean-one intervals. These finitely many containment tests supplement the continuous lower-bound argument.

### Physical-coordinate interpolation

Let $a\in[A,B]$ and the second coordinate lie in $[d_0,d_1]$. Write $\Psi(x)=\psi'(x)=\zeta(2,x)$. If the separate second derivatives of every row loss are bounded above by $C_a,C_d$, linear interpolation first along one coordinate and then the other gives
\[
 J(s)\ge \min_v L_v-\frac n8\{C_a(B-A)^2+C_d(d_1-d_0)^2\},
\]
where $L_v$ is a certified global lower bound at vertex $v$. Indeed, subtracting the quadratic with the asserted curvature makes a function concave on that coordinate. Each interpolation error is at most the curvature times the squared length divided by eight. All shape vertices use the same geometry before taking the infimum. No differentiability of the profile is needed.

For beta, $h-\log B(a,\delta)$ is concave by Hölder's inequality applied to the integral with kernel $s^{a+p-1}(1-s)^{\delta-1}e^{-rs}$. Thus
\[
 C_a=\Psi(A)-\Psi(B+d_1),\qquad C_d=\Psi(d_0)-\Psi(B+d_1).
\]
For linked, put $z=(1+r)^{-1}$. Then
\[
 h=\log\Gamma(a)-\log\Gamma(k)-k\log z-\log(1-ac+ckz).
\]
Use
\[
 C_a=\Psi(A)+\left(\frac{d_1}{1-Bd_1}\right)^2,
 \qquad C_d=\max\{p,B/(1-Bd_1)\}^2 .
\]
The first bound uses $0\le1-z\le1$. The second uses that $(-a+kz)/(1-ac+ckz)$ is increasing in $z\in[0,1]$, with absolute endpoint values $a/(1-ac)$ and $p/(1+cp)$.

For ordinary, first apply the uniform transfer below. On the resulting line $\alpha=\alpha_0$, $\delta=d_1$ the normalizer is $C(a)=\log\Gamma(a)-\log\Gamma(\alpha_0a+d_1)$. The raw laws are power tilts in $a$, since weighting $S$ by $S^{a'-a}$ and renormalizing gives the moments of the law at $a'$. Uniqueness follows from the Mellin transform on a neighborhood of zero. Hölder again makes $h-C$ concave. Use $C_a=\Psi(A)-\alpha_0^2\Psi(\alpha_0B+d_1)$ and $C_d=0$ on this line.

### Transfer for ordinary precision

Set $\alpha\in[\alpha_0,\alpha_1]$, $b=\alpha a+\delta$ and $b_0=\alpha_0a+d_1$. For fixed $a$, the reference $(a,d_1,\alpha_0)$ is obtained by multiplying $S$ by an independent variable with moment
\[
 \frac{\Gamma(b+\alpha s)\Gamma(b_0)}
      {\Gamma(b)\Gamma(b_0+\alpha_0s)}.
\]
This follows from the ordinary moment identity. The multiplier is the $\alpha$ power of the raw precision with parameters $(b,b_0-\alpha_0 b/\alpha,\alpha_0/\alpha)$. Use the beta law when the third coordinate is one and the identity multiplier at identical parameters. The second coordinate is nonnegative and can vanish here only at the reference.

Normalize the multiplier to mean one and write its moments as $m_j$. Put $\kappa=m_{p+1}/m_p$. Under its $p$-size-biased law, Jensen's inequality gives $g_0(u/\kappa)\ge m_p g(u)$ for the mean-one radial kernels. Changing the reference scatter from $\Omega$ to $\kappa\Omega$ shows that the per-row cost is
\[
 D=p\log m_{p+1}-(p+1)\log m_p.
\]
Linear terms in the log moment cancel. For a log moment $K$ with $K(0)=0$, this functional is
\[
 \int_0^p tK''(t)\,dt+\int_p^{p+1}p(p+1-t)K''(t)\,dt.
\]
For the multiplier, $K''(t)$ is the sum over $j\ge0$ of
\[
 (a+t+(\delta+j)/\alpha)^{-2}
 -(a+t+(d_1+j)/\alpha_0)^{-2}.
\]
Each difference is nonnegative, decreases with $a$, and is largest at $\delta=d_0$, $\alpha=\alpha_1$. The checker therefore subtracts $nD$ evaluated at $(A,d_0,\alpha_1)$ relative to $(A,d_1,\alpha_0)$. This argument covers the closed cell, including each face. The moving-coordinate curvature calculation for ordinary uses only the two reference-line endpoints.

### A second interpolation and the paired comparison

For each chart below, $h_s(r)-C(s)$ is concave in the displayed coordinates at every fixed raw radius. Choose a single affine lower bound $T(s)\le C(s)$ and let $e_v$ be an upper bound for $C(v)-T(v)$ at each vertex. With interpolation weights $\lambda_v$ of any point,
\[
 h_s(r)\ge\sum_v\lambda_v[h_v(r)-e_v].
\]
Consequently $\min_v(L_v-ne_v)$ is also a global floor before the ordinary transfer cost.

For beta use the tangent of the convex log beta normalizer at the midpoint. For ordinary use the tangent of $C(a)$ above. Convexity follows from its interpretation as the log normalizer of a power tilt. For linked let $t=kc/(1-ac)$ and $\lambda=\log t$. Enclose the original shape rectangle in the rectangle of $(a,\lambda)$ defined by its extreme values. Both partial derivatives of $t$ are positive. Vertices convert back exactly by $c=t/(a+p+at)$, with $ac<1$. The normalizer is
\[
 C=\log\Gamma(a)-\log\Gamma(a+p+1)+\log(p+a+a e^\lambda).
\]
The remaining term is $k\log(1+r)-\log(1+e^\lambda/(1+r))$, which is concave. The checker uses a tangent to the convex log gamma difference and a tangent to the convex function $\log(p+e^u+e^{u+\lambda})$ at $u=\log a_{\rm mid}$ and $\lambda=\log[(t_{\min}+t_{\max})/2]$. Its coefficient on $u$ is positive. Replace $u=\log a$ by its lower chord on $[A,B]$ to get a valid affine function of $(a,\lambda)$. At vertices this chord equals $\log a$ exactly.

To compare shared and independent shape choices on the identical cell, independently enclose all raw stationary weights on this rectangle or reference line. The tilted raw precision mean $W$ increases with $a$ and decreases with $\delta$ in the beta family, by covariance with $\log S$ and $\log(1-S)$. It increases with $a$ on the ordinary line by power tilting. In the linked chart it is $(k+t/(1+r+t))/(1+r)$, increasing in both $a$ and $t$. Hence the extreme raw $W$ functions are obtained at two known endpoints. The lower endpoint's independently verified raw tail $r W(r)\ge p+A$ for $r\ge40/m_{\min W}$ is uniform. Here $m_{\min W}$ is the mean at the lower-$W$ corner. The same leverage and simultaneous-enclosure proof as in `weights/WEIGHTS.md` now applies using the raw lower and upper functions.

For the resulting raw box $[l,h]$, take $w_0=(l+h)/2$, $\rho=\max_i[(h_i-l_i)/(h_i+l_i)]$. Every stationary moment matrix is between $(1-\rho)M(w_0)$ and $(1+\rho)M(w_0)$. The quadratic regret proof in `weights/WEIGHTS.md` gives a uniform cost $E=n(d+1)[-\rho-\log(1-\rho)]/2$ at the geometry of $w_0$. The fitted geometry stored in the native output plays no role in this comparison.

With $u_i$ at that common raw geometry, let $d_{iv}$ be the directed lower endpoint of $h_v(u_i)-e_v$. The shared and rowwise columns use, respectively,
\[
 \min_v\sum_i d_{iv}\quad\text{and}\quad \sum_i\min_v d_{iv}.
\]
Both add the same Gaussian constant and determinant term and subtract the same $E$ and any ordinary transfer cost. Their difference measures the cost of letting each row choose its own vertex in this relaxation. It is not an estimate of a change in the MLE.

## Acceptance and reproducibility

The largest of the physical, transformed-vertex and shared-anchor floors certifies the reported native lower endpoint only if it is at least as large. The reprice must justify the reported upper endpoint. Each independently computed in-box feasible upper bound must also dominate the reported floor. A gap larger than $1/100$ or failure of any required inequality rejects the case. Output decimal bounds are directed. JSON rational strings preserve the proof values. Rerunning the checker recomputes all corner solves and the raw enclosure. It does not use the JSON as a cache.

Both implementations use FLINT/Arb. Independence here refers to separate code, fixed-shape solves and lower-bound constructions. No claim of arithmetic-library independence or native Windows validation is made.
