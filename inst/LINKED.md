# Joint optimization over the bounded linked family

The domain is $1/2\le a\le32$, $1/128\le t=ac\le127/128$, $\mu\in\mathbb R^d$ and $\Omega\succ0$. The two independent shape coordinates in the proof are $a$ and $v=\operatorname{logit}(t)$. The value guarantee applies to this entire family. It does not imply that the optimizing shape is unique or that other families have been excluded.

## Parameterization and existence

Set $p=d/2$, $m=d+1$, $k=a+p$, $k_0=m/2$, $e=tk/[a(1-t)]$, $V=(a+t)\Omega$, $r_i=(x_i-\mu)^\top V^{-1}(x_i-\mu)/2$, and $C(a)=\log\Gamma(a)-\log\Gamma(a+p)$. The raw precision mixes two unit-rate gamma laws of shapes $a,a+1$ with weights $1-t,t$. Integration gives

$$
F=n\{p\log(2\pi)+C(a)-\log(1-t)\}+\tfrac n2\log\det V
 +\sum_i\{k\log(1+r_i)-\log[1+e/(1+r_i)]\}.
$$

For fixed $V,\mu$, this is bounded below by the Student loss at $a=1/2$ with the same **raw** scatter $V$ plus a constant uniform on the closed shape rectangle. Indeed $k\ge k_0$ and $e$ is bounded. The Cauchy routine inherited from 9026 checks the lifted, trace-free curvature and gradient. Here are the details needed from that check.

Let $y_i$ be data whitened at the accepted Cauchy candidate in its **mean-one scatter** coordinates, $z_i=(y_i^\top,1)^\top$, $P_i=z_i z_i^\top/\|z_i\|^2$. The lifted Cauchy objective, up to a constant, is

$$
H(A)=k_0\sum_i\log(z_i^\top A z_i)-\tfrac n2\log\det A,\qquad A\succ0 .
$$

It is homogeneous of degree zero. Any such $A$ corresponds after scalar rescaling to an ordinary location and positive-definite scatter by setting the scalar Schur complement of the upper-left block to one. Along $A=\exp(sD)$, $D$ symmetric, trace free and $\|D\|_F=1$, each log term has nonnegative second derivative equal to a tilted variance of eigenvalues of $D$. The range of those eigenvalues is at most $\sqrt2$. The variance at $s\ge0$ is at least $\exp(-\sqrt2s)$ times its value at zero by minimizing tilted squared deviations about a common center. The norm of the gradient at zero has upper bound $g$ from $k_0\sum_i(P_i-I/m)$. Initial curvature is at least

$$
n/2-g-k_0\|S\|_2^2,
$$

where the columns of $S$ are isometric vectorizations of $P_i-I/m$. Indeed the sum of tilted second moments at zero is at least $n/2-g$ including $k_0$, while the sum of squared means is at most $k_0\|S\|_2^2$. The verified Cholesky test proves a positive lower bound $\lambda$ on this expression and verifies $g\le \lambda \exp(-\sqrt2/2)/2$. Hence each ray has nonnegative derivative at $s=1/2$ and uniformly positive derivative at $s=1$ by integration on $[1/2,1]$. This proves coercivity on the determinant-one slice and the existence of a minimizer $A_*$ with $\|\log A_*\|_F\le1/2$. It also gives compact Cauchy sublevels in location and scatter by the continuous rescaling above. The same follows for the linked objective by the uniform comparison and compact shape rectangle.

## A positive lower weight bound including the critical endpoint

Define $M(w)=n^{-1}\sum_i w_i z_i z_i^\top$, $q_i(w)=z_i^\top M(w)^{-1}z_i/2$, $b(w)=n/(2\sum_iw_i)$. The first-order equation for the homogeneous Cauchy objective gives exact auxiliary weights $s_i=m/(z_i^\top A_* z_i)$ such that $M(s)^{-1}=A_*$ and $s_iq_i(s)=k_0$. Consequently $s_i\ge \exp(-1/2)m/\|z_i\|^2$ and $q_i(s)\ge \exp(-1/2)/2$. No rounded vector is treated as an exactly balanced witness.

At any linked minimizer for fixed shape, the location and raw scatter are the weighted mean and centered weighted scatter with divisor $n$. Block inversion gives

$$
r_i=q_i(w)-b(w),\qquad
w_i=W(r_i)=\frac{k+\lambda_i}{1+r_i},\qquad
\lambda_i=\frac{e}{1+r_i+e}.
$$

Here $W$ is positive and decreasing. The scatter equation implies $\sum_i w_i r_i=np$, so $\overline w=a+\overline\lambda$. Since $e w_i=(k+\lambda_i)\lambda_i/(1-\lambda_i)$ is convex in $\lambda_i$, the mean of the latter is at most the positive root $L$ of

$$
(1+e)L^2+[k-e(1-a)]L-ea=0.
$$

Thus $b\ge b_0=1/[2(a+L)]$ and $b\le1/(2a)$. The code rounds the former downward. For $Y=1+r$ and $A=a-1/2$ the sign of $(r+b_0)W(r)-k_0$ is the sign of

$$
A Y^2+[e(A+1)-k(1-b_0)]Y-e(k+1)(1-b_0).
$$

At $a=1/2$ the exact linear coefficient is positive because $e=(k+L)L/[(a+L)(1-L)]>kL/(a+L)=k(1-b_0)$. The code verifies positivity of both the polynomial and its derivative at $Y=1+U$ after rounding. As $A\ge0$, this proves the strict inequality for every $r\ge U$.

Let $\tau=\min_i w_i/s_i$. If $\tau\le\min_i q_i(s)/(U+1)$, choose a minimizing row $i$. Since $M(w)\succeq\tau M(s)$,

$$
r_i\le q_i(s)/\tau-b_0=:R,\qquad R\ge U,\qquad
w_i\ge W(R)>k_0\tau/q_i(s)=\tau s_i.
$$

This is impossible. In particular $w_i>\exp(-1)m/[2\|z_i\|^2(U+1)]$. The implementation starts with the smaller coefficient $0.08$ and the upper bound $W(0)$. Each pass uses old lower and upper vectors $l,h$ to enclose all $r_i$ between $\max(0,q_i(h)-b_{\max})$ and $q_i(l)-b_{\min}$. Applying the decreasing functions $W,\lambda$ gives weight and posterior intervals. Both identities for $\overline w$ tighten $b$ in subsequent passes. No convergence claim is needed.

## Fixed-vertex objective floor

Let $w^0$ be represented midpoint weights and $\rho<1$ satisfy $(1-\rho)w^0\le w\le(1+\rho)w^0$ throughout the surviving box. The midpoint geometry uses the exact weighted mean and raw scatter. Concavity in each radius bounds its excess loss by that of the quadratic weighted Gaussian majorant tangent at the unknown optimum. For $H=M(w^0)^{-1/2}M(w)M(w^0)^{-1/2}$ the latter excess is

$$
\tfrac n2\{\operatorname{tr} H-m-\log\det H-[u-1-\log u]\},
\qquad u=\overline w/\overline{w^0}.
$$

This follows by taking the Schur complements of both lifted scatter matrices. All eigenvalues of $H$ are in $[1-\rho,1+\rho]$ and the bracketed term is nonnegative. Thus the floor is the midpoint price minus $nm[-\rho-\log(1-\rho)]/2$. The separately exported model is repriced with the returned binary64 $a,c,\mu,\Omega$ and an exact check of $ac$.

When $\rho>0.003$, a second bound uses the global Student floor at the same $a$. Put $s=a/(a+t)$ and compare against Student raw scatter $sV$. The per-row difference including determinant is

$$
a\log s-\log(1-t)-k\log(1-(1-s)z)-\log(1+ez),\qquad z=(1+r)^{-1}.
$$

It is convex in $z$. Its minimum on $[0,1]$ occurs at $[e-k(1-s)]/[e(k+1)(1-s)]$ clamped to that interval. The larger of the two valid floors is retained.

## Continuous interpolation and the independent-row comparison

Subtract $nG(a,v)$ where $G=C(a)+\log(1+\exp(v))$. For each fixed $V,\mu$ the remaining shape dependence is

$$
\sum_i\left[(a+p)\log(1+r_i)-\log\{1+\exp(v+\log(1+p/a)-\log(1+r_i))\}\right].
$$

The function $\log(1+p/a)$ is convex, and the softplus is increasing and convex. The displayed sum is jointly concave. Taking its infimum over all $V,\mu$ preserves concavity. Also $G$ is convex since $C''(a)=\psi'(a)-\psi'(a+p)>0$. For any cell and tangent $T$ supporting $G$, its whole-cell floor is

$$
\min_{j\ \mathrm{corner}}\{L_j-n[G_j-T_j]\}.
$$

In the $v$ coordinate the tangent error is the Bernoulli relative entropy with tangent probability first. The code retains the parent floor until both child bounds are available, and each child inherits it. The trace checker reconstructs the exact split tree by matching adjacent children and verifying both the root and every inherited floor.

The separate row comparison uses the **same cells, corners, tangent errors and parent rule**. For each choice of reference corner $(l,t_0)$ at the lower $a$ endpoint, subtract its row loss from that at corner $(a,t)$. With $z=(1+r)^{-1}$, the difference is

$$
D(z)=C(a)-C(l)-\log[(1-t)/(1-t_0)]-(a-l)\log z-\log[(1+e z)/(1+e_0 z)].
$$

Each row is relaxed to an independent choice of corner and radius in the difference term. The reference objective keeps its global floor. The resulting cell floor is the maximum over the two references of

$$
L_{l,t_0}+n\min_j\{\inf_{0<z\le1} D_j(z)-[G_j-T_j]\}.
$$

For $a=l$, the infimum is at an endpoint, including the limit at zero. For $a>l$, a possible interior minimum is the smaller positive root of $(a-l)(1+ez)(1+e_0z)-(e_0-e)z=0$. Testing it and the endpoint $1$ suffices. This benchmark relaxes both corner choice and radial differences. It is not an assertion that every conceivable row-based method must lose the observed amount.

## Arithmetic and independent checks

FLINT real balls enclose the Cauchy proof, threshold polynomial, shape terms, prices, determinant corrections and final certificate. The repeated leverage steps use binary64 with round-to-nearest, normal exponent range for material terms, no fast math and bounded dimensions $n\le2048$, $m\le10$. Offsets $2^{-46}|x|+10^{-220}$ on each side cover normal rounding, outward-correction rounding and vanishingly small terms for elementary interval operations. Inputs $w$ are checked in $(10^{-25},10^8)$. All intermediate sweep blocks are checked within $10^{50}$. The positive inverse pivots are checked separately. These checks keep products during the symmetric block sweep far below overflow. Each sweep uses the scalar Schur complement, updating the inverse processed block and the remaining Schur block before changing the pivot column.

For the lifted lower-triangular products $x$ of the whitened rows, Arb checks $|x-\widehat x|\le 2^{-46}|\widehat x|+10^{-160}$ with $|\widehat x|<10^{20}$. The sums $\sum w_i\widehat x_i$ use an outward error $2^{-38}\sum |w_i\widehat x_i|+10^{-135}$ before the block sweep. With unit roundoff $2^{-53}$, the standard product-sum bound $\gamma_{2049}<2.28\times10^{-13}$ follows by expanding each path's rounding factors. The positive absolute sum has the same bound. These errors and the input enclosure are covered by the chosen inflation, including the absolute part $2048\cdot10^8\cdot10^{-160}$. The two mean identities use the same $2^{-38}$ multiplier on positive sums.

For a final leverage dot product of length at most 55, let $y$ be the lower endpoint of each scaled inverse coefficient interval, $d_y$ its width. The error allowance sums $|\widehat x|(d_y+2^{-38}|y|+10^{-110})$, doubles it, then adds $10^{-75}$. This covers the coefficient widths, $\gamma_{56}<6.3\times10^{-15}$, product input errors, and the remaining absolute errors from the scaled coefficients, bounded by $55\cdot 2048\cdot10^{50}\cdot10^{-160}$. Bounds on the intervals are checked before use. The audit build independently computes **every leverage endpoint** by Arb Cholesky and triangular solves, verifies every scalar weight and posterior update against real balls and checks midpoint containment. Any failed containment aborts the case.

The Python checker uses exact rational scatter leading minors, inverse and radii, then directly evaluates the two gamma-mixture contributions. It independently checks the whole shape tree given the native vertex floors. It does not reconstruct the latter floors from traces alone. The slow audit and ordinary solves must yield byte-identical proof records at matching inputs. The implementations share the FLINT arithmetic family.
