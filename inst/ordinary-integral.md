# Shared interpolation of the ordinary PN profile

## Statement and scope

Take the ordinary law with $a,\delta>0$, $0<\alpha<1$ and set
\[
 r=\delta/\alpha,\qquad A=a+r,\qquad
 x=(1-\alpha)^{-1},\qquad t=1/x,\qquad p=d/2.
\]
For each vertex $j$ of a closed box in $(a,r,x)$, let $L_j$ be a verified lower bound for the total NLL over every location and positive-definite scatter. Let $B_i$ bound the corresponding pure second partial derivative of **each observation's** NLL from above at fixed raw geometry, uniformly on the box. All three constants below are nonnegative. With box widths $w_i$, a common lower bound is
\[
 \boxed{L=\min_j L_j-\frac n8\sum_{i=1}^3 B_i w_i^2.}
\]
For each coordinate subtract its quadratic $B_i q_i^2/2$ from the row loss. The result is separately concave. Repeated chord interpolation gives product weights on the same vertices for every row. For each coordinate the exact penalty is half the curvature bound times the variance of its two-point chord law, at most $B_iw_i^2/8$. Sum over rows **before** taking the minimum over vertices. Taking an infimum over geometry now preserves the inequality. This argument needs no mixed derivative estimate, no fixed optimizer and no differentiability of the profile.

A geometry with the same raw scatter at different vertices generally has different mean-one scatter. The mapping is onto at every shape. If every chosen vertex NLL is coercive, the same argument, before replacing vertex functions by constants, proves uniform coercivity on the whole box. The minimum of finitely many coercive functions is coercive. The conversion back to mean-one coordinates uses a positive continuous factor on a compact box. Continuity then gives joint attainment.

## A common positive integral

Let $Z$ have Laplace transform $\exp(-s^\alpha)$ and let $E$ be unit exponential. Kanter's factorization gives
\[
 Z^{-\alpha}\overset d=
 \frac{\sin(\pi z) E^t}{\sin(\pi\alpha z)^\alpha\sin(\pi t z)^t},
 \qquad z\sim\mathrm{Unif}(0,1),\quad E\perp z.
\]
One direct verification uses the inverse Laplace integral of $s^{-1}\exp(-s^\alpha)$ for the CDF at $b>0$. In the upper half-plane deform the vertical contour onto
$s=R e^{i\phi}$, $R=(\sin(\alpha\phi)/(b\sin\phi))^{1/t}$, $0<\phi<\pi$, and take the conjugate path below. The radius increases from $(\alpha/b)^{1/t}$ to infinity because $v\cot v$ decreases. Use the principal branch, a Bromwich abscissa larger than this initial radius, and circular connecting arcs. Near $\arg s=\pi/2$ on these arcs, $\Re s$ is bounded above and $\Re s^\alpha$ grows as a positive multiple of $|s|^\alpha$. Farther left the negative linear term dominates. Thus the arcs vanish. The exponent on the path is real and equals
$-b^{-\alpha/t}\sin(t\phi)\sin(\alpha\phi)^{\alpha/t}/\sin(\phi)^{1/t}$.
Only the imaginary part $d\phi$ of $ds/s$ contributes. The resulting real integral is exactly the exponential survival probability in the displayed factorization.

Use $D=-4/5$, $q=\alpha^\alpha t^t\exp(D\alpha)$, $T=q Z^{-\alpha}$ and tilt $T$ by $T^A/\mathbb E T^A$. Independently take $B\sim\mathrm{Beta}(a,r)$ and set $S=BT$ with this tilted $T$. Mellin integration of the Laplace transform gives
$\mathbb E T^s=q^s\Gamma(1+s)/\Gamma(1+\alpha s)$ before tilting for $s>0$. The beta moment formula after tilting yields
\[
 \mathbb E S^s=q^s
 \frac{\Gamma(a+s)\Gamma(\alpha A)}
      {\Gamma(a)\Gamma(\alpha A+\alpha s)}.
\]
This identity in a neighborhood of zero identifies the raw ordinary law up to scale. Its mean is $m=q a\Gamma(\alpha A)/\Gamma(\alpha A+\alpha)$. Raw scatter $V$ corresponds to mean-one scatter $V/m$.

Define $y=\log T$, $h(z)=\log[\sin(\pi z)/(\pi z)]$, and
\[
 H=h(z)-\alpha h(\alpha z)-t h(tz),\quad
 \Phi=xH,\quad \ell=xy-\Phi-D(x-1).
\]
Then $E=e^\ell$. Transport the uniform angle using $z=x\rho/(1+x\rho)$, $\rho>0$, with Jacobian $J=x/(1+x\rho)^2$. The two changes of variables contribute $xJ e^\ell$. For a fixed raw radius $u\ge0$, apart from the Gaussian determinant and $2\pi$ factors, the row NLL becomes
\[
 C-\log\int_{(0,1)\times\mathbb R\times(0,\infty)}
 \exp P\,dB\,dy\,d\rho,
\]
\[
 \begin{aligned}
 C&=\log\Gamma(a)+\log\Gamma(r)-\log\Gamma(\alpha A)
      -\log(x-1)+A\log q,\\
 P&=(a-1+p)\log B+(r-1)\log(1-B)+(A+p)y
      -u B e^y+\ell-e^\ell+\log J.
 \end{aligned}
\]
The normalizer is $\log[\mathrm B(a,r)\mathbb E T^A/x]$. The exponential variable conditional on the beta value and the angle **under the row integral** has a gamma law of shape $1+(A+p)t$, with a decreasing tilt $\exp[-uB\exp(H+D\alpha) E^t]$.

## Pure curvature bounds

Differentiating a log integral adds the variance of the first derivative. The row NLL thus has second derivative at most $C_{ii}+\mathbb E[-P_{ii}]$ for each coordinate. Finite radii can be arbitrary. Differentiation follows locally by domination on each compact parameter box. In the transformed angle formulas below $\Phi_{xx}$ and $x\Phi_x-\Phi$ stay bounded, including the limits $z=0,1$. Also $H$ is bounded above. On each compact shape box the derivatives of $P$ of orders one and two are bounded by sums of products of powers of $E,|\log E|,|y|,|\log B|,|\log(1-B)|$. In the integration variables, factors $E^j|\log E|^k E e^{-E}$ are bounded for all $E>0$, and decay faster than any exponential in $y$ as $y\to+\infty$ since $H$ is bounded above. At $y\to-\infty$ the factor $\exp((A+p)y)$ gives exponential decay. The beta powers have integrable logarithmic moments and $J=O((1+\rho)^{-2})$ uniformly. This also proves continuity in a bounded set of radii.

For the first two coordinates $P$ is affine. Write $\psi$ for the digamma and $\psi_1$ for the trigamma.
\[
 C_{aa}=\psi_1(a)-\alpha^2\psi_1(\alpha A),\qquad
 C_{rr}=\psi_1(r)-\alpha^2\psi_1(\alpha A).
\]
These give upper bounds by monotonicity of $\psi_1$. For the third coordinate
\[
 C_{xx}=-\frac{A^2}{x^4}\psi_1(\alpha A)
  +\frac{1}{(x-1)^2}
  +\frac{A}{x^3}\left[2\psi(\alpha A)+\frac{x}{x-1}
             -2\log(x-1)-2D\right].
\]
The code encloses this expression using interval arithmetic and monotonicity of $\psi,\psi_1$.

At fixed $\rho$ write $R=x\Phi_x-\Phi$, $G=x^2\Phi_{xx}$. Direct differentiation gives
\[
 x^2(-P_{xx})=
 1-2z^2+(1-E)G+E(\log E-R-D)^2.
\]
The beta and angle conditional law of $E$ is stochastically dominated by the unit-rate gamma law of shape
$Q=1+(a_{\max}+r_{\max}+p)/x_{\min}$.
The decreasing tilt reduces expectations of increasing functions by the covariance inequality. Increasing a gamma shape at fixed rate adds an independent nonnegative gamma variable. For $c=R+D$, the positive-log part of $E(\log E-c)^2$ is increasing, while its negative-log part never exceeds $4\exp(c-2)$. Hence a valid upper bound on its expectation is
\[
 V(c)=Q\{[\psi(1+Q)-c]^2+\psi_1(1+Q)\}+4\exp(c-2).
\]
This uses the full squared-log moment of the dominating gamma law for the positive-log part. Convexity of $V$ permits evaluating just both endpoints of an enclosing interval for $c$.

On each angular bin use an upper bound for
\[
 1-2z^2+\max\{0,G,(1-Q)G\}+\max_{c\in[R]+D}V(c).
\]
Take the maximum across bins and zero, divide by $x_{\min}^2$ and add the upper bound on $C_{xx}$. All curvature outputs are truncated from below at zero. No truncation terms are needed at the radial endpoint or at infinity. The argument applies simultaneously to every finite $u\ge 0$.

## Enclosing the transported angle without singular arithmetic

Put $w=\alpha z$, $v=tz$, $f(z)=h(z)-\log(1-z)$, $g=f'$, $j=f''$. The function $f$ is symmetric about $1/2$, with $f(0)=f(1)=0$. Euler's product for sine gives
\[
 f(z)=\log(1+z)+\sum_{m=2}^\infty[\log(1-z/m)+\log(1+z/m)].
\]
The second and fourth derivatives are negative throughout $[0,1]$, by uniform convergence of the grouped derivative series. Thus $g$ decreases and both $f$ and $j$ have minima at an endpoint on any interval, with maxima at an endpoint or $1/2$. Endpoint continuations are $g(0)=1$, $g(1)=-1$ and $j(0)=j(1)=1-\pi^2/3$.

The singular logarithms in $\Phi$ combine to $-(x-1)\log(1+\rho)-\log(1+(x-1)\rho)$. Using $xz'=z(1-z)$, $xw'=z(1-w)$ and $xv'=-zv$ gives
\[
\begin{aligned}
 R={}&\log\frac{1-v}{1-w}-\frac z{1-v}-f(w)+f(v)\\
     &+xz[(1-z)g(z)-\alpha(1-w)g(w)+tv g(v)],\\[3pt]
 G={}&\frac{z^2}{(1-v)^2}
    +2zx[(1-z)^2g(z)-(1-w)^2g(w)-tvz g(v)]\\
    &+z^2x[(1-z)^2j(z)-\alpha(1-w)^2j(w)-tv^2 j(v)].
\end{aligned}
\]
Each of 256 closed angular bins is covered in its entirety. Domain, shape and angle endpoints are rational. FLINT Arb encloses all transcendental and real operations.

## Executable instance and interpretation

Run from a directory where the Stage III audit programs and data are available under `stage/qa`, adjusting paths to the actual archive layout.

```bash
OPENBLAS_NUM_THREADS=1 python -B iv/theory/demonstration.py stage/qa --bits 160 --seed 0 --out ordinary-proof
```

The center is the archived ordinary shape of A/ordinary5. The half-widths in $(a,r,x)$ are $1/128,1/500,1/5$. Exact tests check containment in the bounded prototype and confirm that the box includes the original-coordinate rectangle of half-widths $1/128,3/2000,1/1000$ in $(a,\delta,\alpha)$. Both checks use coordinatewise monotonicity. Four equal consecutive $x$ intervals give 20 distinct vertices. A separate center solve supplies the feasible point. Only the data matrix and the declared shape enter these solves. The Stage III verifier checks the vertex certificates at higher precision, sharing the ordinary tail lemma. Every cell is checked again after increasing arithmetic precision. Removing any single required vertex must fail the coverage check.

The two comparison floors refer to one common raw geometry. At that geometry the same verified row enclosures and interpolation penalties are used for both calculations. The shared floor takes a minimum after summing over observations. The independent floor sums per-observation minima. Only the separate vertex profile bound is global over all geometry. The code provides evidence for this continuous ordinary neighborhood. Exhaustive coverage of the entire prototype would additionally require valid global vertex floors and an adequate gap on the rest of the domain.

A development review corrected the gamma domination shape to include $p=d/2$ from the radial likelihood tilt. Earlier development outputs using the smaller shape are invalid and excluded.
