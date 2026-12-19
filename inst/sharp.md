# Ordinary profile interpolation at shared shapes

This note proves the bounds in `sharp.py`. All radial statements are uniform in finite radius, including zero. No frequency or radius sampling enters the lower bound. The original positive-integral construction, including its probabilistic derivation, appears in the Stage IV shared interpolation proof in `qa/theory/proof.md`.

## Shared shape at free geometry

Write $p=d/2$, $r=\delta/\alpha$, $A=a+r$, $t=1-\alpha$ and $x=1/t$. The raw precision $S$ has Mellin moments
$$
 M(s)=\frac{\Gamma(a+s)\Gamma(\alpha A)}{\Gamma(a)\Gamma(\alpha(A+s))}.
$$
Multiplying $S$ and the scatter by the same positive scalar does not change the data law. Define $J$ to be the infimum of total negative log-likelihood over arbitrary location and positive-definite scatter. For any one shape coordinate with endpoints $l,h$, a pure second derivative ceiling $H$ on each row loss at fixed geometry gives
$$
 J(q)\ge(1-\lambda)J(l)+\lambda J(h)
 -\tfrac12 nH\lambda(1-\lambda)(h-l)^2,
 \qquad\lambda=(q-l)/(h-l).
$$
Subtract $Hq^2/2$ from each row loss, use concavity, then sum with the same interpolation weights on every row before taking the infimum. For a constant axis the charge is zero. Since the inequality now concerns the profile, repeat it on each remaining axis. Each step may choose a separate scale convention whose map is onto the same free geometry set. The resulting lower bound is the minimum verified floor among all vertices less the three charges returned by `cost` or `cost_tangent`. The third charge takes the better of two profile arguments when $r\ge1$, one using $x$ and one using $\alpha$. They have the same endpoints but different chord fractions. The formulas with a minimum over vertices are valid for either. Missing vertex floors cannot be dropped.

All code inputs are exact rationals, including the exact binary value of a float. Real transcendental enclosures use FLINT balls. Weakening a lower bound by an upper endpoint must also use directed arithmetic. The implementation covers $a,r>0$, $64/63\le x\le64$. Its rectangular envelopes may extend outside a requested physical domain, provided the larger envelope is covered by the vertex proofs.

## Normalization and tangent bounds

As in the Stage IV positive integral, use independent beta and inverse stable factors, the latter tilted by its $A$th power. At fixed $x$ the log integrand is affine in each of $a,r$. The row negative log-likelihood in either varying coordinate $q$ thus has second derivative bounded above by
$$
 f''(q;m,\alpha)
 =\psi_1(q)-\alpha^2\psi_1(\alpha(q+m))
 =\sum_{j\ge0}\{(q+j)^{-2}-(q+m+j/\alpha)^{-2}\},
$$
where $m$ denotes the other coordinate, $f=\log\Gamma(q)-\log\Gamma(\alpha(q+m))$, and $\psi_1$ is trigamma. Nonnegative summands decrease in $q$ and $\alpha$ and increase in $m$. Use $m_{\max},\alpha_{\min}$ throughout, then evaluate the maximum curvature at $q_{\min}$. An optional, often sharper calculation subtracts this entire extremal $f$ from the row loss. Concavity shows that the interpolation loss is bounded by the chord gap of $f$. Subtracting its supporting tangent at any $z>0$ bounds the gap by the maximum of the two endpoint residuals. The code takes $z$ near the logarithmic mean of the endpoints. Both this bound and the curvature bound are valid separately.

## A transported angular variable for the third coordinate

Write $h(z)=\log[\sin(\pi z)/(\pi z)]$, $H=h(z)-\alpha h(\alpha z)-t h(tz)$, $\Phi=xH$ and let $D$ be any real constant. In the positive integral let $B$ denote the beta factor and $y$ the log of the scaled, tilted stable factor. With $\ell=xy-\Phi-D(x-1)$ and $E=\exp\ell$ the negative log radial term is $C-\log\int\exp(P)$, where
$$
 C=\log\Gamma(a)+\log\Gamma(r)-\log\Gamma(\alpha A)
 -\log(x-1)+A(\alpha\log\alpha+t\log t+D\alpha),
$$
$$
 P=(a-1+p)\log B+(r-1)\log(1-B)+(A+p)y-uB e^y+\ell-E+\log J_z.
$$
The angular change to $z$ from $\rho>0$ has Jacobian $J_z$. The raw scaling $\alpha^\alpha t^t\exp(D\alpha)$ is independent of this choice of angular variable. Thus angular changes may be local. A single $D$ is used over the whole interpolation interval in each trial.

At a fixed $\alpha$ choose $b=\max(\alpha,t)$ and sign $\sigma=1$ if $b=\alpha$, otherwise $-1$. Extend this choice smoothly in a neighborhood, with $db/d\alpha=\sigma$ even at the midpoint. Write $\tau=1-b$. Use
$$
 m=\tau^{-1}\exp(\kappa b),\qquad z=m\rho/(1+m\rho),
 \qquad J_z=m/(1+m\rho)^2.
$$
Any fixed local $\kappa$ is admissible. The code chooses one for each strip, near the value that cancels the endpoint derivative. The following quantities suffice,
$$
 R=x\Phi_x-\Phi=\sigma H_b,\qquad
 G=x^2\Phi_{xx}=tH_{bb},\qquad K=-x^2(\log J_z)_{xx}.
$$
All derivatives are at fixed $\rho$. In fact
$$
 -x^2P_{xx}=K+(1-E)G+E(\log E-R-D)^2.
$$
Conditionally on the beta and angular variables under the row integral, $E$ has a unit-rate gamma law of shape $1+(A+p)t$ with an additional decreasing tilt. It is stochastically dominated by a unit-rate gamma variable of shape $Q=1+(A_{\max}+p)t_{\max}$, by covariance with increasing functions and gamma additivity. In particular its mean lies in $[0,Q]$. To bound the square term, the part with $\log E\ge c$ is increasing and the other part is at most $4\exp(c-2)$. An expectation bound is
$$
 V(c)=Q\{[\psi(1+Q)-c]^2+\psi_1(1+Q)\}+4e^{c-2}.
$$
Convexity allows both endpoints of the enclosure for $R+D$. The normalization satisfies
$$
 x^2 C_{xx}=-(At)^2\psi_1(\alpha A)+\alpha^{-2}
 +At[2\psi(\alpha A)+1/\alpha-2\log(\alpha/t)-2D]
 \le \tfrac12(1+\alpha^{-2})+At[1+2\log(At)-2D].
$$
Here $\psi_1(z)\ge 1/z+1/(2z^2)$ follows by trapezoidal integration of $(z+u)^{-2}$ on unit intervals. Integrating the inequality to infinity gives $\psi(z)\le\log z-1/(2z)$, using $\psi(z)-\log z\to0$. The final term is convex in $At$. The log-integral second derivative contains a nonnegative variance. Dropping its negative from the loss, an upper bound for $x^2$ times row curvature is the sum of these normalization and square bounds, the upper endpoint of $K$, and an upper bound on $\max\{0,G,(1-Q)G\}$. Truncate at zero and divide by $x_{\min}^2$. The same local domination as in the Stage IV integral applies. On compact parameter neighborhoods $R,G,K$ are bounded, $H$ is bounded above, and the derivatives introduce only polynomials of logarithms, $E$ and $y$. The beta powers remain integrable, $J_z=O((1+\rho)^{-2})$, and $\exp[(A+p)y+\ell-E]$ controls both tails in $y$.

### Checking the angle formulas

Set $w=bz$, $v=\tau z$, $f(z)=h(z)-\log(1-z)$. The nonsingular evaluation uses
$$
 H=f(z)-b f(w)-\tau f(v)-b\log(1+\tau m\rho)-\tau\log(1+b m\rho).
$$
With $Z=z(1-z)$ and $B_* = 1+\tau\kappa$, the first and second derivatives scaled by $\tau,\tau^2$ are
$$
 z_1=Z B_*,\quad z_2=Z[1+(1-2z)B_*^2],\quad
 w_1=\tau z+b z_1,\quad w_2=2\tau z_1+b z_2,
 \quad v_1=\tau(z_1-z),\quad v_2=\tau(z_2-2z_1).
$$
Then
$$
 K=2\sigma(t/\tau)B_*(1-2z)-(t/\tau)^2[1-2z-2Z B_*^2].
$$
Differentiating the split expression for $H$ gives the code in `_bin`. For example, replace $(f'(z)-f'(w))/\tau$ by $z[f''([w,z])]$ and $(f''(z)-f''(w))/\tau$ by $z[-2,2]$. Indeed the product for sine gives $f(z)=\log(1+z)+\sum_{j\ge2}\log(1-z^2/j^2)$. Its second and fourth derivatives are negative and $f'''(0)=2$. Symmetry about $1/2$ gives $f'''(1)=-2$ and determines all required extrema of $f,f',f''$. Evaluations cover full closed bins, including both endpoints. Strips subdivide $[1-2^{-j},1-2^{-j-1}]$ into 16 pieces, $j=1,\ldots,6$, and include their reflections. No interpolation across sampled angular nodes is used.

## A second bound when the beta factor has second parameter at least one

Use a different scale, $T=S\exp[\alpha\psi(\alpha A)]$. Its log Mellin transform has a constant linear coefficient $\psi(a)$ in $s$ at fixed $a$. For $q=r$ or $q=\alpha$, the first two derivatives of this log moment are integrals of $e^{-sv}-1+sv$ against the corresponding derivatives of
$$
 \nu(v)=\frac{1}{v}\left\{\frac{e^{-av}}{1-e^{-v}}
                   -\frac{e^{-Av}}{1-e^{-v/\alpha}}\right\}.
$$
This follows by two $s$ derivatives using the trigamma integral and matching value and slope at zero. The first derivatives are
$$
 w_r=\frac{e^{-Av}}{1-e^{-v/\alpha}},
 \qquad
 w_\alpha=-\frac{e^{-Av}}{4\alpha^2\sinh^2(v/(2\alpha))}.
$$
Let $B_q,P_q$ bound their absolute integrals and those of their own $q$ derivatives with weight $v^2e^{av}$. The following bounds use pointwise parameters. The code takes the adverse endpoints.
$$
 B_r\le 2/r^3+\alpha/r^2,\quad P_r\le6/r^4+2\alpha/r^3,
 \qquad B_\alpha\le1/r,\quad P_\alpha\le\min(\pi^2/3,1/(3\alpha^3r^3)).
$$
Indeed $1/(1-e^{-z})\le 1+1/z$, $\partial_r w_r=-v w_r$, and $\sinh z\ge z$ for $z\ge0$. With $z=v/\alpha$ the log derivative of $|w_\alpha|$ equals $(z\coth(z/2)-2)/\alpha$ between zero and $z^2/(6\alpha)$, by the partial fractions of coth or direct hyperbolic power series. This gives the rational bound. Replacing $e^{-rv}$ by one in the positive integral gives $\pi^2/3$ by differentiation of $\int v^2 e^{Av}|w_\alpha|\,dv=2\alpha\sum_{j\ge1}1/j^2$ with $A$ fixed.

Write $g(u)=\mathbb E T^p e^{-uT}$ and $D=-T\partial_T$. Applied to $T^s$ the compensated shift $e^{vD}-1-vD$ multiplies it by $e^{-sv}-1+sv$. Taylor's identity expresses this operator as $\int_0^v(v-y)e^{yD}D^2\,dy$. Thus $g_q$ is the corresponding one-shift integral against $w_q$, and $g_{qq}$ the one-shift integral against $\partial_q w_q$ plus the two-shift integral against $w_q\otimes w_q$. One justification is Mellin inversion of the exponential on a line $0<\Re s<p$. The moments there are bounded by their positive real counterpart, the multipliers grow at most quadratically each by the integral identity, and $\Gamma(p-s)$ has exponential vertical decay. At $u=0$ apply the moment formula directly.

Under the posterior proportional to $T^p e^{-uT}$, write $Y=uT$ and $k=a+p$. At $u>0$, conditioning on the stable factor shows that $Y$ follows a gamma law of shape $k$ with a decreasing tilt. Indeed $Y$ conditionally has density proportional to $y^{k-1}e^{-y}(1-y/c)^{r-1}$ on $0<y<c$ for some $c>0$, and $r\ge1$. Mixtures preserve this order. In particular $\mathbb E Y\le k$, $\mathbb E Y^2\le (k+1)\mathbb E Y$ by size bias, and
$$
 J(v)=e^{-pv}g(ue^{-v})/g(u)\le e^{av}
$$
by integrating the log derivative $\mathbb E_{ue^{-v}} Y-p$. At zero the assertions are immediate. On the radial integrand the multipliers for $D^2,D^4$ are
$$
 P_2(Y)=(Y-p)^2-Y,\qquad
 P_4(Y)=Y^4-(4p+6)Y^3+(6p^2+12p+7)Y^2
 -(4p^3+6p^2+4p+1)Y+p^4.
$$
The preceding moment inequalities and $P_2\ge-p-1/4$ give $|\mathbb E P_2|\le M=\max(p^2,a^2,p+1/4)$. The function `_neg4` obtains $P_4\ge-N$ on $[0,4p+6]$ by an exact Taylor expansion of a polynomial on rational intervals of width $1/16$, discarding the nonnegative fourth order term. Beyond $4p+6$ both pairs of leading monomials are nonnegative. The two-shift coefficient is nonnegative since each $w_q$ has constant sign. Using $J$ for the scale shifts gives
$$
 |g_q|/g\le M B_q/2,\quad
 g_{qq}/g\ge -M P_q/2-N B_q^2/4,\qquad
 (-\log g)_{qq}\le (M^2+N)B_q^2/4+M P_q/2.
$$
These are ceilings for the $r$ and $\alpha$ chords, respectively. Charges already include $n$ and the squared width in the coordinate used by their own inequality.

## Generated bands and the native formula

For the native kernel, the table covers $1/8\le\alpha\le31/32$ with 96 closed strips. Each row lists the alpha endpoints, lower and upper bounds for each of $R,G$, and an upper bound for $K$. Header generation at 192 bits checks the directed conversion to binary64. The separate script `verify_bands.py` verifies coverage, regenerates the analytic strip enclosures, and checks the normalized derivatives directly by differentiating the original log-sine expression and the Jacobian on a seeded sample. The analytic calculation provides the full-interval argument. Four altered tables must be rejected.

The native kernel uses a single trial $D=\psi(1+Q)-(R_{\min}+R_{\max})/2+1/2$. Replacing $Q\psi_1(1+Q)$ by 1 is valid since $\sum_{j\ge1}(Q+j)^{-2}\le\int_0^\infty(Q+t)^{-2}dt=1/Q$. The factor $(x_{\max}-x_{\min})/x_{\min}$ equals $(\alpha_{\max}-\alpha_{\min})/(1-\alpha_{\max})$. Only the $x$-axis bound is used by this native angle calculation. The independent alternatives for large $r$ are not prerequisites.

## A closed path across the entire alpha range

The supplemental program `slice.py` fixes $a=1/2$, $r=1/4$ and covers $\alpha\in[1/8,31/32]$. This gives $\delta=\alpha/4$, including its lower endpoint $1/32$. This is a one-dimensional path in shapes, with arbitrary location and scatter. The program loads only the original data matrix for optimization. An observation permutation changes with the seed. All shape coordinates are rational. The local cache is discarded between matrices. Vertex bounds come from the common native vertex solver. A missing endpoint, an uncovered subinterval or an unsuccessful solve is an error.

For endpoint floors $L_0,L_1$ and maximum quadratic charge $c$, the minimum over the chord parameter of
$$
 (1-\lambda)L_0+\lambda L_1-4c\lambda(1-\lambda)
$$
is
$$
 \min(L_0,L_1)-\frac{[4c-|L_1-L_0|]_+^2}{16c}.
$$
At $c=0$ use the endpoint minimum. The program computes this expression exactly for the binary64 vertex floors and dyadic upper cost. It bisects the weakest interval in $x$ until the certified gap is at most $1/100$, the configured vertex budget is exhausted, or a narrow-width safeguard is reached. The latter two stops cannot qualify an open result. Stored intervals cover the complete path in exact rational arithmetic. Artificially dropping each required vertex in turn, and dropping the final interval, must break coverage. The one-sided price comparison is evaluated over the same terminal leaves using the order-12 tilt charge at the left vertex. The leaves were selected by the quadratic search. This comparison does not estimate the cost of running a separate optimally partitioned one-sided algorithm.

For the best tested vertex, the script solves once more and checks equality of the returned tuple. It obtains the exact midpoint of each returned weight pair, then independently computes the weighted center, positive-definite scatter and all radii by rational arithmetic. The feasible total price is enclosed with the separate Python radial routines at 896 bits. These use the forward Taylor bracket and the shifted Mellin bound of the Stage IV radial proof. In the low-alpha case the script switches to the shifted Mellin formula above radius 6. Its absolute remainder is valid at every positive radius, and the computation must prove positivity. An earlier attempt relying on the default central series out to radius 40 could not prove positivity at one or more radii on B/student5. That attempt failed. The changed switch preserves the mathematical target and all original observations.

The best tested vertex need not be an exact optimizer. Independent repricing verifies the upper witness, while the lower bounds rely on the shared native vertex proof. The path result alone implies no bound on the other free shape coordinates.

## Diagnostic scope

The script `check.py` checks angular identities by automatic differentiation, exercises full shape envelopes and malformed inputs, and compares derivative ceilings with finite forward series at seeded small radii. Those finite-series comparisons are diagnostics only. Their truncation threshold does not certify a derivative. The analytic inequalities above justify continuous coverage. Independent implementations can share the FLINT arithmetic library.
