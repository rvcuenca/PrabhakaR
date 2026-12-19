# A determinant reduction for exactly d+2 distinct observations

This optional bound works at a fixed shape in any finite family, including
on a critical sample. It uses a full-rank design with $m=d+2$ distinct
sites and positive integer multiplicities $b_i$ summing to $n$. The
implementation limits the test to searches with $n\le16$. All
numerical refusals leave the previous bounds in force.

## The weight domain and normalization

Let $p=d/2$, $D=d+1$, $k=a+p$, and let $T$ be mean-one precision.
Write
$$
 h(u)=-\log E[T^p e^{-uT}],\qquad H=h'(0),\qquad
 \phi(w)=\sup_{u\ge0}\{h(u)-wu\}.
$$
As in UNIFORM.md, $1\le H\le D$. For the Student and linked families
use $v=0$ and $v=ac$, respectively. The formula for $H$ is
$$
 H=\frac{k+vk/(a+vp)}{a+v}.
$$
For beta and ordinary write $\alpha=1$ on the beta face,
$B=\alpha a+\delta$ and $x=B+\alpha p$. Then
$$
 H=\frac{k}{a}\frac{\Gamma(x)\Gamma(B+\alpha)}
                         {\Gamma(x+\alpha)\Gamma(B)}.
$$
Both identities divide the $(p+1)$-moment by the $p$-moment of $T$.

The dual in completion32.md has the same infimum as the unrestricted
physical loss. It follows by writing $h(u)=\inf_w[wu+\phi(w)]$ and
minimizing the weighted Gaussian geometry. Use the weight cutoff
$\lambda$ and allowance $E$ from completion33.md. Its clipped dual
minimum exceeds the unrestricted infimum by at most $E$, including on
critical data. The minimum on the positive closed cube exists. At a
minimizing weighted geometry its weights may be chosen as
$w_i=\max(\lambda,h'(u_i))$ by the joint minimization in completion34.md.
This choice preserves the minimum and therefore the minimizing geometry.
Thus equal observations can use one common weight and $w_i\le H$, since
$\lambda\le1\le H$.

For strict samples $E=0$ and an unrestricted stationary minimizer exists
at every fixed shape. For these samples a successful pin34.md bound can
replace $\lambda$ by the minimum of the certified individual bounds for
that stationary solution. This spectral certificate applies to every
fixed shape. In a seeded search the reduction recomputes that certificate
directly from the data, declining on failure. It never imports a
seed-specific pin or an augmented seed cutoff. For critical samples the original cutoff and allowance suffice.
Write $w_*$ for the applicable weight floor. The relevant vector of
$y_i=H/w_i$ belongs to $[1,Y]^m$ with $Y\ge D/w_*$. The conversion
to a binary64 upper endpoint is outward. The calculation declines when
the cap is too large.

## Determinant identity

Let $z_i=(x_i^\top,1)^\top$ at the distinct sites and let $Z_{-i}$
contain all columns except $i$. Put
$$
 c_i=\frac{\det(Z_{-i})^2/b_i}
            {\sum_j \det(Z_{-j})^2/b_j},\qquad
 R=\sum_i c_i y_i,\qquad t=\frac1n\sum_i b_i/y_i.
$$
The denominator is positive by full rank, and $1\le R\le Y$.
For the one site outside the stored augmented basis, its omitted minor
is the basis determinant. Replacing a basis column by the extra site
multiplies that determinant, up to sign, by the corresponding coordinate
of the extra site. This gives the masses exactly in rational arithmetic.

For the weighted scatter $C_w$ with divisor $n$ and ordinary scatter
$S=C_{\mathbf 1}$, block elimination gives
$$
 \det C_w=\frac{\det(n^{-1}\sum_i b_i w_i z_i z_i^\top)}
                 {n^{-1}\sum_i b_i w_i}.
$$
Expand the numerator by Cauchy–Binet. Each basis uses every site except
one and contributes $\det(Z_{-i})^2\prod_{j\ne i}b_j w_j/n^D$. Hence
$$
 \frac{\det C_w}{\det S}=H^d\frac{R}{t\prod_i y_i}.
$$
Let $G$ be the optimum Gaussian total NLL and $N=n/2$. The clipped
dual value at the relevant weight vector minus $G$ equals
$$
 \sum_i\{b_i[p\log H+\phi(H/y_i)]-N\log y_i\}
       +N\log R-N\log t.                                      \tag{1}
$$
The probes in the routine use **mean-one** radii $u$. Each term
$p\log H+\phi(H/y)$ is bounded below by
$p\log H+h(u)-Hu/y$. Both the determinant scale and the probe scale
therefore include $H$ exactly once.

## Scalar minimizations

Cover $[1,Y]$ by consecutive closed bins $[l,r]$ for $R$. On each bin
replace $N\log R$ by its lower secant $A+B R$, $B\ge0$. For any fixed
$\beta>0$ use the support
$$
 -N\log t\ge N(1+\log\beta)-N\beta t.
$$
After substitution, each site contributes an independent function of
$y$. Dropping the constraint on $R$ now enlarges the search set. For
any nonnegative probe $u$ the site function is bounded below by
$$
 b_i[p\log H+h(u)]-
 \frac{b_i(Hu+\beta/2)}{y}-N\log y+B c_i y.                     \tag{2}
$$
The first two terms are concave in $y>0$ and the last is affine.
On a separate interval $[v,w]$ for $y$, the convex term $-N\log y$
lies above its secant less $N(w-v)^2/(8v^2)$ by Taylor's theorem.
Thus the smaller of the two endpoint values of (2), minus this
correction, bounds the entire interval from below.

Probe crossings merely propose a partition. One common probe is used
throughout each interval, including both endpoints. For a shared knot
take the smaller probe value from the two adjacent intervals and the
larger of their corrections. The minimum over these relaxed knot values
bounds the full site minimum from below. Taking the sum of the site
minima, adding $A+N(1+\log\beta)$ and maximizing over the tried
$\beta$ gives a valid lower bound in that $R$ bin. Take the minimum
over all $R$ bins. With $m$ sites, $K$ knots, $J$ bins and $P$ choices
of $\beta$, the scalar comparisons take $O(mKJP)$ work and
$O(m+K+J)$ additional storage. This replaces a Cartesian product of
weight subdivisions in this test. A refusal or insufficient price can
still require exhaustive subdivision.

## Arithmetic

Student and linked probes use their gamma formulas. Beta probes use
the Kummer function in Arb. Ordinary probes use the validated 9036
radial kernel of vertex.md at the supplied physical shape and
represented nonnegative radii, with a directed lower endpoint. The
mesh generation and choice of supports need no accurate solution of
an inverse equation. The represented knots must increase and cover
the entire interval. The secants, losses, logarithms, errors and
reciprocals at those actual knots are constructed with Arb. Nonnegative
slopes and masses, intercepts, log terms and probe contributions enter
the scalar loops rounded down. Reciprocals multiplied by a negative
coefficient enter rounded up. Supports use the actual positive
binary64 $\beta$.

For completeness, the final scalar loops use IEEE binary64 round to
nearest, gradual underflow and the ordinary package arithmetic guards.
Here is an absolute error budget for the finite comparisons. Each
directed log or probe term and each additive constant has magnitude
below $10^4$, $b_i\le16$, $m\le10$, $0\le B\le8$, $0\le c_i\le1$,
$1\le \beta\le10$, the upward reciprocal is at most 2, and
$1\le y\le10^{30}$. The base of a site score before adding $B c_i y$
has magnitude below $1.71\cdot10^5$. The knot $y=1$ ensures that a
term $B c_i y>10^6$ cannot minimize, even with rounding. Products
pertain to nonnegative factors. The two product roundings change
their exact value $x$ by at most $3\cdot 2^{-53}x+10^{-290}$, with
the additive term covering underflow magnified by $10^{30}$.
For every potentially minimizing score the sum of absolute magnitudes
in its expression is below $1.2\cdot10^6$. With fewer than ten
arithmetic operations the absolute rounding error is below $2\cdot10^{-9}$.
The additional sum of at most ten scores and two constants uses
absolute magnitudes totaling less than $2\cdot10^6$, contributing
less than $4\cdot10^{-9}$. Minima and maxima are nonexpansive in
the largest input error. The subtraction of $10^{-6}$ in Arb more
than covers these errors. Nonfinite or out-of-range inputs decline.
The implementation requires the same floating-point assumptions as
the existing accelerated vertex kernel.

## Interpolation, including critical samples

At **each** vertex add the lower Gaussian endpoint to the resulting
margin and subtract the full allowance $E$. This is already a bound
on the true, unrestricted fixed-shape infimum, including at equality.
No interpolation of clipped stationary points or their weight domain
is required. Student and linked use the fixed-geometry chord of
joint35.md with the trace option disabled. The physical chords and
transport of physical36.md apply to beta and ordinary. The comparisons
in strong36.md hold at every radius. The fixed-geometry arguments of
axis31.md, inverse36.md, latent36.md and the beta log chord require no
attainment.

The remaining log-delta chord in latent-log36.md uses a scatter trace.
Here is its extension to critical samples. Use the same compact shape
interval, fixed $a,\alpha$, and scaled geometry $(\mu,V)$ as in that
note. Suppose the claimed lower chord fails strictly at some interior
$q=-\log\delta$. Increase its total curvature ceiling by some $\rho>0$
small enough that the violation persists at a finite feasible geometry.
Subtract this enlarged quadratic lower curve from the objective and add
$$
 \eta\sqrt{1+\lVert\mu\rVert^2+\lVert\log V\rVert_F^2},
$$
where $\log V$ is the symmetric matrix logarithm. A sufficiently small
$\eta>0$ preserves negativity at that witness. Endpoint differences
are nonnegative by the unrestricted endpoint floors. The bounded
rank criterion supplies a common finite lower bound for the objective
over all shapes and geometries. The penalty is coercive in
$(\mu,\log V)$, so a negative minimum exists at an interior $q$.
The change $V\mapsto e^s V$ adds $sI$ to $\log V$, so the derivative
of the penalty in $s$ has magnitude at most $\eta\sqrt d$. Stationarity
in $s$ gives
$$
 \left|\sum_i u_i E_i[S]-np\right|\le\eta\sqrt d.
$$
In latent-log36.md the trace is used only in the upper bound for the
sum of $u_i E_i[S_{qq}]$, with $S_{qq}/S\le b^2\alpha^2/4\le1/4$.
The total curvature ceiling therefore increases by at most
$\eta\sqrt d/4$. The penalty is independent of $q$ at fixed scaled
geometry. Choose $\eta\sqrt d/4<\rho$. The second derivative of the
penalized difference at the interior minimum is then strictly
negative, a contradiction. This proves the same chord on critical
samples without asserting that the physical infimum is attained.

## Feasible trial and fallback

At a univariate site of multiplicity $n/2$, a small-scale Student
trial uses $a=1/2$, $t=2^{-48}$ times the smallest positive squared
distance from the site, and weights $2t/(t+r_i)$ for squared distances
$r_i$. They are exact positive fractions. The weighted mean and
scatter are feasible. The implementation reprices that actual geometry
using the 9033 grouped kernel. Only a successful improvement may replace
the incumbent. No limiting or singular geometry becomes a witness.

The determinant test is an optional lower-bound step before the first
geometry split and below shape depth 32. It neither removes a child on
numerical failure nor modifies critical allowances, fallback geometry
depth bounds or the finite-termination argument. Its scheduling limits
are computational choices. It supplies no guarantee of closure within
a designated event count.
