# Bounds on a physical ordinary or beta rectangle

Take $p=d/2$ and a closed box with
$a\in[a_0,a_1]$, $\delta\in[l,h]$ and $\alpha\in[L,H]$.
An ordinary box has $0<L\le H<1$. A beta box has $L=H=1$.
At each shape let $S$ denote raw precision,
$$
 M(s)=E S^s=\frac{\Gamma(a+s)\Gamma(b)}
 {\Gamma(a)\Gamma(b+\alpha s)},\qquad b=\alpha a+\delta,\quad s>-a.
$$
The profiled loss is the infimum over all locations and positive
definite scatter matrices of
$$
 np\log(2\pi)+\frac n2\log\det V-\sum_i\log g(u_i),\quad
 g(u)=E[T^p e^{-uT}],\qquad
 u_i=\tfrac12(x_i-\mu)^\top V^{-1}(x_i-\mu).
$$
Here $T$ can be any deterministic positive multiple of $S$ chosen
separately at each shape. Multiplying precision and scatter by the
same scalar leaves the objective unchanged. Each argument below holds
at one common geometry in its own scaling. Only bounds on the profiled
value are combined across scalings.

## A one-corner comparison using the density at the origin

Let $S^{[p]}$ have the law tilted by $S^p/M(p)$ and set
$$
 k=a+p,\quad y=b+\alpha p,\quad
 m=M(p+1)/M(p)=k\Gamma(y)/\Gamma(y+\alpha),\quad
 X=S^{[p]}/m.
$$
Use $T=S/m$. Then $EX=1$ and
$$
 g(u)=e^{-O}E[e^{-uX}],\quad
 O=\log E[X^{-p}]=p\log m-\log M(p).
$$
In particular $O=-\log g(0)$ in this scaling. This is the function
computed by `origin` in physical36.h.

Up to a linear term in $s$, the log Mellin transform of $X$ has kernel
$$
 K(v)=e^{-kv}\left[
 \frac1{1-e^{-v}}-\frac{e^{-\delta v/\alpha}}{1-e^{-v/\alpha}}\right],
 \quad
 \log E X^s=c s+\int_0^\infty
 (e^{-sv}-1+sv)K(v)\,\frac{dv}{v}.
$$
Differentiate twice and use the trigamma series as in PRUNE.md.
The constant $c$ is fixed by the unit mean. The bracket is nonnegative
because $\delta>0$ and $0<\alpha\le1$. Thus $K$ decreases with $a$,
increases with $\delta$ and decreases with $\alpha$ since
$\sum_{j\ge0} e^{-(\delta+j)v/\alpha}$ increases with $\alpha$.

Write $+$ for the maximum-kernel corner $(a_0,h,L)$ and $-$ for the
minimum-kernel corner $(a_1,l,H)$. For every point of the box,
$K_-\le K\le K_+$. Each nonnegative kernel difference defines an
independent multiplier of mean one. Indeed, its compensated negative
jumps have finite second moment since the difference is $O(1/v)$ at
zero and decays exponentially at infinity. The construction in PRUNE.md
gives a positive multiplier, with its scale fixed by its mean.
The log Mellin transforms agree after multiplication since their linear
terms are fixed by the same normalization. Equivalently the characteristic
functions of the logs agree. Consequently $X_+$ is distributed as $X$
times one such independent multiplier, and $X$ as $X_-$ times another.
Conditional Jensen for the convex functions $x\mapsto e^{-ux}$ and
$x\mapsto x^{-p}$ yields
$$
 E e^{-uX}\le E e^{-uX_+},\qquad O_-\le O\le O_+ .
$$
The negative moments are finite since $k>p$. Therefore the profiled
total loss on the box is at least
$$
 L_+-n(O_+-O_-),
$$
where $L_+$ is any verified floor for the maximum-kernel corner.
The same argument applies on an edge or face by making the other
coordinates degenerate. With zero-based order $4i_a+2i_\delta+i_\alpha$,
the maximum-kernel corners are the low-$\alpha$ end on each alpha edge,
$4i_a+2$ at fixed $a$, and $2$ on the full box. The calculation rounds
the nonnegative charge upward. It uses the actual corner floor each
time, independently of any other interpolation.

## Two representations for physical log-coordinate curvature

Fix $a$ and let $x=\log\delta$ or $x=\log\alpha$ with the other
coordinate fixed. At the beta face $\alpha=1$ only the first coordinate
is needed. Consider
$$
 M_{i,e}(s)=\frac{\Gamma(m+s)\Gamma(b+i)}
 {\Gamma(m)\Gamma(b+i+\alpha s)},\qquad m=a+e.
$$
The original law has $(i,e)=(0,0)$. Gamma recurrence gives the exact
mixture
$$
 M(s)=(1-w)M_{1,0}(s)+wM_{1,1}(s),\qquad
 w=\frac{\alpha a}{\alpha a+\delta}.
$$
Each component is admissible since $\delta+i-\alpha e>0$.
Use the scale multiplier $\exp[\alpha\psi(b+i)]$ for each representation.
Both mixture components have **the same scale**. The components of the
mixture can therefore be evaluated at the same scaled geometry. Below
$g$ denotes a single scaled component until they are recombined.

Set $D=-p-u\partial_u$, $z_j=(\delta+j)/\alpha$, $q_j=a+z_j$,
$j\ge i$. For $x=\log\delta$ put $\lambda_j=\delta/\alpha$,
$\sigma=1$. For $x=\log\alpha$ put $\lambda_j=z_j$, $\sigma=-1$.
Then $q_j'=\sigma\lambda_j$ and $\lambda_j'=\sigma\lambda_j$.
The log Mellin moment after scaling equals the numerator log gamma
difference plus
$$
 \sum_{j\ge i}\big[\log(1+s/q_j)-s/q_j\big].
$$
This follows by differentiating in $s$ and using the digamma series.
Differentiating in $x$ gives
$\sigma\sum_{j\ge i}\lambda_j s^2/[q_j^2(q_j+s)]$.
With
$$
 R_j=\int_0^\infty e^{-q_jv} e^{vD}\,dv,\qquad
 B=\sum_{j\ge i}\frac{\lambda_j}{q_j^2}R_j,
 \qquad e^{vD}g(u)=e^{-pv}g(ue^{-v}),
$$
this gives
$$
 g_x=\sigma BD^2g,\qquad
 g_{xx}=B^2 D^4g+\sigma B'D^2g.
$$
The vertical Mellin argument of inverse36.md applies. On its integration
line $\lvert q_j+s\rvert\ge q_j$ and $0<\lambda_j\le q_j$, giving
summable $O(j^{-2})$ bounds times a fixed polynomial in $s$ for the
multipliers and derivatives. The exponential decay on that line persists
at $\alpha=1$. At $u=0$ one uses the moment itself.

## Uniform operator estimates

At a fixed shape the scaled component contains a multiplicatively
independent $\operatorname{Beta}(m,t)$ factor with
$t=q_i-m=(\delta+i)/\alpha-e>0$. This follows from the factorization
in ordinary-integral.md or PRUNE.md applied to the component. At
$\alpha=1$ the unscaled component is itself this beta law.
No derivative of this factorization is required.

Let $k_m=m+p$, $F=l+i-eH$, $t_0=F/H$ and $c=\min(1,t_0)$.
Under the radial likelihood tilt write $Y=uT$. Conditioning on the
remaining factor, the beta variable is tilted from
$\operatorname{Beta}(k_m,t)$ by $e^{-zB_*}$ for a fixed $z\ge0$,
with $Y=zB_*$. Expanding $e^{z(1-B_*)}$ gives positive terms
$P_j=(t)_j z^j/[j!(k_m+t)_j]$. The coefficients of the numerator for
$E Y$ relative to these terms are $k_m j/(t+j-1)$ for $j\ge1$ and
zero for $j=0$. They are at most $k_m/c$. Size bias increases $k_m$
by one, hence $E Y^2\le (k_m+1)E Y/c$. It follows that
$$
 |D^2 g|\le M_2 g,\quad
 M_2=\max\{p+1/4,\ p^2+(k_m/c)((k_m+1)/c-2p-1)_+\}.
$$
When $t_0\ge1$ the second entry reduces to $\max(p^2,m^2)$.
Use $D^4g\ge-Ng$ with the pointwise quartic constant in ordinary-angle.md.
If $t_0\ge1$ its stronger decreasing-tilt constant at $m$ is available.

To compare $R_j g$ with $g$, apply the positive shift to the beta
factor. The density relative to the original beta law at $x_0\in(0,1)$
is, with $y_0=1-x_0$,
$$
 y_0\int_0^1(1-w)^{t-1}(1-y_0 w)^{(j-i)/\alpha}\,dw .
$$
This is the change of variables in alpha31.md with $q_i=m+t$.
For $t_0\ge1$, the decreasing-tilt estimate of ordinary-angle.md gives
$R_jg/g\le1/(q_j-m)$, hence $z_jR_jg/g\le(l+i)/F$.
Otherwise replace the exponent by $n_0=j-i$ to obtain an upper bound.
Expand $(1-y_0+y_0(1-w))^{n_0}$ and integrate. The Bernstein
coefficients of degree $n_0+1$ are zero at index zero and
$k/[(n_0+1)(t+k-1)]$ at index $k\ge1$. They are bounded by
$1/[(n_0+1)\min(t,1)]$. If $t<1$, this yields
$z_jR_jg/g\le\max(\delta+i,1)/(\delta+i-e\alpha)$.
If $t\ge1$ the decreasing-tilt argument still applies at that shape.
Thus in both cases a valid bound on $z_jR_j g/g$ when $t_0<1$ is
$\max(l+i,1)/F$. Both ratios are nonincreasing in $\delta$.

Let $V_0$ be the indicated bound on $z_jR_jg/g$, multiplied by
$h/(h+i)$ for the $\log\delta$ coordinate and by one for
$\log\alpha$. This bounds $\lambda_jR_jg/g$. Positivity gives
$$
 Bg\le B_0 g,\qquad B_0=V_0 H^2\psi_1(l+i+Ha),
$$
since $\sum q_j^{-2}$ increases with $\alpha$ and decreases with
$\delta$. Moreover
$|\partial_x(\lambda_j/q_j^2)|\le\lambda_j/q_j^2$ and
$R_j'=-\sigma\lambda_j R_j^2$. Positivity and the same uniform
estimate twice therefore give $|B'D^2g|\le M_2(1+V_0)B_0g$.
The absolute changes of order used here follow from the positive shift
bounds. Absolute fourth-order radial moments also admit a finite
uniform envelope by repeating the size-bias argument through order four.
The component curvature ceiling is
$$
 (-\log g)_{xx}\le (M_2^2+N)B_0^2+M_2(1+V_0)B_0 .
$$

For the mixture, minus the log of a positive sum has second derivative
equal to an average of the component negative-log second derivatives
minus a nonnegative variance of scores. Both negative-log weights
contribute $w(1-w)$ in either coordinate. Add its maximum over
$[La/(La+h),Ha/(Ha+l)]$ to the larger of the two component ceilings.
The smaller of this result and the plain ceiling is usable after
profiling. Each scale independently gives the chord inequality for
the same endpoint infima.

## Remaining coordinates and assembly

The straight $a$ chord uses axis31.md at $a_0$, $L$ and $r=h/L$.
Indeed $r\le h/L$ throughout. Equivalently, with $b_0=La_0+h$,
the row ceiling is
$$
 \psi_1(a_0)-\psi_1(a_0+p)
 -L^2[\psi_1(b_0)-\psi_1(b_0+Lp)] .
$$
A second $\delta$ chord is linear in $\delta$, using the $r$ ceiling
in axis31.md at $r_0=l/H$, $\alpha=L$, divided by $L^2$.
When $l\ge H$, use inverse36.md also at fixed $\alpha$ with
$R=l/\alpha$ and $S=h/\alpha$. Its terms $1/(\alpha R)$ equal $1/l$,
and $1/R\le H/l$. The maximum reciprocal width
$$
 \frac{\alpha(h-l)}{(a\alpha+l)(a\alpha+h)}
$$
occurs at $\sqrt{lh}/a$ clipped to $[L,H]$, by differentiation.
Although the reciprocal fraction can depend on $\alpha$, the
minimum of the lower chord is uniform. For beta and $h\le1$ the
logarithmic beta chord in betavertex34.md supplies an additional
candidate. At $\alpha=1$ the fixed-alpha arguments remain valid
directly by the beta law or by taking limits from below at common
geometry before profiling. No derivative across the beta face is used.

For a verified row ceiling $H_0$ and coordinate width $w_0$ the
unit-fraction lower chord between endpoint floors $U_0,U_1$ is
$$
 (1-z)U_0+zU_1-\tfrac12 n H_0 w_0^2 z(1-z),\quad 0\le z\le1.
$$
A supporting tangent bounds the minimum as in betavertex34.md.
Its optimal minimum is nonincreasing in the nonnegative coefficient,
so one can choose the smallest verified coefficient before minimizing,
even for distinct coordinate systems. The implementation minimizes
first over each alpha edge, then over delta, then over $a$, retaining
the stronger origin comparisons. It uses the same endpoint floors
for competing chords along any one side. The quoted costs and axis
choices schedule work only.

## Pricing and refusal

The direct interface takes exact physical coordinates as rationals
and passes enclosing balls to the vertex computation in vertex.md.
Only strictly dispersed data and certified lower bounds on the
**normalized** stationary weights from pin34.md enter this calculation.
The upper endpoint prices the exact midpoint of the final weight
intervals at an admissible shape. The midpoint is returned only if
represented exactly, so no rounded model is substituted. The geometry
and regression guards of vertex.md, contract.md and fast.md apply.

The contour argument of vertex.md extends to $\alpha=1$.
For every finite real $t$ on a shifted line with real part $r>0$,
$|2\arg(r+it)|<\pi$. Although its supremum is $\pi$, the explicit
projection bound for $Q$ there still holds, with cosine
$r/\sqrt{r^2+t^2}$. For analytic continuation near any fixed
nonnegative radius, the unscaled denominator $(r+it)^2+u$ is
separated from zero and the principal cut on compact $t$ intervals.
For large $|t|$ its imaginary part grows as $2rt$ and its modulus
grows quadratically, uniformly on a sufficiently small complex
neighborhood of that radius. Gaussian decay gives domination.
Thus the same strip errors and segment remainders hold at the
endpoint. Numerical refusal supplies no new permission to prune.
