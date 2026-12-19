# One-sided transport between ordinary profiles

Denote $p=d/2$, $r=\delta/\alpha$, $A=a+r$, $x=1/(1-\alpha)$.
Fix $a>0$ and $r\ge0$, with $0\le \alpha_L\le\alpha_H<1$.
Use mean-one precisions. At $\alpha=0$ take the linked precision,
a scale multiple of the mixture of unit-rate gamma laws of shapes
$a,a+1$ with weights $r/A,a/A$. Its Mellin law is the continuous limit
at fixed $r$. A lower endpoint imported from an optimization over linked
shapes must cover this specific mixture. In particular a restriction on
$ac$ must include $a/A$.

## Independent multiplier and a simultaneous price comparison

With $T_L$ and $T_H$ the two laws, $T_L\overset d=T_H Z$ for an
independent mean-one multiplier. Its log Mellin transform is
$$
 k(s)=F(s)-F(0)-s[F(1)-F(0)],\qquad
 F(s)=\log\Gamma(1+\alpha_H(A+s))-\log\Gamma(1+\alpha_L(A+s)).
$$
The formula follows by quotient of the two mean-one Mellin transforms
using the gamma recurrence. To establish existence write $w=1-e^{-v}$,
$$
 \nu(dv)=\frac{e^{-Av}}v
 \left[\frac1{e^{v/\alpha_H}-1}-\frac1{e^{v/\alpha_L}-1}\right]dv,
 \quad k(s)=\int_0^\infty(e^{-sv}-1+s w)\nu(dv).
$$
The fraction is zero for $\alpha=0$. Both sides have equal second
derivatives by the trigamma integral or positive geometric series, and
vanish at 0 and 1. The measure is nonnegative and integrates $v^2$.
On $[\epsilon,1/\epsilon]$ use a Poisson measure $N$ of intensity
$\nu$ and set $Z_\epsilon=\exp(-\int v\,dN+\int w\,d\nu)$.
As $\epsilon$ decreases the compensated log converges in mean square.
All positive moments converge by a higher-moment bound. This proves
the claimed multiplier representation by uniqueness of the Mellin
transform on an open interval.

For a positive measurable function $q(v)\le 1$ with
$1-q(v)=O(v^2)$ at the origin, use the tilted Poisson law $Q$ of intensity
$q\nu$ on the truncated interval. Its mean of $Z_\epsilon$ is
$c_\epsilon=\exp\int w(1-q)\,d\nu$. For $z\ge0$ Jensen gives
$$
 \log E\left[(Z_\epsilon/c_\epsilon)^p
      e^{-z(Z_\epsilon/c_\epsilon-1)}\right]
 \ge E_Q\left[p\log(Z_\epsilon/c_\epsilon)+\log(dP/dQ)\right]
 =-\int[1-q+q(\log q+p(v-w))]\,d\nu .
$$
Here $\log(dP/dQ)=-\int\log q\,dN-\int(1-q)\,d\nu$ and the term
in $z$ has zero mean. The inequality is used for continuous positive
$q$ below. Choosing $q_*=e^{-p(v-w)}$ minimizes the integrand.
The resulting price $C_*=\int(1-q_*)\,d\nu$ is finite.
Pass to the limit using uniform integrability and $c=\lim c_\epsilon$.
With $z=uT_H$, multiply by $T_H^p e^{-uT_H}$ and average. Thus
$c^{-p}g_L(u/c)\ge e^{-C_*}g_H(u)$ simultaneously for every $u\ge0$,
where $g(u)=E[T^p e^{-uT}]$. The same scaling $V\mapsto cV$
of scatter works for all observations. Taking the infimum over
all locations and SPD scatters yields $J_H\ge J_L-n C_*$.
This bound permits different optimizing geometries.
It is one-sided. Reversing the two endpoints is invalid in general.
The optimization is over this choice of tilt in the Jensen proof,
with no claim of a best possible transfer.

Since $1-e^{-t}\le t$, this also improves the simpler charge
$p\{D(\alpha_H,A)-D(\alpha_L,A)\}$ where
$D(t,A)=\log\Gamma(t(A+1))-\log\Gamma(tA)-t\psi(tA)$ with the
limit $1/A-\log(1+1/A)$ at zero. Indeed this latter charge equals
$-pk'(0)=p\int(v-w)\,d\nu$.

## Rigorous finite arithmetic

Use $q_m=e^{-pv}\sum_{i=0}^m(pw)^i/i!$ for an integer $m\ge1$.
Then $0<q_m\le q_*\le1$, $1-q_m=O(v^2)$ at zero and
$\log q_m+p(v-w)\le0$. Either the preceding proof with $q_m$, or
the pointwise ordering of the charges, gives the valid upper bound
$$
 C_m=\int(1-q_m)\,d\nu
 =F(0)-\sum_{j=0}^m b_j F(p+j),\qquad
 b_j=\frac{(-p)^j}{j!}\sum_{i=0}^{m-j}\frac{p^i}{i!}.
$$
Indeed $q_m=\sum b_j e^{-(p+j)v}$, $\sum b_j=1$ and
$\sum b_j(p+j)=0$, from the expansion through first order at zero.
These cancellations justify the finite sum even when $\nu$ has infinite
mass. The bounds decrease to $C_*$ by dominated convergence.
For fixed $p$ the charge increases as the alpha interval widens and
decreases as $A$ increases, directly from the nonnegative integrand.
Consequently the cost evaluated at $A=a_{\min}+r_{\min}$ and at both
extreme alphas applies uniformly over the chart box, with $a,r$ held
fixed during the comparison for each point.

The routine in optimal.py returns the upper endpoint of $nC_m$
using exact rational coefficients and FLINT real balls. Its cache
depends on the precision. An upper charge may exceed the exact optimum,
and must be **subtracted** from a proved lower bound.

## Independent probes

The script test_transfer.py expands the integral by finite differences
of the original Mellin transforms. It also uses high-precision quadrature
on the jump density as a numerical cross-check. At $r=1$ and
$\alpha_H=1/2$, the raw precision is distributed as $2\sqrt{G}$ with
$G\sim\operatorname{Gamma}(a/2,1)$ by gamma duplication. This gives a
direct Tricomi $U$ comparison with the linked density, including large
radii. A separate signed Taylor test for arbitrary shape pairs is
restricted to small radii and uses bracketing by consecutive partial
sums of the exponential. Because $c_m$ is calculated with $q_m$, the
corresponding log scale is
$$
 \log c_m=k(p+1)-k(p)
 -\sum_{i=1}^m\frac{p^i}{i!}\sum_{j=0}^{i+1}(-1)^j
 \binom{i+1}j k(p+j).
$$
For the nonnegative integrands of order at least two the drift cancels.
Finite probes supplement the proof and use much of the same arithmetic.

## Ordered boxes and a Student reference

For the same coefficients define $H_\alpha(B)$ by applying the linear
functional $f\mapsto f(0)-\sum b_j f(p+j)$ to
$f(s)=\log\Gamma(\alpha(B+s))$, with $-\log(B+s)$ at $\alpha=0$.
For $\alpha>0$ use gamma recurrence to evaluate this as the contribution
from $\log\Gamma(1+\alpha(B+s))$ plus that from $-\log(B+s)$.
For each shape let $\Phi(a,r,\alpha)=H_1(a)-H_\alpha(a+r)$.
Indeed $\Phi$ equals the charge obtained by integrating $1-q_m$ against
$$
 \frac{e^{-av}}{v}
 \left\{\frac1{1-e^{-v}}-
        \frac{e^{-rv}}{1-e^{-v/\alpha}}\right\} dv.
$$
This measure is nonnegative, decreasing in $a$ and $\alpha$ and
increasing in $r$. Thus its differences from the corner
$(a_l,r_h,\alpha_l)$ to every point in the box are positive measures.
With a validated floor at that corner, a lower bound over the whole box is
$$
 L_{\rm corner}-n[\Phi(a_l,r_h,\alpha_l)-\Phi(a_h,r_l,\alpha_h)].
$$
The function corner implements this option. The Student law at the
same $a$ corresponds to omitting the second fraction. Its excess charge
is $H_\alpha(a+r)$, hence a Student floor covering the whole $a$
interval can also be transferred by subtracting
$nH_{\alpha_h}(a_l+r_l)$. The function student returns this charge.
