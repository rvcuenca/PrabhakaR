# Ordinary profile in the reciprocal coordinate

For fixed shape $a$, let $R\le r=\delta/\alpha\le S$ with $R\ge 1$,
and $l\le\alpha\le h$. The following bound applies to the full closed
rectangle, even when some corners used to obtain a lower bound lie outside
the physical constraints on $\delta$. Those corners supply no incumbent.
All geometries are unrestricted. Define $A=a+r$, $p=d/2$, $k=a+p$ and
$x=1/A$. Use the scaled precision $T$ with moments
$$
 E T^s=\exp(s\alpha\psi(\alpha A))
 \frac{\Gamma(a+s)\Gamma(\alpha A)}{\Gamma(a)\Gamma(\alpha(A+s))}.
$$
This scaling of the raw precision is absorbed by the same positive
scalar multiplying scatter. For each shape the map is a bijection.
Let $g(u)=E[T^p\exp(-uT)]$, $J=-\log g$ and $D=-p-u\partial_u$.
In this note derivatives hold $u$ fixed in the scaled representation.

## Compensated derivative

Writing $q_j=A+j/\alpha$, digamma differences give
$$
 \partial_r\log E T^s=\sum_{j\ge0}\frac{s^2}{q_j^2(q_j+s)}.
$$
The sign is positive for $s>0$. Put $f(v)=v/(1-e^{-v/\alpha})$.
For $v\ge0$, the operator $e^{vD}$ acts by $g(u)\mapsto e^{-pv}g(ue^{-v})$.
Define the positive operator
$$
 B=\int_0^\infty v e^{-Av} f(v)
        \int_0^1(1-z)e^{vzD}\,dz\,dv .
$$
Putting $D=-s$ in $B D^2$ gives the series above, by expanding the
geometric denominator and integrating the exact second-order
remainder $e^{-vs}-1+vs$. The derivatives are therefore
$$
 g_r=BD^2g,\qquad g_{rr}= B^2D^4g+B_rD^2g.
$$
Indeed, for $u>0$ invert $e^{-uT}$ on a vertical Mellin line with
real part $p/2$. The exponent on $T$ then has real part $p/2$.
The gamma factor of the exponential and the gamma ratio above give
exponential decay on that line, uniformly in a neighborhood of the
parameters. The series multiplier and its derivative grow at most
quadratically in the vertical argument by $|q_j+s|\ge q_j$.
The shift factors have modulus at most one there, and all displayed
integrals converge absolutely. At $u=0$ the same computation uses the
moment with $s=p$ directly.

The change of coordinate removes the largest term of the derivative
of $B$. Specifically
$$
 J_{xx}=A^4\left[
   (BD^2g/g)^2-B^2D^4g/g+(-B_r-2B/A)D^2g/g\right].
$$
In the last term integrate the derivative of $v^2e^{-Av}$ by parts to get
$$
 (-B_r-2B/A)D^2g =
 \frac1A\int_0^\infty v^2 e^{-Av}
 \int_0^1 (1-z)e^{vzD}
        [ f'(v)D^2g+zf(v)D^3g] \,dz\,dv .
$$
The endpoint terms vanish since $f(0)=\alpha$ and $f(v)\le\alpha+v$.
Exponential decay also follows from the real bounds below.

## Uniform radial estimates

The beta factor of the precision is $\operatorname{Beta}(a,r)$
with $r\ge1$. Under the likelihood tilt define $Y=uT$. For every
polynomial $Q$ nonnegative on the nonnegative half-line,
$$
 E_u[(k-Y)Q(Y)+YQ'(Y)]\ge0 .
$$
Condition on the remaining positive multiplier and integrate against
a gamma density times a decreasing weight, as in ordinary-angle.md.
This includes $r=1$ and $u=0$.
Let $P_0=1$ and $P_{i+1}(y)=(y-p)P_i(y)-yP'_i(y)$, so
$D^ig/g=E_uP_i(Y)$. Write $C=p+1/4$, $U=\max(p^2,a^2)$ and
$M=\max(C,U)$. From $Q=1,y$ and $P_2=(y-p-1/2)^2-C$,
$$
 Dg/g\le a,\qquad -C\le D^2g/g\le U,\qquad D^4g/g\ge-N .
$$
Here $N$ is the quartic constant from ordinary-angle.md at $m=a$,
with its pointwise bound for larger $a$. The first inequality implies
$e^{vzD}g\le e^{avz}g$.

For a bound $D^3g/g\le K$, use $Q=P_2+C$ to obtain
$K_0=aU+Ck$. Additionally, the polynomial
$P_3+(k-y)(y-q)^2+2y(y-q)$ majorizes $P_3$ in expectation. It equals
$$
 -T_q y^2+b_q y+kq^2-p^3,\qquad
 T_q=3p+1-k-2q,\quad b_q=3p^2+3p+1-q^2-2(k+1)q .
$$
When $T_q>0$, use the smaller of the current bound and
$kq^2-p^3+(b_q)_+^2/(4T_q)$ if the latter is verified positive.
The choices $q=p,p-1/8,p-1/4,p+1/8$ are fixed. None is required
for validity of the original $K_0$.

## Integrating the shift

For $v\ge0$,
$$
 0\le f(v)\le\min(\alpha+v,\alpha+v/2+v^2/(12\alpha)),
 \qquad
 0\le f'(v)\le\min(1,1/2+v/(6\alpha)).
$$
The linear and constant bounds follow by $e^w\ge1+w$ for real $w$.
For the other two, use the partial fraction expansion in axis31.md,
$$
 f(v)=\alpha+v/2+2\alpha\sum_{j\ge1}
            \frac{v^2}{v^2+4\pi^2\alpha^2 j^2}.
$$
Bound the terms or their derivatives using $\sum j^{-2}=\pi^2/6$.
The series and its derivative converge uniformly on compact intervals.

For clarity write
$$
 I_i=\int_0^\infty\!\int_0^1 v^i(1-z)e^{-(A-az)v}\,dz\,dv,
 \quad I_i^*=\int_0^\infty\!\int_0^1 v^i z(1-z)e^{-(A-az)v}\,dz\,dv .
$$
Integrating $v$ first and changing to $y=rz/(A-az)$ gives
$$
 I_2=\frac1{r A^2},\quad I_3^*=\frac1{r^2 A^2},\quad
 I_3=I_2(1/r+2/A),\quad I_1\le A I_2/2,\quad I_2^*\le A I_3^*/3 .
$$
The last two inequalities use $A-az\le A$ in the integrated form.
For $Z=1+a/R$ define
$$
 b=\frac{h Z}{2}+\frac1R\min\left(1,\frac12+\frac1{4lR}\right),
 \qquad L=\min\left(Z,\frac{Z}2+\frac{Z+2}{6lR}\right).
$$
Thus $A^2 Bg/g\le b$ by the two bounds on $f$,
using $A/r\le Z$ and $A^2 I_3\le3/R^2$.
Positivity gives $|A^2BD^2g/g|\le M b$ and
$A^4B^2D^4g/g\ge -N b^2$.
In the integration by parts formula the term involving $f'$ is
bounded above, after multiplication by $A^4/g$, by
$U A^3\min(I_2,I_2/2+I_3/(6l))\le U L$.
The remaining term is bounded by
$K A^3(h I_2^*+I_3^*)\le K Z(h Z/3+1/R)$.
Combining proves the uniform row bound
$$
 J_{xx}\le H=(M^2+N)b^2+U L+K Z(h Z/3+1/R).
$$

## From rows to the full rectangle

Use the same fraction of the reciprocal interval in all rows at one
common scaled geometry. Endpoint floors are valid at that geometry
because the change of scale preserves the free geometry domain.
Summing and applying the ordinary quadratic chord gives a maximum
total correction
$$
 c=\frac{nH}{8}\left(\frac{S-R}{(a+R)(a+S)}\right)^2 .
$$
The fraction-dependent correction is $4c t(1-t)$ for $0\le t\le1$.
As in interior31.md, minimize each chord in its own coordinate before
comparing floors. The minimized value is nonincreasing in $c$ for
fixed endpoints, so the smallest applicable charge suffices.
All arithmetic in inverse36.h uses Arb before conversion to an upper
binary64 endpoint. The inverse bound declines $R<1$.

For fixed $a,d$ and bounded $\alpha$, $H$ stays bounded as $R$ grows.
Thus the cost is $O(n(S-R)^2/R^4)$ for $S\ge R\ge1$. This compares
analytic rates for the extended ratio coordinate. The implemented
physical domain has a finite upper endpoint, and the bound concerns
interpolation cost alone. It does not ensure precise endpoint prices,
branch exclusion, or any uniform runtime.
