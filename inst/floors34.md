# Uniform shape bounds before geometry refinement

Let $D=d+1$, $p=d/2$, $z_i=(x_i^\top,1)^\top$, and
$u_i=(x_i-\mu)^\top\Omega^{-1}(x_i-\mu)/2$. Normalize the precision
to mean one. Assume a bounded sample under the rank criterion of 9033.
No strict inequalities, differentiable optimizer, or attainment are needed.

## A concave profile with certified supports

Write $k=A+p$, $e_A(u)=p+k\log((A+u)/k)$. Define
$$
 H(A)=\inf_{\mu,\Omega\succ0}\left[
 np\log(2\pi)+\tfrac n2\log\det\Omega+\sum_i e_A(u_i)\right].
$$
With $x=(A+u)/k$, the derivatives of $e_A$ in $A$ are
$\log x+1/x-1\ge0$ and $-(p-u)^2/[k(A+u)^2]\le0$.
An infimum of concave functions is concave, so $H$ is nondecreasing
and concave. A lower chord from any pair of certified lower endpoints
bounds the entire interval between them.

At $A=1/2$ the envelope is exactly the one used in 9033.
The code takes the 9033 lower bound before the non-Gaussian gain
$n/970326$. For clarity, the same bounds apply directly to $H(1/2)$.
Indeed, $e_{1/2}$ equals the Student radial loss at $a=1/2$ minus a
constant $C(1/2)$ defined below. Subtracting a constant leaves the
clipping argument unchanged at equality. The 9033 allowance has
already been subtracted when the critical clipped estimate is used.
For strict data, $e_{1/2}(u)\le u$ and its tangent weights lie in
$(0,D]$. Thus the strict determinant cutoff for dual values no greater
than the Gaussian fit also applies to this envelope.

For $A>1/2$, the exact identity
$$
 e_A(u)=\min_{w>0}\{wu+A(w-1)-k\log w\}
$$
follows at $w=k/(A+u)$. Put $M(w)=n^{-1}\sum_i w_i z_i z_i^\top$
and $\bar w=n^{-1}\sum_i w_i$. The weighted Gaussian fit minimizes
the geometry for each fixed $w$, with scatter determinant
$\det M(w)/\bar w$. Consequently
$$
 H(A)=np(1+\log(2\pi))+
 \inf_{w>0}\left[\tfrac n2\log\det M(w)-\tfrac n2\log\bar w+
 \sum_i\{A(w_i-1)-k\log w_i\}\right].
$$
At any positive anchor $v$, convexity of the log determinant in
$\log w$ by Cauchy–Binet, together with $-\log\bar w\ge1-\bar w$,
gives the bound
$$
 H(A)\ge np(1+\log(2\pi))+\tfrac n2\log\det M(v)
 -\sum_i r_i\log v_i+\sum_i\{x_i^*-s-x_i^*\log(x_i^*/s)\},
$$
where $r_i=v_i z_i^\top M(v)^{-1}z_i/2$, $x_i^*=k-r_i$ and
$s=A-1/2$. The scalar term is the infimum of
$-x_i^*\log w_i+s(w_i-1)$ at $w_i=x_i^*/s$.
An anchor is used only if every $x_i^*$ is certified strictly positive.
A rejected anchor inherits the preceding valid lower bound by monotonicity.
The code uses basis coordinates and restores the squared basis determinant.
Floating iterations only select $v$. All lower-bound arithmetic is done
with Arb from exact rational coordinates and represented positive anchors.

## Student and linked families

For Student at $a$, write
$$
 C(a)=-p+(a+p)\log(a+p)-a\log a+\log\Gamma(a)-\log\Gamma(a+p).
$$
Its profile is $H(a)+nC(a)$. The function $C$ is convex, since
$\psi'(a)-\psi'(a+p)>1/a-1/(a+p)$ by integrating the trigamma kernel
and using $t/(1-e^{-t})>1$ for $t>0$.

For linked let $v=ac$, $m=a+v$, $k=a+p$, $y=m/(m+u)$. The exact
radial loss minus $e_a(u)$ is
$$
 C(a)+a\log(a/m)-k\log(1-vy/m)-\log(1-v+vky/a).
$$
For $0<v<1$ its derivative in $y$ has the sign of $(k+1)y-(a+1)$.
The exact uniform radial increment is therefore
$$
 D(a,v)=C(a)+p\log(1+v/a)-(k+1)\log(1+vp/[a(k+1)]).
$$
This formula gives $D(a,0)=C(a)$ and $D(a,1)=C(a+1)$. Furthermore
$$
 -\partial_v D(a,v)=\frac{pv(a+1)}{(a+v)[a(a+p+1)+vp]}\ge0.
$$
For fixed $v\in[0,1]$ this expression is convex in $a>0$. The ratio
$(a+1)/(a+v)=1+(1-v)/(a+v)$ and the reciprocal of the quadratic
are nonnegative, nonincreasing and convex. The latter factors into
reciprocals of two linear terms with nonnegative shifts because
$(p+1)^2\ge4vp$. Their product has the same properties. Integrating
from $v$ to 1 proves convexity of $D(\cdot,v)$.
For any upper grid point $V\ge v$, the profile is at least
$H(a)+nD(a,V)$. On each $a$ interval, add a midpoint supporting
tangent of the convex increment to the lower chord of $H$. The
resulting affine function is minimized at an endpoint. Student is
the special case $V=0$.

## Beta and ordinary families

For $a\in[A,B]$, $0<h\le\delta/\alpha$ and $\alpha=1$ in the beta
family, the mean-one precision contains an independent
$Z\sim\operatorname{Beta}(B,h)$ factor. To see this, first separate
$\operatorname{Beta}(a,\delta/\alpha)$ by the Mellin representation.
This factor contains an independent $\operatorname{Beta}(a,h)$ by
beta multiplication. Its log Mellin kernel
$e^{-at}(1-e^{-ht})/(1-e^{-t})$ dominates the corresponding kernel
at $B$, which gives the required factor by the compensated Poisson
construction proved in inst/PRUNE.md. The same reference proves the
uniform density comparison
$$
 J\ge H(A)+nD_Z,\qquad
 D_Z=\max(0,\min(C(B),p\log\mu(v)+\log M(v)-v\mu(v)-\log\mathbb E Z^p)),
$$
where $M(v)=\mathbb E e^{vZ}$, $\mu=M'/M$ and
$v=p(B+h+p)/(B+p)$. The implementation sums the positive Kummer
series for $M$ and $M'$ simultaneously. If $t_j$ is the $j$th term
of $M$, the matching term of $M'$ is $t_j(B+j)/(B+h+j)$. Beyond
$j$, all ratios of consecutive $M$ terms are bounded above by
$$
 q=\frac{v}{B+h+j}\max\{1,(B+j)/(j+1)\}.
$$
When $q<1$, $t_jq/(1-q)$ bounds both omitted tails and is added as
an outward error. Failure to establish a finite gain reverts to zero.

All shape limits and grid lookups use exact rationals. The minimum
floor over the intersected slabs is valid for the whole node, regardless
of its location and scatter. The table is finite and uses ordinary
serializable data. Remaining geometry refinement is still necessary
when these sufficient comparisons do not close the gap.

## Optional shape restriction

Only shape slabs whose lower endpoint is strictly above the verified
feasible upper price $U$ are excluded. Keep the interval from the
first surviving lower edge to the final surviving upper edge, intersected
with the current $a$ interval. If none survives, discard the whole box.
All ties are retained. Any gap between surviving slabs is also retained.

Within the surviving slabs, the linked bound evaluated at an upper
cut $V$ holds for every $v\le V$. If all those lower endpoints exceed
$U$, retaining $v\ge V$ is safe. For beta or ordinary a factor certified
at $h$ applies whenever $\delta/\alpha\ge h$. If every surviving slab
is thereby excluded, retain $\delta\le h\alpha_{\max}$ and, for ordinary,
$\alpha\ge\delta_{\min}/h$. The inequalities define a rectangular
superset of every still-viable shape. All intersections are rational.
The updated box inherits its parent lower endpoint. No radius or
geometric parameter is used to make a shape exclusion.
