# Interpolation in the ordinary shape and ratio

For an observation with raw radius $u\ge0$, let $p=d/2$, $A=a+r$,
$k=a+p$ and
$$
 M_{a,r}(s)=E S^s=
 \frac{\Gamma(a+s)\Gamma(\alpha A)}
      {\Gamma(a)\Gamma(\alpha(A+s))},\qquad
 g_{a,r}(u)=E[S^p e^{-uS}].
$$
The scale is fixed throughout a chord. Multiplying the precision by
a shape-dependent constant can be absorbed by a bijection of the
unknown positive definite scatter before profiling. We take $a,r>0$
and $0<\alpha<1$. Write $J=-\log g$ for the shape-dependent part of
the row loss. All inequalities below hold at fixed raw geometry, so
each is valid before taking the infimum over geometries.

## A sharp radius-uniform upper bound in a

A key point is that the normalized Laplace transform
$G_x(u)=E[\exp(-uS_{x,r})]$ is log convex in $x>0$. Here $S_{x,r}$
is the positive law above with $a$ replaced by $x$. We give a direct
construction.

The consecutive moment ratio has the representation
$$
 F(x)=x\frac{\Gamma(\alpha(x+r))}{\Gamma(\alpha(x+r)+\alpha)}
     = x\int_0^\infty e^{-xt} b(t)\,dt,\qquad
 b(t)=\frac{e^{-rt}(1-e^{-t/\alpha})^{\alpha-1}}{\alpha\Gamma(\alpha)} .
$$
The second equality is the beta integral with variable $e^{-t/\alpha}$.
The kernel $b$ is decreasing, behaves as a constant times $t^{\alpha-1}$
at zero and decays exponentially at infinity. Thus integration by parts
gives
$$
 F(x)=\int_0^\infty(1-e^{-xt})\,[-b'(t)]\,dt .
$$
Restrict this measure to $[1/m,m]$, $m>1$, obtaining $F_m$ and finite
mass $\lambda_m>0$. Start at $y=0$. At each of a Poisson number of
steps of mean $u\lambda_m$, accept an independent jump from the
normalized restricted measure with probability $e^{-y}$. Add its size
to $y$ if accepted, leaving $y$ unchanged otherwise. Denote the
one-step expectation operator by $P_m$. For $e_x(y)=e^{-xy}$,
$$
 L_m e_x(y)=-F_m(x)e_{x+1}(y),\qquad L_m=\lambda_m(P_m-I).
$$
The operator is bounded on bounded functions. The Poisson mixture
therefore has expected $e_x$ equal to
$$
 [\exp(uL_m)e_x](0)
 =\sum_{j=0}^\infty\frac{(-u)^j}{j!}\prod_{i=0}^{j-1} F_m(x+i).
$$
For each $m$ this is log convex in $x$ by Hölder's inequality, since
the terminal distribution of $y$ does not depend on $x$. The products
are bounded by $\prod_{i<j} F(x+i)=M_{x,r}(j)$. The absolute majorant
series converges at every finite $u$, by the gamma ratio asymptotic
$F(x+j)=O((1+j)^{1-\alpha})$. It justifies passage to the limit in
the displayed series as well as expansion under the original
expectation. The limit is exactly $G_x(u)>0$. The log-convex
inequality passes to the limit.

Power tilting by $S^p$ changes the shape $a$ to $k$ and keeps $r$
fixed. This follows from the Mellin identity in a neighborhood of zero.
Hence
$$
 J(a,r,u)=-\log M_{a,r}(p)-\log G_{a+p}(u).
$$
The second term is concave in $a$. With $\psi_1$ the trigamma function
put $T_t(y)=t^2\psi_1(ty)$ and $D_t(y)=T_t(y)-T_t(y+p)$. We have
$$
 J_{aa}\le D_1(a)-D_\alpha(a+r).
$$
Equivalently, subtracting the explicit normalizer makes the loss
concave, which suffices without differentiating the transform. Equality
holds at $u=0$. This is the smallest uniform upper bound for this
fixed raw scale and the full range $u\ge0$.

## Ratio curvature

Use the independent beta and power-tilted stable representation in
ordinary-integral.md with scale one. For $B\sim{\rm Beta}(a,r)$ and
$T$ distributed as the $A$th tilt of $T_\alpha$, substitute $s=BT$,
$z=(1-B)T$. Denote the density of the untilted $T_\alpha$ by $f$.
The Jacobian from $(s,z)$ to $(B,T)$ is $1/(s+z)$. The two beta
powers and the power of $T$ leave an additional factor $s+z$.
Thus
$$
 g_{a,r}(u)=\frac{\alpha\Gamma(\alpha A)}{\Gamma(a)\Gamma(r)}
 \int_0^\infty s^{k-1}e^{-us}
    \int_0^\infty z^{r-1} (s+z) f(s+z)\,dz\,ds.
$$
The positive integral is log convex in $r$ by Hölder, so
$J_{rr}\le T_1(r)-T_\alpha(a+r)$ for all bands. This is the
ordinary-tree.md bound, now with a local alpha cutoff. Monotonicity
of $f$ alone does not imply monotonicity of $(s+z)f(s+z)$.

## Verified band bounds and costs

On a band $[a,b]\times[r,s]\times[l,h]$ the native code uses
$$
 H_a=D_1(a)-D_l(a+s).
$$
Indeed $T_t(y)=\sum_{j\ge0}(y+j/t)^{-2}$. The function
$z^{-2}-(z+p)^{-2}$ is positive, decreasing and convex. Term by term,
$D_t(y)$ increases with $t$ and decreases with $y$, and the difference
$D_1(x)-D_l(x+s)$ decreases with $x$. At either endpoint $q\in\{a,b\}$
use
$$
 H_r(q)=T_1(r)-T_l(r+q).
$$
The difference is decreasing in its argument $r$, term by term.
Negative ceilings
may safely be raised to zero.

For a coordinate of width $w$ and a uniform upper bound $H$, the cost
returned is an upper enclosure of $n\max(0,H)w^2/8$. At a common
fraction $\theta$ the correction to the chord is at most
$4\theta(1-\theta)$ times this cost. These arguments use the same
radius for each row at the endpoints and in the interior. Summing first
and using the infimum over common raw geometries, shapes and other
coordinates preserves the bound. No derivative of an optimizing
geometry is used.

## Trigamma enclosures

The implementation reduces to $x$ near or above four using
$\psi_1(x)=x^{-2}+\psi_1(x+1)$. At every positive $x$ it is valid to
enclose $\psi_1(x)$ between the two expansions
$$
 \frac1x+\frac1{2x^2}+\sum_{j=1}^m B_{2j} x^{-2j-1},
 \qquad m=5,6.
$$
Here the coefficients are $1/6,-1/30,1/42,-1/30,5/66,-691/2730$.
To see the enclosure, integrate the kernel
$t/(1-e^{-t})=1+t/2+2\sum_{k\ge1}t^2/(t^2+4\pi^2 k^2)$ against
$e^{-xt}dt$. The kernel identity follows by logarithmic
differentiation of the Euler product for $\sinh(t/2)/(t/2)$.
A finite geometric expansion of each positive fraction has a
remainder of the sign of its next term and bounded by that term.
The coefficients follow from the Taylor expansion at zero. Termwise
integration is justified by the summable finite powers and the
same bound on the remainder. The code encloses the union of both
truncations using Arb. The threshold four controls tightness only.
