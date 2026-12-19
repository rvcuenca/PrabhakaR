# Continuous ordinary shape boxes

The C++ header `box_ordinary.h` encloses the radial loss and stationary weight on a rectangular shape cell. It uses the same mean-one chart as the native fixed-shape computation. Its input bounds are exact binary64 endpoints. No finite sampling of shape or radius enters the proof.

## A positive measure controlling parameter variation

For $T=S/m$, $b=\alpha a+\delta$ and $m=a\Gamma(b)/\Gamma(b+\alpha)$, set
\[
 L_\theta(s)=\log \mathbb E T^s=
 \log\Gamma(a+s)-\log\Gamma(a)+\log\Gamma(b)
 -\log\Gamma(b+\alpha s)-s\log m .
\]
On $\Re s>-a$ the logarithms are the analytic branches real on the real axis. The following representation holds.
\[
 L_\theta(s)=\int_0^\infty [e^{-sv}-1+s(1-e^{-v})]\nu_\theta(v)\,dv,
 \quad \nu_\theta(v)=\frac{e^{-av}}v
 \left(\frac1{1-e^{-v}}-\frac{e^{-\delta v/\alpha}}{1-e^{-v/\alpha}}\right).
\]
Indeed both second derivatives agree by the positive-half-plane identity
$\psi'(z)=\sum_{j=0}^\infty (z+j)^{-2}=\int_0^\infty t e^{-zt}/(1-e^{-t})\,dt$,
and both sides vanish at 0 and 1. The density is nonnegative for $a,\delta>0$ and $0<\alpha\le1$. It decreases with $a$, increases with $\delta$, and decreases with $\alpha$. In particular the minimizing and maximizing corners are
\[
 \theta_-=(a_U,\delta_L,\alpha_U),\quad
 \theta_+=(a_L,\delta_U,\alpha_L).
\]
These are extrema of the density. The ordering of $L$ reverses on $0<s<1$.

For a center $c$ and arbitrary $\theta$ in the cell, interpolate $L_\lambda=(1-\lambda)L_c+\lambda L_\theta$, $0\le\lambda\le1$. This is the log moment function of some positive $T_\lambda$. To see this directly, assign a Poisson random measure of intensity $\nu_\lambda(v)\,dv$ with the corresponding convex combination of the two densities. For jumps above a cutoff $\varepsilon$, take the sum of $-v$ plus the deterministic drift $\int_\varepsilon^\infty (1-e^{-v})\nu_\lambda(v)\,dv$. The compensated sum converges in mean square since $\int v^2\nu_\lambda(v)\,dv<\infty$, and the remaining drift converges since $1-e^{-v}-v=O(v^2)$ at zero. The limiting random variable is $\log T_\lambda$. Exponential moments converge for $\Re s>-a_L$ by choosing a slightly larger multiple of the real exponent in the same strip, giving uniform integrability.

Taylor's identity
\[
 y^s-1-s(y-1)=s(s-1)\int_y^1(t-y)t^{s-2}\,dt
\]
gives $L_\theta(s)-L_c(s)=s(s-1)\int_0^1t^s D(dt)$, where
\[
 D(dt)=t^{-2}\int_0^\infty(t-e^{-v})_+[\nu_\theta(v)-\nu_c(v)]\,dv\,dt.
\]
The positive measure $D_*$ using $\nu_+-\nu_-$ dominates $|D|$. For any real $q>-a_L$, $q\ne0,1$,
\[
 B(q)=\int t^qD_*(dt)=
 \frac{|L_+(q)-L_-(q)|}{|q(q-1)|},\qquad
 F_*(q)=\max\{e^{L_+(q)},e^{L_-(q)}\}\ge\mathbb E T_\lambda^q.
\]
At $q=1$ use $B(1)\le B(1/2)$ and $F_*(1)=1$.

## Avoiding interval cancellation

Write $r=p+j$, $p=d/2$, $j=0,1$, $f(x)=x^r e^{-ux}$, $Q=x^2\partial_x^2$. Then
\[
 \frac{d}{d\lambda}\mathbb E f(T_\lambda)
 =\int \mathbb E[Qf(tT_\lambda)]D(dt),
 \quad Qf(x)=x^re^{-ux}[(r-ux)^2-r].
\]
For $u>0$ invert $e^{-ux}$ on the Mellin line $\Re s=q<r$, obtaining
$\int\Gamma(r-s)u^{s-r}e^{L_\lambda(s)}ds/(2\pi i)$.
Differentiation multiplies by $L_\theta(s)-L_c(s)$. Absolute interchange follows from $F_*(q)B(q)$ and integrability of $|\Gamma(r-s)s(s-1)|$. Applying $Q$ to $x^s$ gives the stated identity. At $u=0$ it follows by differentiating the moment of order $r$ directly.

Thus each $g_j(u)=\mathbb E f(T)$ differs from its center value by at most
\[
 F_*(q)B(q)u^{q-r}C_r(r-q),\quad
 C_r(\gamma)=\sup_{z\ge0}z^\gamma e^{-z}|(r-z)^2-r|,
 \qquad -a_L<q\le r.
\]
At $u=0$ take only $q=r$ and interpret $0^0=1$. The code takes the best among $q=r,-a_L/2,-3a_L/4$ and, when $r>1$, $q=1/2$. Each supremum is bounded on consecutive quarter-unit intervals by multiplying the maximum of the power-exponential factor at the clamped mode $\gamma$ by the maximum absolute quadratic at the two endpoints and the vertex if present. The final half-line starts at $z\ge \max\{r+\sqrt r,\gamma+2\}$, where the quadratic is between $0$ and $z^2$ and $z^{\gamma+2}e^{-z}$ decreases.

The center calculation calls the existing fixed-law kernel, with odd/even Taylor brackets through $u=40$. Above 40, its shifted Mellin formula can also evaluate the entire box directly because all coefficients and the absolute contour remainder enclose the parameters pointwise. A failed or nonpositive central denominator cannot support a ratio. The independent coarse envelope is always available for the supported chart,
\[
 \frac{k_L}{u+k_L}\le W(u)\le\frac{k_L}{a_L},\qquad
 -\max L_\pm(p)+k_L\log(1+u/k_L)\le h(u)\le
 -\min L_\pm(p)+u k_L/a_L,\qquad k_L=p+a_L.
\]
Here $W=g_1/g_0$, $h=-\log g_0$. These inequalities follow from the inverse-moment-ratio argument in the uniform stationary-weight proof and integration of $h'=W$. In particular $uW(u)>\eta$ for all $u\ge U$ whenever $0<\eta<k_L$ and $U>k_L\eta/(k_L-\eta)$. The kernel intersects its intervals with the coarse envelope and rejects a nonpositive exported weight lower endpoint. The enclosing geometry routine may refuse when the intervals are too wide.

## Independent scalar tests

Run `python audit_ordinary.py PATH_TO_PACKAGE_SRC --bits 384 --seed 67898765 --out audit.csv` with C++17, FLINT, MPFR, GMP and Python FLINT available. The harness compiles the delivered C++ header and checks simultaneous containment of independent high-precision forward sums for both $W$ and $h$ at corners and seeded interior points. It exercises a full prototype box, a singleton, dimensions 1, 2, 5 and 64, the $q=1$ case, zero radius, and radii on both sides of the contour switch. These sampled checks supplement the continuous proof. Both routes use FLINT arithmetic.
