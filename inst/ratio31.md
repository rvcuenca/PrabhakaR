# A supplementary log-r chord on bands with alpha at most one half

Use the raw scale and notation of axis31.md. Let $0<\alpha\le1/2$,
$k=a+p$, $A=a+r$ and $x=\log r$. For
$J=-\log E[S^p\exp(-uS)]$, all finite $u\ge0$, we prove
$$
 \frac{J_{xx}}{r}\le
 \frac12\left[\psi\!\left(1+\frac{k+r}2\right)-
               \psi\!\left(\frac{1+r}2\right)\right]
 +\alpha[\psi(1+\alpha(r-1))-\psi(\alpha A)]
 +r[\psi_1(1+r)-\alpha^2\psi_1(\alpha A)] .                    \tag{1}
$$
Here $\psi$ and $\psi_1$ denote digamma and trigamma. This is a bound
in the logarithmic coordinate only. The raw ratio curvature can still
be large near $r=0$.

## Positive components

Set $T_\beta=Z_\beta^{-\beta}$ for a unit positive stable variable,
with $T_1=1$. Its Mellin transform is
$\Gamma(1+t)/\Gamma(1+\beta t)$ for $t>-1$. For $t>0$ this follows
from the gamma integral and $E e^{-v Z_\beta}=e^{-v^\beta}$.
For $-1<t<0$ use
$$
 E Z_\beta^q=
 \frac{q}{\Gamma(1-q)}
 \int_0^\infty (1-e^{-v^\beta})v^{-1-q}\,dv
 =\frac{\Gamma(1-q/\beta)}{\Gamma(1-q)},\qquad q=-\beta t .
$$
By multiplication of Mellin transforms,
$T_\alpha\overset d=U T_{1/2}$ with independent factors,
$U=T_{2\alpha}^{1/2}$. The half-normal density
$f_0(v)=\pi^{-1/2}e^{-v^2/4}$ of $T_{1/2}$ follows by gamma
duplication. In particular $m(v)=-f_0'(v)=(v/2)f_0(v)>0$ is log
concave on $(0,\infty)$.

Use the two-variable integral in axis31.md with $s,z>0$. The full
factor $(s+z)f(s+z)$ must be retained, where
$f(v)=E[U^{-1} f_0(v/U)]$. Substitute $s=U t$ and $z=U w$. Express
$f_0(t+w)=\int_w^\infty m(t+y)\,dy$ and integrate
$w^{r-1}(t+w)$ exactly over $0<w<y$. Tonelli gives
$$
 g(u)=\frac{\alpha\Gamma(\alpha A)}{\Gamma(a)\Gamma(1+r)}
       [I_0(r)+c(r) I_1(r)],\qquad c(r)=\frac{r}{1+r},
$$
$$
 I_i(r)=E\!\left[U^{k+r}\int_0^\infty\int_0^\infty
 t^{k-i}y^{r+i}m(t+y)e^{-uUt}\,dy\,dt\right],\quad i=0,1 .
$$
For fixed parameters both integrals are positive and finite, also
after perturbing $r$ slightly on either side. Thus logarithmic
derivatives in $r$ through order two are justified by neighboring
powers, using positivity and $e^{-uUt}\le1$.

Write $E_i$ for expectation in the normalized $i$th integral. With
$Y=\log U+\log y$, differentiation gives
$$
 \frac{1}{r}\partial_x^2\log I_i= E_i Y+r\operatorname{Var}_i Y
 \ge E_iY,\qquad
 \frac{1}{r}\partial_x^2\log c=-\frac1{(1+r)^2}.
$$
For a positive sum the log second derivative is an average of log
second derivatives plus a nonnegative variance.

## Lower bounds for the latent logarithms

At fixed $U,t$ the density of $y$ is proportional to
$y^{r+i}m(t+y)$. For $t_2>t_1$ the ratio
$m(t_2+y)/m(t_1+y)$ is decreasing in $y$ by log concavity. Hence the
conditional expectation of $\log y$ decreases with $t$ by the
covariance inequality. Tilting $t$ by the decreasing factor $e^{-uUt}$
can therefore only increase the conditional mean of $\log y$ given
$U$. At $u=0$ the variable $b=t/(t+y)$ has the
$\operatorname{Beta}(k+1-i,1+r+i)$ law independently of
$v=t+y$, whose density is proportional to $v^{k+r+1}m(v)$.
Using $y=v(1-b)$, the beta log moment and
$\int_0^\infty v^q m(v)\,dv=\Gamma(1+q)/\Gamma((1+q)/2)$
for $q>0$, we obtain
$$
 E_i\log y\ge\psi(1+r+i)-\tfrac12\psi(1+(k+r)/2).
$$

The marginal law of $U$ is its power tilt by $U^{r-1+i}$ times an
increasing factor. To verify this, for each fixed $v>0$ the remaining
factor in $U$ is proportional to
$$
 U^{k+1-i}\int_0^1 b^{k-i}(1-b)^{r+i}e^{-uUvb}\,db
 =\int_0^U z^{k-i}(1-z/U)^{r+i}e^{-uvz}\,dz ,
$$
which is nondecreasing. The positive average over $v$ retains that
property. Thus
$$
 E_i\log U\ge
 \left.\frac{d}{dq}\log E U^q\right|_{q=r-1+i}
 =\tfrac12\psi(1+(r-1+i)/2)-\alpha\psi(1+\alpha(r-1+i)).
$$
All exponents here are greater than $-1$. When $U=1$ the lower
bound is zero. Both logarithmic expectations are absolutely
integrable by the same Mellin and beta bounds at zero tilt.

Adding the two bounds gives a number $B_i\le E_iY$. The contribution
from the $U$ bound is nondecreasing in $i$ by log convexity of the
Mellin transform. Consequently
$B_1-B_0\ge 1/(1+r)>1/(1+r)^2$. This pays the entire negative
curvature of $\log c$. The log second derivative of $I_0+cI_1$
is therefore at least $rB_0$. Substitution in the normalizer proves
(1).

## A uniform band cost

Fix $a$ and let $r\in[R,S]$, $\alpha\in[l,h]$, $h\le1/2$.
The first term $D(r)$ of (1) decreases with $r$ since trigamma
decreases. Gamma recurrence gives
$$
 \frac{J_{xx}}r\le
 D(r)+\frac{a}{(a+r)^2}+r\psi_1(1+r)
 -\int_{r-1}^{a+r}\alpha^2\psi_1(1+\alpha v)\,dv
 -r\alpha^2\psi_1(1+\alpha(a+r)).
$$
For $v>-1$ the series
$\alpha^2\psi_1(1+\alpha v)=\sum_{j\ge1}(v+j/\alpha)^{-2}$
is increasing in $\alpha$ and decreasing in $v$. The integral has
fixed length $a+1$. Thus $J_{xx}/r$ is bounded above by
$$
 C=D(R)+\frac{a}{(a+R)^2}+S\psi_1(1+R)
 -l[\psi(1+l(a+S))-\psi(1+l(S-1))]
 -R l^2\psi_1(1+l(a+S)).
$$
The native cost is an upper enclosure of
$nS\max(0,C)\log^2(S/R)/8$. Use the smaller cost only after
minimizing the chord in its own coordinate. The scalar minimum is
monotone in the cost for fixed endpoints, even if the minimizing
fractions differ. The result applies to every raw geometry and
requires no differentiation of the profiled optimum.
