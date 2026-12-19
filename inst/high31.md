# High-alpha logarithmic ratio bound

This bound applies when $k=a+p\ge1$, $0<r\le1$ and $0<\alpha<1$.
It is valid also in the range of ratio31.md. Write $A=a+r$,
$x=\log r$, $J=-\log g$, and retain the notation of logr.md.
At any raw radius that derivation gives
$$
 J_{xx}/r\le\psi(k+r)-\alpha\psi(\alpha A)+
 r[\psi_1(k+r)-\alpha^2\psi_1(\alpha A)]
 + k/(k+r)^2-E_*\log T .
$$

## Improved weight ratio

For $u>0$ the posterior of $T=Z_\alpha^{-\alpha}$ is its $r$th
power tilt weighted by $w(T)=H(uT)$, where
$$
 H(z)=z^k\int_0^1 b^{k-1}(1-b)^{r-1}e^{-zb}\,db .
$$
As proved via the beta mean differential equation in logr.md, $H$
increases and may then decrease to $\Gamma(k)$. Subtract the integral
with $(1-b)^{r-1}$ replaced by one, which is at most $\Gamma(k)$.
Since the difference is nonnegative and
$(zb)^k e^{-zb}\le(k/e)^k$,
$$
 H(z)-\Gamma(k)\le (k/e)^k\int_0^1
 \frac{(1-b)^{r-1}-1}{b}\,db
 =(k/e)^k[\psi(1)-\psi(r)] .
$$
The last integral is the digamma difference by the geometric series.
Thus $w(t_1)\le Lw(t_2)$ for $0<t_1<t_2$, where
$L=1+(k/e)^k[\psi(1)-\psi(r)]/\Gamma(k)$. At $u=0$ the additional
weight $T^k$ is increasing, so the comparison still holds.

## A sharp comparison given the first two moments

Under the unweighted $r$th tilt let $Y=\log T$. Its mean and variance
from the Mellin transform are
$$
 m=\psi(1+r)-\alpha\psi(1+\alpha r),\qquad
 V=\psi_1(1+r)-\alpha^2\psi_1(1+\alpha r).
$$
Put $d=(L-1)\sqrt{V/L}/2$, $c=m-d$. If $Y\ge c$ almost surely
there is nothing to prove. Otherwise take $B$ to be the infimum of
the weights for $Y\ge c$. For $Y<c$ the weights are bounded above
by $LB$. All required weighted log moments exist by the Mellin
formula and the weight bound above. Thus
$$
 E[w(T)(Y-c)]\ge B\{d-(L-1)E[(c-Y)_+]\}\ge0,
$$
because $2E[(c-Y)_+]=E|Y-c|-d\le\sqrt{V+d^2}-d$.
It follows that $E_*Y\ge m-d$. Equality in the comparison based just
on two moments and the ratio is attainable for a two-point variable
with $|Y-c|=\sqrt{V+d^2}$ and the larger weight at the lower point.

## Uniform cost

Let $R\le r\le S\le1$ and $l\le\alpha\le h<1$. The function
$L$ decreases in $r$, and $V$ decreases in both parameters by its
series $\sum_{j\ge1}[(r+j)^{-2}-(r+j/\alpha)^{-2}]$.
The loss $d$ is increasing in both $V$ and $L$, so use $d(R,l)$.
The difference $\psi(k+r)-\psi(1+r)$ decreases in $r$ since $k\ge1$.
As in ratio31.md, use gamma recurrence and note that
$\alpha^2\psi_1(1+\alpha v)$ increases in $\alpha$ and decreases in
$v$. The subtracted integral here runs from $r$ to $a+r$. Therefore
$J_{xx}/r$ is bounded above by
$$
 C=\psi(k+R)-\psi(1+R)+S\psi_1(k+R)+\frac{k}{(k+R)^2}
 +\frac{a}{(a+R)^2}-l[\psi(1+l(a+S))-\psi(1+lS)]
 -R l^2\psi_1(1+l(a+S))+d(R,l).
$$
The native charge encloses $nS\max(0,C)\log^2(S/R)/8$ from above.
If positivity of the variance enclosure fails, the routine abstains.
When comparing minimized chords, use their common endpoint floors
and minimize each in its own coordinate.
