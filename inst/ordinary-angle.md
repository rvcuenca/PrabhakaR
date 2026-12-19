# An alternative interpolation bound in the ordinary alpha coordinate

The native function `sharp_angle` uses the same physical shapes and free geometry as `ordinary-tree.md`. The parameter interval is $l\le\alpha\le h$, with $0<l<h<1$ and fixed $a,r>0$. Write $A=a+r$, $p=d/2$, and let $J$ be the profiled total negative log-likelihood. This calculation strengthens the gamma domination method of `sharp.md` by using a second mandatory beta factor, polynomial certificates and an integrated shift bound. It works independently of the angular change of variables in that note.

## A uniform radial bound

Use $m=a$ for $r\ge1$. Otherwise use $m=a+1$ if $r+1/h\ge2$. When neither condition holds, this alternative supplies no bound. By (2) of `PRUNE.md` with $B=a$, the precision contains an independent $\operatorname{Beta}(m,b)$ factor with $b\ge1$. One can take $b=r$ in the first case and $b=r+1/\alpha-1$ in the second. In the second case the extra unit is added to the beta shape, not the exponent of the radial likelihood.

Let $S$ have the raw moments of `ordinary-integral.md` with the scale factor set to one. We can use $T=S\exp(\alpha\psi(\alpha A))$ since the change in scatter scale is bijective. Write $g(u)=E[T^p e^{-uT}]$, and let $E_u$ denote expectation under this tilt. Put $Y=uT$, $k=m+p$. For $u>0$, condition on the positive multiplier of the beta factor. The conditional density of $Y$ is proportional to
$$
 y^{k-1}e^{-y}(1-y/s)^{b-1}\mathbf 1_{0<y<s}
$$
for a positive $s$. The final factor is nonincreasing. Thus, for any polynomial $Q\ge0$ on the nonnegative half-line,
$$
 E_u[(k-Y)Q(Y)+YQ'(Y)]\ge0.
$$
Integrate the derivative of $y^k e^{-y}Q(y)$ against the nonincreasing factor, including its possible jump at $s$, and average. The same assertion at $u=0$ follows from $Y=0$. The inequality holds with $k$ replaced by any larger constant.

For $D=-T\partial_T$, let $P_i$ denote the multiplier on $T^p e^{-uT}$ under $D^i$. In particular
$$
 P_2(y)=(y-p)^2-y,\qquad
 P_4(y)=y^4-(4p+6)y^3+(6p^2+12p+7)y^2
       -(4p^3+6p^2+4p+1)y+p^4.
$$
Taking $Q=1$ and $Q(y)=y$ gives $E_uY\le k$ and $E_uY^2\le(k+1)E_uY$. Hence $|E_u P_2|\le M=\max(p^2,m^2,p+1/4)$. The logarithmic derivative of $e^{-pv}g(ue^{-v})$ is at most $k-p=m$. Therefore
$$
 e^{-pv}g(ue^{-v})/g(u)\le e^{mv}\quad (v\ge0).
$$

## Exact certificates for the fourth derivative

The table in `ordinary_angle.h` proves $E_uP_4\ge-N$ as follows. For dimension $d$ and the least integer $1\le j\le9$ with $j/2\ge m$, set $K=p+j/2$. Decode a row as $128T_0,128S_0,H_{\rm num},H_{\rm den},N$ and put $H_0=H_{\rm num}/H_{\rm den}$, $Q(y)=T_0+S_0y^2$. Both coefficients are nonnegative. Form the monic quartic
$$
 P_4(y)-(K-y)Q(y)-yQ'(y)=y^4+Ay^3+By^2+Cy+F,
$$
where the letters $A,B,C,F$ in this paragraph refer only to polynomial coefficients. Subtract $(y^2+Ay/2+H_0)^2$. The remainder has quadratic coefficient $R=B-A^2/4-2H_0>0$, linear coefficient $C-AH_0$, and constant $F-H_0^2$. Each table entry satisfies
$$
 4R(F-H_0^2+N)\ge(C-AH_0)^2.
$$
These are exact integer checks after clearing denominators. The expectation inequality for $Q$ now proves the assertion.

If $m>9/2$, use $x=y-p-3/2$. Then
$$
 P_4(y)=x^4-(6p+13/2)x^2-(8p+7)x+3p^2+p/2-15/16.
$$
Substituting $x^4\ge2t x^2-t^2$ and minimizing the remaining quadratic gives the pointwise lower bound $-N$, with the entries of $t=(6,8,9,11,13,14,16,18)$ and $N=(49,78,111,147,191,238,287,345)$ indexed by $d=1,\ldots,8$.

## Integrating the shift exactly

For the chosen scale $E\log T=\psi(a)$ is independent of $\alpha$. From the compensated log moment in `sharp.md`, its first and second alpha derivatives have respective kernels $-w$ and $-\partial_\alpha w$, where
$$
 w(v)=\frac{e^{-Av}}{4\alpha^2\sinh^2(v/(2\alpha))},
 \qquad
 \partial_\alpha w=w\,[(v/\alpha)\coth(v/(2\alpha))-2]/\alpha\ge0 .
$$
The shift acting on the likelihood is
$$
 e^{vD}-1-vD=\int_0^v(v-y)e^{yD}D^2\,dy.
$$
For $g_\alpha$ integrate this operator against $-w$. For $g_{\alpha\alpha}$ integrate it against $-\partial_\alpha w$ and add the product of two shift operators against $w\otimes w$. This follows by differentiating the Mellin inversion integral of `sharp.md`. The compensated multiplier is bounded by $|s|^2v^2/2$ for $\Re s\ge0$. The kernels have finite second moments uniformly on compact alpha intervals and the Mellin integrand has exponential vertical decay. At zero use the moment directly. For the shift integrals, absolute polynomial moments under the tilt are bounded by gamma moments by the same decreasing tilt argument. The weighted integrals below are finite, which justifies the changes of order.

Let $c=A-m$, $I(v)=\int_0^v(v-y)e^{my}dy$, and define $B_*=2\int wI$, $P_*=2\int(\partial_\alpha w)I$, integrating over $v>0$. Compared with replacing every $e^{my}$ by $e^{mv}$, the integrated shift keeps the small displacements. The one-shift and two-shift expressions give
$$
 |g_\alpha|/g\le MB_*/2,\qquad
 g_{\alpha\alpha}/g\ge -MP_*/2-NB_*^2/4.
$$
For the second term use the shifted fourth derivative at $u e^{-y_1-y_2}$ and the factor $e^{m(y_1+y_2)}$.

Expanding $w=\alpha^{-2}\sum_{j\ge1}j e^{-(A+j/\alpha)v}$ and using the Laplace transform $1/[z^2(z-m)]$ of $I$ gives
$$
 B_*=2\alpha\sum_{j\ge1}
 \frac{j}{(j+\alpha A)^2(j+\alpha c)},\qquad
 P_*=2\sum_{j\ge1}\frac{j(j^2-j\alpha A-2\alpha^2 Ac)}
 {(j+\alpha A)^3(j+\alpha c)^2}.
$$
Indeed $1+\alpha c>0$, and termwise differentiation is justified locally by a summable multiple of $j^{-2}$. The first quantity increases in $\alpha$. For the second substitute $v=\alpha x$ and $y=vz$ in the defining integral. Its integrand becomes
$$
 2\frac{x^2(x\coth(x/2)-2)}{4\sinh^2(x/2)}
 (1-z)e^{-\alpha(A-mz)x},\quad x>0,\quad 0<z<1.
$$
This is convex in $\alpha$, so the larger endpoint bound suffices.

Retain terms through eight. For $j\ge9$, put $f=1+\min(0,hc)/9$. Then $j+\alpha c\ge jf$ and $j^2-j\alpha A-2\alpha^2 Ac\le j^2$. The latter uses $c>-1$ and $j\ge9$. The omitted upper tails are at most $2h/(8f)$ and $2/(8f^2)$ by $\sum_{j>8}j^{-2}\le1/8$. For $c\ge0$, the cruder replacement $I(v)\le v^2e^{mv}/2$ gives $B_*\le h\pi^2/3$ and $P_*\le\pi^2/3$ by dropping $e^{-cv}$ in those positive integrals and summing the geometric expansion. For $c>0$ one also has $B_*\le1/c$ and $P_*\le1/[3(lc)^3]$ by $2\sinh(x/2)\ge x$ and $x\coth(x/2)-2\le x^2/6$ as in `sharp.md`.

## Combining bounds

For uniform upper bounds $B,P$ on $B_*,P_*$, the row curvature in $\alpha$ is at most
$$
 (-\log g)_{\alpha\alpha}\le H=(M^2+N)B^2/4+MP/2 .
$$
The total chord charge is $nH(h-l)^2/8$. Minimize the chord over its own unit interpolation fraction as in `sharp.md`. The minimized floor is nonincreasing in the charge, so one may use the smaller charge of this proof and the angular proof, even though their interpolation fractions differ. A common endpoint floor is required in both. No derivative of an optimizing location or scatter is used.
