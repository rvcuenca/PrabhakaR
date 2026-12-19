# Alpha interpolation when the beta density is singular at one

The function `alpha31` bounds pure curvature at fixed raw geometry, uniformly in every finite radius, including zero. It applies for $p=d/2$, $1\le d\le8$, $a\ge1/2$, $k=a+p\le8$, $1/32\le r<1$, and $1/8\le l\le\alpha\le h\le31/32$. The original bounds remain available. Put $A=a+r$. The scale and the compensated Mellin shift are those proved in ordinary-angle.md. In particular $T=S\exp[\alpha\psi(\alpha A)]$, $g(u)=E[T^p e^{-uT}]$, and the shift $e^{vD}$ on $g$ means $e^{-pv}g(ue^{-v})$, where $D=-p-u\partial_u$. At each fixed shape, $T$ is the product of a $\mathrm{Beta}(a,r)$ variable and an independent positive variable. We use the beta factor to bound operators at that shape. We do not differentiate a factorization that treats the other factor as constant.

## Uniform tilted beta moments

Let $W$ be the mean of $B$ from the $\mathrm{Beta}(q,r)$ law tilted by $e^{-zB}$, and put $Y(z)=zW(z)$. The Riccati equation from logr.md is
$$
 zY'=Y(Y+1-q-r)+(q-Y)z,\qquad Y(0)=0.
$$
For $C>q$ define $z_c=C[1+(1-r)/(C-q)]$. If $Y(z_c)<C$ then $Y(z)<C$ for all $z\ge0$. At level $C$ the derivative is strictly positive before $z_c$ and strictly negative after $z_c$. The strict inequality at $z_c$ excludes any excursion above the level, including tangency there.

To verify the strict inequality using rationals, expand $\exp[z(1-B)]$. With $t_j=z_c^j(r)_j/[j!(q+r)_j]$, the mean $W(z_c)$ is the weighted average of $q/(q+r+j)$ with weights $t_j$. These ratios decrease. Thus it suffices to check
$$
 \sum_{j=0}^m t_j\left[\frac{z_c q}{q+r+j}-C\right]<0
$$
for any $m\le64$. The table uses $q=1+i/4$, $0\le i\le36$, $r=R_j/32$, and $C=U_{ji}/32$. All 481 inequalities can be checked by clearing denominators, as in the companion audit. For fixed $z$, increasing $q$ or decreasing $r$ increases the mean by monotone likelihood ratio. Round $k$ upward on the grid and $r$ downward. Denote the resulting ceilings at $k,k+1,k+2$ by $m_0,m_1,m_2$.

Under the likelihood tilt with density proportional to $T^p e^{-uT}$, let $Y=uT$ and write $E_u$ for expectation. Conditional on the other positive factor, $B$ has exactly the tilted beta law above. Size bias of order $i$ adds $i$ to its first parameter. Consequently $E_u Y^{i+1}\le m_i E_uY^i$ for $i=0,1,2$, also at zero. The multipliers for $D^2,D^4$ in ordinary-angle.md therefore satisfy
$$
 |E_u P_2|\le M=\max\{p+1/4,p^2+m_0(m_1-2p-1)_+\},
 \qquad E_uP_4\ge -N.
$$
For the second inequality take $K=\max(m_0,m_2-2)$. The verified quartics there need only
$E_u[(K-Y)Q+YQ']\ge0$ for $Q(y)=T_0+S_0 y^2$ with nonnegative coefficients. This follows term by term from $m_0$ and $m_2$. Round $K$ upward to the first $p+j/2$ with $1\le j\le9$, or use the pointwise fallback if none suffices. The decreasing-tilt hypothesis used for a different beta factor in the older proof is unnecessary here.

## Resolvent comparison

Define the positive operator
$$
 R_j=\int_0^\infty e^{-(A+j/\alpha)v}e^{vD}\,dv\quad(j=0,1,\ldots).
$$
To bound $R_jg$, keep the other precision factor fixed and change the beta variable to $x=B e^{-v}$. The resulting density relative to the original beta density at $x$ is
$$
 \int_0^{-\log x} e^{-(r+j/\alpha)v}
 \left(\frac{1-xe^v}{1-x}\right)^{r-1}dv
 =y\int_0^1 (1-w)^{r-1}(1-yw)^{j/\alpha}dw,
 \quad y=1-x,
$$
using $w=(1-e^{-v})/y$. The likelihood power $p$ is already included in the shift. The integrals are positive and the density ratio is at most $1/r$ for $j=0$.

For $j\ge1$ replace $j/\alpha$ by $j$ to obtain an upper bound. Expand $(1-y+y(1-w))^j$ and integrate. In Bernstein form of degree $j+1$, the constant-index coefficient is zero and the coefficient at index $i>0$ is
$i/[(j+1)(r+i-1)]$. For $j=1$, the polynomial equals $y/r-y^2/[r(1+r)]$ with maximum $(1+r)/(4r)$. For $j\ge2$, the index-one basis function is at most $(j/(j+1))^j$ and all coefficients at $i\ge2$ are at most $2/[(j+1)(1+r)]$. The sequence $(j/(j+1))^j$ decreases. Thus $R_jg\le C_jg$ with
$$
 C_1=\frac{1+r}{4r},\qquad
 C_j=\frac{\tau_j/r+2(1-\tau_j)/(1+r)}{j+1}\ (j\ge2),
 \qquad
 (\tau_2,\tau_3,\tau_{j\ge4})=(57/128,27/64,105/256).
$$

Retain these density-ratio bounds as $C_j^*=C_j$ before tightening likelihood ratios. Since $2/(1+r)\le 1/r$, we have $C_j^*\le 1/[r(j+1)]$.

The derivative of $\log[e^{-pv}g(ue^{-v})]$ is at most $m_0-p$, so if $A+p-m_0+j/h>0$ replace $C_j$ by its minimum with $1/(A+p-m_0+j/h)$. For $j\ge9$ use $1/(bj)$ with $b=1/h+\min(0,A+p-m_0)/9>0$. The routine declines this bound if positivity fails.

Positivity gives $R_iR_jg\le C_i C_j g$. In particular $R_j^2$ has kernel $v e^{-(A+j/\alpha)v}$ against the shift. For $j=1$ the inequality $v e^{-v/\alpha}\le h/e<3h/8$ also gives $R_1^2 g\le(3h/8)R_0g$. Write $V_1=\min(C_1^2,3h/(8r))$, and $V_j=C_j^2$ otherwise.

## Tighter moment bounds after a shift

For $j\ge1$, let $z_j=A+j/\alpha$. Write $f$ for the beta density and $F_j$ for the density after applying the unnormalized resolvent to the beta variable. The preceding change of variables gives
$$
 F_j(x)=x^{z_j-1}\int_x^1 f(b)b^{-z_j}\,db,\qquad
 x(\log F_j)'(x)=z_j-1-\frac{f(x)}{F_j(x)}.
$$
Since $F_j/f\le C_j^*$, the function $F_j(x)x^{1-\mu_j}$ is decreasing, where
$$
 \mu_j=A+j/l-1/C_j^*,\qquad a\le\mu_j\le\eta_j=a+j(1/l-r).
$$
The lower bound follows from $\lim_{x\downarrow0}F_j(x)/f(x)=1/(r+j/\alpha)$ by the integral in $w$ above. The upper bound follows from $C_j^*\le 1/[r(j+1)]$. This argument requires the density-ratio bound $C_j^*$, since the bound on the integrated likelihood alone would not suffice.

Conditional on the other precision factor and under the likelihood tilt, the shifted law of $Y$ is thus a decreasing tilt of a gamma density of shape $p+\mu_j$. The moment argument in ordinary-angle.md applies to this measure. Its normalization is $R_j g$. Therefore
$$
 |R_jD^2g|\le M_j R_jg,\qquad R_jD^4g\ge -N_j R_jg,
$$
where $M_j=\min\{M,\max(p^2,p+1/4,\mu_j^2)\}$ and $N_j$ is the smaller of $N$ and the quartic bound for $K=p+\eta_j$ rounded upward on the same half-integer grid. The minima are valid because positivity also preserves the unshifted inequalities after applying $R_j$. At $u=0$ one can apply the polynomial inequalities at zero directly. For every $i>j$, commutation and positivity give $R_i R_jD^4g\ge -N_j R_iR_jg$. No ordering between $N_i$ and $N_j$ is required.

## Row curvature and chord

Integrating the compensated shift against the positive kernel $w$ of ordinary-angle.md gives
$$
 L=\sum_{j\ge1} c_j(\alpha)R_j,\qquad c_j(\alpha)=\frac{j}{(j+\alpha A)^2},
 \qquad
 g_\alpha=-LD^2g,\quad
 g_{\alpha\alpha}=L^2D^4g-(\partial_\alpha L)D^2g.
$$
Indeed the inner kernel is $\int_v^\infty (s-v)w(s)\,ds$. Its derivative is nonnegative because $\partial_\alpha w\ge0$, and it is bounded above by the kernel of $\sum_{j\ge1} c_j(\alpha)(j/\alpha^2) R_j^2$ after dropping the nonpositive derivatives of the coefficients. Differentiation for $v>0$ follows from local exponential decay in $j$. The original Mellin differentiation and absolute convergence are justified as in ordinary-angle.md. Here $R_0g\le g/r$ supplies integrability at large shifts. For the fourth derivative a pointwise absolute polynomial times $T^p e^{-uT}$ is bounded by a constant times $T^p e^{-uT/2}$ at fixed $u$, which gives absolute convergence by the same resolvent comparison at $u/2$. The series bounds below control the small shifts as well.

Put $w_j=c_j(l)$. Using $\sum_{j>8}j^{-2}\le1/8$, define
$$
 B_j=\frac1{8b}+\sum_{i=j+1}^8 w_i C_i,\quad
 P=\sum_{j=1}^8 jw_j V_j+\frac1{8b^2},
$$
$$
 D_*=\frac{M}{8b}+\sum_{j=1}^8 M_j w_j C_j,\qquad
 F_*=\frac{N}{64b^2}+\sum_{j=1}^8 N_j(2B_j w_j C_j+w_j^2 V_j).
$$
The upper tail squared contributes $N/(64b^2)$ to $F_*$. Each distinct pair of indices with smaller index $j\le8$ occurs twice in the convolution, and diagonal terms use $V_j$. Consequently $|LD^2g|/g\le D_*$, $L^2D^4g/g\ge-F_*$, and $(\partial_\alpha L)D^2g/g\le MP/l^2$. The desired ceiling and total chord cost are
$$
 (-\log g)_{\alpha\alpha}\le H=D_*^2+F_*+MP/l^2,\qquad c=\frac{nH(h-l)^2}{8}.
$$
As in sharp.md, take the same interpolation fraction across rows before the infimum over location and scatter. The minimized chord floor is nonincreasing in $c$. One can therefore use the smallest of the independently valid costs, including the older angular-coordinate cost with its own fraction. All active endpoints are retained.
