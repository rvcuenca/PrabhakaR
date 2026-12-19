# A second reciprocal curvature bound for ordinary and beta profiles

Fix $a\ge1/2$, $p=d/2$, $0<l\le\alpha\le h\le1$ and $1<L\le\delta\le H$.
The new coordinate is $x=1/\delta\le X=1/L<1$. This chord can be combined by taking the larger floor with the chord in `inverse36.md`, which uses a different reciprocal coordinate.

## Positive representation

Set $r=\alpha a$, $j=\alpha(a+p)$. Take $Z\sim\operatorname{Beta}(r,\delta)$ and independently take $W$ to be the $a$th power tilt of $T_\alpha=S_\alpha^{-\alpha}$, where $E e^{-v S_\alpha}=e^{-v^\alpha}$. This is the stable variable in `ordinary-integral.md` with scale set to one, and $W=1$ when $\alpha=1$. The moment $E T_\alpha^s=\Gamma(1+s)/\Gamma(1+\alpha s)$ gives
$$
 E W^s=\frac{\Gamma(a+s)\Gamma(r)}{\Gamma(a)\Gamma(r+\alpha s)}.
$$
Multiplication by $E Z^{\alpha s}$ gives the ordinary raw precision moment law. Hence $W Z^\alpha$ has the required distribution by Mellin uniqueness. Use $W(\delta Z)^\alpha$ instead, absorbing the positive multiplier $\delta^\alpha$ in the free scatter. This preserves the profile at every $\delta$.

Change variables to $y=-\delta\log(1-Z)$ and write
$$
 T=T(x,y)=\int_0^y e^{-xv}\,dv,\qquad b=\log(T/y).
$$
At fixed scaled geometry the row loss depends on $x$ through
$$
 \log\int_0^\infty T^{r-1}e^{-y}\,dy
 -\log E_W\left[W^p\int_0^\infty T^{j-1}e^{-y-uWT^\alpha}\,dy\right],
$$
where $u\ge0$ is the fixed radius. With $v$ distributed proportionally to $e^{-xv}$ on $[0,y]$, put $B=E v$. Then $b_x=-B$, $b_{xx}=\operatorname{Var}(v)$, $0\le B\le y/2$ and $0\le b_{xx}\le y^2/4$. Also $-x/2\le b_y\le0$ and $b_{yy}\ge0$ from $T/y=\int_0^1 e^{-xyv}\,dv$. These bounds, $T\le y$, $T\sim y$ at zero, positive lower bounds on $T$ away from zero, and finite moments of $W$ justify differentiation under the integral on the compact $x$ interval.

## Normalizer

For the first integral the log curvature is bounded above by
$[(r-1)^2+(r-1)_+] E y^2/4$. The normalized integrand is a decreasing tilt of a gamma density of shape $r$ and rate $1-(1-r)_+X/2$, by the bound on $b_y$. With $t=(1-al)_+$ and $z=ah$ this gives the uniform ceiling
$$
 D=\frac{\max(t^2,(z-1)z)\,z(z+1)}{4(1-tX/2)^2}.
$$

## Numerator

For the negative logarithm of the second integral discard the nonpositive variance of the joint score. It remains to bound
$$
 E\left[uW(T^\alpha)_{xx}-(j-1)b_{xx}\right].
$$
Condition on $W$ in the tilted distribution. The conditional density of $y$ is proportional to $T^{j-1}e^{-y-uWT^\alpha}$. Put
$$
 R=\frac{(T^\alpha)_{xx}}{(T^\alpha)_y}
   =\frac{T_{xx}-(1-\alpha)T_x^2/T}{T_y}.
$$
Direct differentiation gives
$$
 R_y=y^2-(1-\alpha)(2yB-B^2)+xR,\qquad
 R\frac{T_y}{T}-b_{xx}=\alpha B^2.
$$
Furthermore
$$
 R=\int_0^y e^{x(y-v)}[\alpha v^2+(1-\alpha)(v-B)^2]\,dv
 \ge\frac{1+3\alpha}{12}y^3,
$$
since the integral of $(v-B)^2$ without the exponential is minimized at $B=y/2$. Integrate by parts in $y$ using $uW(T^\alpha)_{xx}=uW(T^\alpha)_yR$. The boundary term vanishes at zero by $R=O(y^3)$ and $j>0$, and at infinity by $x<1$. Thus the conditional expectation is
$$
 E[R_y-R+(j-1)\alpha B^2]
 \le E[A y^2-q y^3/3],\qquad
 q=\frac{(1+3l)(1-X)}4,\quad
 A=1+\frac{h(m-1)}4,\quad m=\max(1,h(a+p)).
$$

## Normalized moments

Set $s=\max(1,j)$. The conditional density is proportional to $y^{s-1}e^{-V(y)}$, where
$$
 V(y)=y+uWT^\alpha+(s-1)\log y-(j-1)\log T.
$$
This is a concave potential. For $j\ge1$ the last two terms combine to $-(j-1)b$, and for $j<1$ they give $(1-j)\log T$. The functions $T^\alpha$ and $\log T$ are concave in $y$. Integration by parts for $i=1,2,3$ yields
$$
 \frac{(s+i-1)E y^{i-1}}{E y^i}=\frac{E[y^i V'(y)]}{E y^i}.
$$
These expectations exist even for $j<1$, since the boundary power after multiplication by $y^i$ is $j+i-1>0$. The right side decreases with $i$ because weighting by another factor $y$ gives larger weight to smaller values of $V'$. The moments $M_i=E y^i/(s)_i$ normalized by rising factorials are therefore log-convex. In particular $M_3\ge M_2^{3/2}$. With $v=\sqrt{M_2}$ the conditional bound is at most
$$
 s(s+1)\left[A v^2-\frac{q(s+2)v^3}3\right]
 \le\frac{4s(s+1)A^3}{3q^2(s+2)^2}
 \le\frac{4m(m+1)A^3}{3q^2(m+2)^2}=:C.
$$
The first inequality maximizes the cubic for $v\ge0$ and the second uses monotonicity in $s$. This bound is independent of $W$, so it survives averaging.

The resulting total curvature ceiling is $n(D+C)$ in $x$. The scaled penalty is $n(D+C)(1/L-1/H)^2$. The coordinate reverses the endpoint order, which leaves the minimum chord value unchanged. The bound holds at all fixed scaled geometries and every fixed $\alpha$ in the band, hence for their joint infimum. The calculation also covers the beta face exactly at $l=h=1$.
