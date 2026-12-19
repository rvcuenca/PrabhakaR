# A scatter-trace curvature bound for the linked profile

This optional 9036 refinement applies to the linked chord in `joint35.h` on strict samples. Use the raw scatter, location, radii and existence argument of `LINKED.md`. For each endpoint of the $a$ interval, fix that $a$, set $p=d/2$, $c=p/a$, and let $[l,h]$ be the interval of mixing probabilities $t$. Write
$$
y_i=\frac{1}{1+r_i},\qquad w_i=(1+c)y_i-1,\qquad
e_t=\frac{t(1+c)}{1-t},\qquad \lambda_i=\frac{e_t y_i}{1+e_t y_i}.
$$
Here $w_i$ is the slope of the mixture factor and differs from the auxiliary fit weight of `LINKED.md`.

Fix any $t\in[l,h]$ and choose a minimizing raw geometry there. The scatter equation gives
$\overline{(a+p+\lambda)(1-y)}=p$. Consequently
$$
0\le a\overline w=\overline{\lambda(1-y)}
\le\max_{0\le y\le1}\frac{e_h y(1-y)}{1+e_h y}
=\frac{\sqrt{1+e_h}-1}{\sqrt{1+e_h}+1}=:aE.
$$
The maximum occurs at $y=1/(1+\sqrt{1+e_h})$. Hold this geometry fixed for every $s\in[l,h]$. The row's dependence on $s$ is $-\log(1+s w_i)$ up to constants. Put
$$
m_+=\left(\frac{c}{1+lc}\right)^2,\qquad m_-=\frac{1}{(1-h)^2}.
$$
When $lc^2\le 2+c$, every $w\in[-1,c]$ satisfies
$$
\left(\frac{w}{1+s w}\right)^2
\le \frac{m_+(1+w)+m_-(c-w)}{1+c}.
$$
Indeed, for $w\le0$ use $w^2\le-w\le(c-w)/(1+c)$. For $w\ge0$ the function $w^2/[(1+l w)^2(1+w)]$ is increasing on $[0,c]$ because $2+w-lw^2$ is concave and nonnegative at both endpoints.

Averaging yields the per-row curvature ceiling
$$
\min\left\{\max(m_+,m_-),
\frac{m_++cm_-+\max(0,m_+-m_-)E}{1+c}\right\}.
$$
Only the first ceiling is used if the arithmetic cannot certify $lc^2\le2+c$. For the chosen geometry, endpoint objective values dominate the endpoint profile floors. The fixed-geometry chord with this curvature therefore bounds the profile from below at the chosen $t$. This works for every $t$, without differentiating any minimizing geometry. The subsequent $a$ chord is unchanged.

For the linked vertex fallback the enclosures of enclose35.md give
$L_i\le w_i\le U_i$ at any minimizing geometry. Since
$w_i=s_i(k+e s_i/(1+e s_i))$ and $0<s_i\le1$, use
$L_i/(k+e/(1+e))\le s_i\le\min(1,U_i/k)$ in tangent35.md.
The same endpoint and larger-root minimum applies on the restricted
interval. The previous lower bound is retained if the trial fails.
