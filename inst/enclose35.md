# Enclosing all stationary weights on a shape rectangle

These inclusions apply to strict data and positive raw precision. The input
is a verified componentwise floor for mean-one stationary weights, as in
pin34.md or UNIFORM.md. For each fixed admissible shape a minimizing
geometry exists and is stationary. Each step preserves every such geometry.
A wide enclosure can be returned. An inconclusive test never discards a
point. All arithmetic used for bounds is outward ball arithmetic or the
exact signed integer operations specified below.

## Stationarity and the total weight

Write $p=d/2$, $D=d+1$, $k=a+p$, $c=n/2$, $z_i=(x_i^\top,1)^\top$ and

$$
 A(w)=\sum_i w_i z_i z_i^\top,\qquad S(w)=\sum_i w_i,\qquad
 q_i(w)=c z_i^\top A(w)^{-1}z_i,\qquad b(w)=c/S(w).
$$

With $W$ the posterior mean of the raw precision at squared half-radius
$u$, the weighted mean and scatter equations give

$$
 u_i=q_i(w)-b(w),\qquad w_i=W(u_i),\qquad
 \sum_i w_i u_i=np,\qquad \sum_i w_i q_i(w)=nD/2 .
$$

The third identity follows by tracing the scatter equation. The fourth
follows by tracing the augmented Gram equation. A normalized weight floor
is multiplied by a lower bound on the raw precision mean. The upper bound
is $W(0)$ since $W'$ is minus the tilted variance.

For Student the raw mean is $a$ and $W=k/(1+u)$, giving $\bar w=a$.
For linked the raw mean is $a+v$. Put

$$
 e=\frac{vk}{a(1-v)},\qquad t_i=1+u_i,\qquad
 \lambda_i=\frac{e}{t_i+e},\qquad w_i=\frac{k+\lambda_i}{t_i}.
$$

Thus $\bar w=a+\bar\lambda$. This identity refines the mean after each
radius enclosure. Also $e w_i=(k+\lambda_i)\lambda_i/(1-\lambda_i)$.
The right side is convex in $\lambda_i$ on $[0,1)$. Jensen's inequality
bounds $\bar\lambda$ above by the positive root of

$$
 (1+e)y^2+[k-e(1-a)]y-ea=0.
$$

For interval shapes the code uses upper $e,a$ and lower $k$ in this
polynomial. Indeed $(k+y)y/(1-y)\le e(a+y)$ remains necessary after
these replacements. Bounds on $e$ use $e=v(1+p/a)/(1-v)$.

A second bound uses $r_i=\lambda_i/w_i=e(1-\lambda_i)/(k+\lambda_i)$.
Since $0\le\lambda_i\le e/(1+e)$, the following also bounds their
weighted mean $r_*=\bar\lambda/\bar w=1-a/\bar w$.

$$
 L=\frac{e_-}{k_++(k_++1)e_-}\ \le r_i\le\
 U=\frac{e_+}{k_-}.
$$

In particular $\bar w\ge a_-/(1-L)$ and, when $U<1$,
$\bar w\le a_+/(1-U)$.

For ordinary set $b_0=\delta+\alpha a$ and
$F=\Gamma(b_0+\alpha p)/\Gamma(b_0+\alpha(p+1))$.
The raw mean is $a\Gamma(b_0)/\Gamma(b_0+\alpha)$ and $W(0)=kF$.
The bound $W(u)\ge k/(u+1/F)$ follows from UNIFORM.md by rescaling.
Summation gives $aF\le\bar w\le kF$.

## A lifted matrix certificate for Student and linked

The proof uses a necessary equation of the form

$$
 w_i=K_i/(q_i(w)+\eta),\qquad K_i>0,\quad \eta\ge0 .
$$

For Student, $K_i=k$ and $\eta=1-1/(2a)$. For linked freeze the
unknown quantities $K_i=w_iq_i(w)$ at a stationary solution and take
$\eta=0$. In this second case

$$
 K_i=k+\left(r_i-r_*-\frac{a-1/2}{\bar w}\right)w_i .
$$

Given upper individual bound $M$ and lower mean bound $m_-$, an interval
for every $K_i$ has endpoints
$k_--[U-L+(a_+-1/2)/m_-]M$ and $k_++(U-L)M$. Its lower endpoint
must be positive. At $a=1/2$ and fixed $v\downarrow0$, $U-L=O(v^2)$.
The identity $\sum K_i=nD/2$ holds exactly in the linked calculation.
The auxiliary coefficients can depend on the unknown stationary solution.
The argument applies to each possibility separately.

Choose any positive trial weights $v^0$, form $A(v^0)=CC^\top$, and write

$$
 Q_i=cC^{-1}z_i z_i^\top C^{-\top},\quad q_i^0=\operatorname{tr}(Q_i),
 \quad P_i=Q_i/q_i^0,\quad M_*=C^{-1}A(w)C^{-\top}.
$$

The trial iteration only proposes dyadic numbers. The code recomputes
all matrix and scalar bounds from these numbers. The function

$$
 \Phi(M)=c\log\det M+\sum_i K_i\log(\eta+\operatorname{tr}(Q_i M^{-1}))
$$

has zero gradient at $M_*$ because $\sum_i w_i Q_i=cM_*$.
For any symmetric $E$, $\Phi(\exp(sE))$ is convex in $s$. In an
eigenbasis of $E$ each logarithm is a log-sum-exp with nonnegative
weights, including an optional mass $\eta$ at slope zero. Its second
derivative is the variance of the slopes under the exponential tilt.

Define $b_i=K_i q_i^0/(q_i^0+\eta)$, $G=cI-\sum_i b_i P_i$, and let
$E_0=E-\operatorname{tr}(E)I/D$. At zero the first derivative is
$\langle G,E\rangle_F$. For the second derivative, condition on the
nonconstant part of the log-sum-exp. The variance within this part is
unchanged by shifting all the eigenvalues by a common number. Hence

$$
 \left.\frac{d^2}{ds^2}\Phi(\exp(sE))\right|_{s=0}
 \ge \sum_i b_i\left[\operatorname{tr}(P_i E_0^2)
                 -\operatorname{tr}(P_i E_0)^2\right] .
$$

Let $g\ge\|G\|_F$ and let $f_i$ vectorize $P_i-I/D$ with off-diagonal
entries multiplied by $\sqrt2$ and stored once. A verified Cholesky
factorization of

$$
 (c-g-\xi)I-\sum_i b_i f_i f_i^\top\succ0
$$

proves the lower bound $\xi\|E_0\|_F^2$ because
$\sum_i b_i P_i\succeq(c-g)I$. The order is $D(D+1)/2$.
At $s\ge0$ the probabilities in each variance are at least
$\exp(-2s\|E\|_{\rm op})$ times their initial values. Taking the
minimum of the weighted squared distances over all scalar centers
therefore propagates the curvature bound with this factor.

Write $\log M_*=B+\tau I$ with $B$ trace-free and $R=\|B\|_F$.
A certified $\delta$ bounds $|\log(\bar w/\overline{v^0})|$. This
ratio of means is a Rayleigh quotient of $M_*$ by taking the final
diagonals of the two augmented Gram matrices. Hence $|\tau|\le R+\delta$.

For Student take $r\ge\delta+2(g+2|\operatorname{tr}G|)/\xi$ with
$r<1/10$. If $R\ge r>0$, take $E=(\log M_*)/R$. Then
$\|E_0\|_F=1$, $\|E\|_{\rm op}\le3$ and the initial derivative is
at least $-g-2|\operatorname{tr}G|$. The integrated curvature through
$r$ strictly exceeds $r\xi/2$ because $\exp(-6r)>1/2$. Convexity
precludes a zero derivative at $R$. For linked, the identity
$\sum_iK_i=nD/2$ makes $\Phi$ invariant under scalar rescaling of $M$.
Use $E=B/R$ and $r\ge2g/\xi$, again with $r<1/10$, in the same argument.
If $r=0$, zero initial derivative and strictly positive initial curvature
directly preclude $R>0$.

Consequently $\|\log M_*\|_{\rm op}\le2r+\delta$, and with
$F_*=\exp(2r+\delta)$ we have
$q_i^0/F_*\le q_i(w)\le q_i^0 F_*$. Substitution into the equation
for $w_i$ gives a componentwise enclosure including all roots.

## Radius contraction with a common total

Take $l\le w\le h$ and $0<x\le S(w)\le z$ by intersecting the
componentwise sum with the mean constraints. Matrix order gives the
initial radius interval $[q_i(h)-c/x,q_i(l)-c/z]$ intersected with
$[0,\infty)$. For tighter bounds define

$$
 T_{ij}^+=c(z_i^\top A(l)^{-1}z_j)^2 l_j/h_j,\qquad
 T_{ij}^-=c(z_i^\top A(h)^{-1}z_j)^2 .
$$

The quadratic variational identities in contract.md imply

$$
 q_i(h)+\sum_j T_{ij}^-(h_j-w_j)\le q_i(w)
 \le q_i(l)-\sum_j T_{ij}^+(w_j-l_j).
$$

For $\beta>0$ let $G_i(T,\beta)=\sum_j\min(T_{ij},\beta)(h_j-l_j)$
and $f_\beta(s)=-\beta s-c/s$. Replacing each coefficient by the
smaller of itself and $\beta$ gives

$$
 \begin{aligned}
 u_i &\le q_i(l)-G_i(T^+,\beta)+\beta S(h)+\max_{[x,z]} f_\beta,\\
 u_i &\ge q_i(h)+G_i(T^-,\beta)+\beta S(l)+\min_{[x,z]} f_\beta .
 \end{aligned}
$$

The maximum uses the projection of $\sqrt{c/\beta}$ onto $[x,z]$.
The minimum uses the two endpoints. The code tries
$\beta=(c/m^2)4^{k-1}$ for $k=0,1,2,3$ with $m=(x+z)/2$ for the
upper and $m=\sqrt{xz}$ for the lower. Monotonicity of $W$ then
encloses all updated weights using the two radius endpoints.

### Certified integer compression of the gains

Only a lower bound on each nonnegative gain is needed. Use positive
coordinate scales $s_r=\max_j|z_{jr}|$ rounded upward. Let $a_i$ be
$mA(l)^{-1}z_i$ multiplied componentwise by $s_r$, and let $p_j$
be $z_j$ divided componentwise by $s_r$ and multiplied by
$\sqrt{l_j/h_j}$. For the lower bound use $A(h)$ and omit the
square root. Then
$T_{ij}/\beta=[(a_i^\top p_j)/2^{k-1}]^2$.

For each row choose an exponent $e$, and verify the integer coordinates
$y$ satisfy $|2^{28-e}a-y|\le1$ and $|y|\le2^{29}$ componentwise.
Apply this to both rows with exponents $e_i,e'_j$ and integers $y_i,t_j$.
The triangle inequality gives

$$
 |a_i^\top p_j|\ge 2^{e_i+e'_j-56} V,\qquad
 V=\max(0,|y_i^\top t_j|-\|y_i\|_1-\|t_j\|_1-D).
$$

Use $b_{ij}=\min(2^{16},\lfloor V2^{e_i+e'_j-39-k}\rfloor)$,
so $b_{ij}^2/2^{32}\le\min(1,T_{ij}/\beta)$. With a positive
$\Delta\ge\max_j(h_j-l_j)$ take
$0\le g_j\le2^{19}(h_j-l_j)/\Delta$ by downward rounding and flooring.
The final lower bound on $G_i$ is
$\beta\Delta\,2^{-51}\sum_j b_{ij}^2g_j$.
All products use signed integers of at least 64 bits. The dot product
has magnitude at most $9\cdot2^{58}<2^{62}$. The nonnegative sum is at
most $1000\cdot2^{51}<2^{61}$. Large shifts return zero or saturate
at $2^{16}$ before shifting. The sum is split at bit 30 and recombined
in ball arithmetic. Any failed compression can be omitted. No dense
matrix of $n^2$ entries is stored.

## Secant inclusion for Student and linked

Center the weights at a dyadic $v$ and let
$\rho\ge\max_i|w_i/v_i-1|<1$. Evaluate $A,q_i,b$ at $v$ and put
$E=A(w)-A(v)$, $y_i=A^{-1}z_i$. Matrix order gives
$-\rho A\preceq E\preceq\rho A$. Expanding the inverse using
$1/(1+t)=1-t+t^2/(1+t)$ and applying the same identity to the total
weight gives, with $R=\rho^2/(1-\rho)$,

$$
 u_i(v)-u_i(w)
 = c\,y_i^\top E y_i-\frac{b^2}{c}\sum_j(w_j-v_j)+e_i,\qquad
 -q_i R\le e_i\le bR .
$$

The derivative of $-W$ on the entire radius interval is
$[k+\lambda(2-\lambda)]/(1+u)^2$, with $\lambda=0$ for Student.
The interval $[q_i/(1+\rho)-b/(1-\rho),q_i/(1-\rho)-b/(1+\rho)]$
intersected with the nonnegative half-line contains both radii and
the full segment. Enclose a mean-value slope $\sigma_i$ there. For
indices $r\ge s$ define

$$
 T_{(rs),i}=z_{ir}z_{is},\qquad
 U_{i,(rs)}=\sigma_i\left[
 c(2-\mathbf1_{r=s}) y_{ir}y_{is}
 -\mathbf1_{r=s=D} b^2/c\right].
$$

Thus $(I-UT)(w-v)=f$ with
$f_i=W(u_i(v))-v_i+\sigma_i e_i$. A verified interval inverse of
$I-TU$ encloses the correction $f+U(I-TU)^{-1}Tf$. Only this smaller
matrix is inverted. The resulting componentwise intervals are
intersected with the old ones. This argument uses necessary equations
for every stationary root in the incoming box. It requires no convergence
assumption on the trial iteration and no uniqueness hypothesis.

The sweep limits, width thresholds and shape filters only select work.
The ordinary branch uses the total-weight and radius bounds with
the certified posterior means of ordinary35.md. A joint geometry
Hessian refinement can subsequently tighten either branch.
