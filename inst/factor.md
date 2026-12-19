# A transport bound using the common beta factor

Write $p=d/2$, $k=a+p$, $A=a+r$ and $r=\delta/\alpha$.
The result applies at fixed $a,r>0$ across the entire range of alpha.
It sharpens the charge in transfer.md while leaving the permitted
locations and positive-definite scatters unrestricted.

## A posterior convexity bound

Suppose the precision $T=B_0 V$ contains a factor
$B_0\sim\operatorname{Beta}(a,r)$ independent of the positive variable
$V$. Take $u\ge0$ and use the posterior weighting $T^p e^{-uT}$.
Under this weighting set $Y=uT$ and $m=E_*Y$. Let $B$ have the law
of a $\operatorname{Beta}(k,r)$ variable divided by its own mean.
For $0\le w<1$,
$$
 E_* e^{wY}\ge E e^{w m B}.
$$
At $u=0$ this is equality. Otherwise condition on $V$ and expand
$e^{-uV B_0}=e^{-uV}\sum_{j\ge0}(uV)^j(1-B_0)^j/j!$.
The terms are nonnegative. Conditional on the resulting mixture component
and on $V$, $B_0$ has the $\operatorname{Beta}(k,r+j)$ law. Its normalized
version is distributed as $B$ times a separate mean-one factor,
a normalized $\operatorname{Beta}(k+r,j)$ variable for $j>0$ and the
constant one for $j=0$. Multiplying the beta moments proves this
factorization, with uniqueness on a bounded interval. Jensen first
averages out this additional factor at fixed component and then averages
the conditional means of $Y$, proving the inequality.

## A profile comparison

Let $T_0$ denote the ordinary precision at $\alpha_H$ and let $T_1$
be the thicker reference at $\alpha_L\le\alpha_H$, including the linked
case $\alpha_L=0$. The reference may alternatively be Student at $a$.
The factorization of $T_0$ used above follows from the independent beta
and power-tilted inverse stable representation. For clarity, let $S$
have Laplace transform $E e^{-zS}=e^{-z^{\alpha_H}}$ for $z\ge0$ and
$0<\alpha_H<1$. Then $Y_0=S^{-\alpha_H}$ has moments
$E Y_0^s=\Gamma(1+s)/\Gamma(1+\alpha_H s)$ for $s>0$, by the gamma
integral. Let $V_0$ have the law of $Y_0$ weighted by
$Y_0^A/E Y_0^A$, independently of $B_0$. The product has moments
$$
 E(B_0 V_0)^s=
 \frac{\Gamma(a+s)\Gamma(\alpha_H A)}
      {\Gamma(a)\Gamma(\alpha_H(A+s))}.
$$
This is precisely the unnormalized ordinary Mellin transform. Normalizing
to mean one divides $V_0$ by the mean of $B_0 V_0$ and leaves the beta
factor unchanged. At $\alpha_H=0$ take $V_0$ gamma with shape $A+1$ and
unit rate, giving the linked limit.

The nonnegative excess
measure $\nu$ is that in transfer.md, with the extra density $e^{-Av}/v$
added for a Student reference. Write $w=1-e^{-v}$.
Use the first $M+1$ terms of the moment series,
$$
 P_M(x)=\sum_{i=0}^M \frac{x^i}{i!}\frac{(k)_i}{(k+r)_i}
                   \left(\frac{k+r}{k}\right)^i,\qquad M\ge1.
$$
Then $P_M$ is convex for $x\ge0$ and $E_*e^{wY}\ge P_M(wm)$.
Define
$$
 q(v)=e^{-pv}P_M(pw),\qquad
 D(v)=e^{-pv}wP_M'(pw).
$$
Since $B$ has mean one its moments of orders at least one are at least
one. Its moments are also bounded above by $(k)_i/k^i$ term by term.
Thus
$$
 e^{-pv}\sum_{i=0}^M(pw)^i/i!\le q(v)
 \le e^{-pv}(1-pw/k)^{-k}\le 1.
$$
The last inequality follows from
$\log(1-pw/k)\ge(p/k)\log(1-w)$. The new charge does not exceed the
original order-$M$ price. At the origin $1-q=O(v^2)$ and
$D=v+O(v^2)$. Both $q$ and $D$ are bounded at infinity.

Use $T_\lambda=T_0Z_\lambda$ with independent positive multipliers
whose log Mellin transform is
$$
 \log E Z_\lambda^s=\lambda\int
       [e^{-sv}-1+s D(v)]\nu(dv),\qquad 0\le\lambda\le1.
$$
The construction in transfer.md applies since $D-w$ is integrable.
This changes the scale of the terminal precision by a deterministic
constant. The free scatter absorbs it exactly. The common beta factor is
present along the whole path. Set $g_\lambda(u)=E[T_\lambda^p e^{-uT_\lambda}]$.
Differentiation gives
$$
 \partial_\lambda\log g_\lambda(u)=
 \int [e^{-pv} E_*e^{wY}-1+(p-m)D(v)]\nu(dv)
 \ge -\int(1-q)\,d\nu .
$$
Indeed the tangent of $e^{-pv}P_M(wm)$ at $m=p$ is
$q(v)+(m-p)D(v)$. This inequality holds at every radius.

To justify differentiation take $u>0$ and use Mellin inversion on a
vertical line $0<\Re s<p$. The integrand is
$\Gamma(p-s)u^{s-p}E T_\lambda^s$ with the usual $1/(2\pi i)$ factor.
The absolute moment is bounded by the real moment uniformly along the
path. The integral of the absolute multiplier
$|e^{-sv}-1+sD|$ is bounded by a constant times $|s|+|s|^2$, by
$|e^{-sv}-1+sv|\le |s|^2v^2/2$ and integrability of $|D-v|$.
Vertical gamma decay justifies interchange. On $T^s$ the multiplier
acts as a rescaling $T\mapsto e^{-v}T$, minus identity, plus
$D T\partial_T$. Applying it to $T^p e^{-uT}$ gives the displayed
formula. At zero use the moment directly.

Summing the integrated result over all observations at a common geometry
and taking the infimum yields $J_H\ge J_{\rm ref}-n\int(1-q)\,d\nu$.
The derivatives of the minimizing geometry are never needed.

## Finite evaluation

Retain the functional from transfer.md with adjusted coefficients
$$
 c_i=\frac{p^i}{i!}\frac{(k)_i}{(k+r)_i}
                          \left(\frac{k+r}{k}\right)^i,
 \qquad b_j=(-1)^j\sum_{i=j}^M{ i\choose j}c_i.
$$
The first-order cancellations are unchanged. For fixed $(a,r)$ each
charge is a difference of the same linear functional of log gamma
evaluated at the two alpha endpoints. The linked-to-Student increment
uses the same coefficients on $-\log(A+s)$. For changes in $r$ these
coefficients generally differ between endpoints. Using the original
factor-free charge on that axis avoids subtracting mismatched functionals.


For a direct test using normalized moment differences $K(s)$ as in
transfer.md, the witness scale satisfies
$$
 \log c=\int(w-D)\,d\nu
 = K(p+1)-K(p)-
   \sum_{i=2}^M\frac{i c_i}{p}
      \sum_{j=0}^i(-1)^j\binom{i}{j}K(p+j).
$$
The drift change scales the terminal precision to $T_{\rm ref}/c$.
Thus the radial inequality tested in test_factor.py is
$c^{-p}g_{\rm ref}(u/c)\ge e^{-C}g_H(u)$ with $C=\int(1-q)\,d\nu$.
