# A uniform five-family floor with mandatory precision factors

This calculation addresses the complete closed bounded prototype. It measures provable exclusions and retains an explicit floor everywhere, including the unexcluded regions. All excluded volumes below refer to ordinary Euclidean volume in the declared coordinates (linked uses $(a,ac)$), not to a probability or a fraction of the optimizer runtime. The proof does not assume a shape mesh is representative.

## 1. A reference floor

Let $T$ be the mean-one precision, $p=d/2$, $g(u)=\mathbb E[T^p e^{-uT}]$. Write $J(A)$ for the global Student minimum at shape $A$ and let
\[
C(A)=-p+(A+p)\log(A+p)-A\log A+\log\Gamma(A)-\log\Gamma(A+p).
\]
For every non-Gaussian shape with $a\ge A$, there is a positive independent mean-one multiplier $D$ such that $TD$ is Gamma with shape and rate $A$. To check this directly first produce a unit-rate gamma at $a$, up to a deterministic scale. For ordinary and beta multiply by an independent $\operatorname{Gamma}(\alpha a+\delta,1)^\alpha$ with $\alpha=1$ for beta. For linked multiply by an independent $\operatorname{Beta}(1/c,1)$, whose moment $1/(1+cs)$ cancels the linked factor. Student requires only rescaling. Then multiply by an independent $\operatorname{Beta}(A,a-A)$ when $A<a$, and normalize the result. These identities follow from the Mellin moments on a neighborhood of zero.

Put $\lambda=A(p-u)/(A+p)$, so $u+\lambda=p(A+u)/(A+p)>0$ and $\lambda<A$. Jensen gives
\[
\mathbb E e^{\lambda T}\le \mathbb E e^{\lambda TD}=
(1-\lambda/A)^{-A}.
\]
An improvement arises when the shape family forces $T=QZ$ with $Q,Z$ positive and independent. For $x\ge0$ and $y>-x$ with $M(y)=\mathbb E e^{yZ}<\infty$, define
\[
R_Z(x,y)= (e/p)^p(x+y)^p
\frac{\mathbb E[Z^p e^{-xZ}]}{M(y)}.
\]
This ratio is at most one by pointwise maximization of $t^pe^{-t}$. Suppose $R_Z\le e^{-D_Z}$ uniformly. Taking $x=uQ$, $y=\lambda Q$ conditionally, and then using Jensen above, yields
\[
g(u)\le e^{-D_Z-p}\left(\frac{A+p}{A+u}\right)^{A+p}
= e^{C(A)-D_Z}g_{\mathrm{Student},A}(u).
\]
Finiteness of the conditional exponential moment holds almost surely by the Jensen bound. Thus, for every location and positive-definite scatter,
\[
\boxed{\quad F\ge J(A)-nC(A)+nD_Z.\quad} \tag{1}
\]
On a slab $l\le a\le B$ use the largest available proved value of $J(A)-nC(A)$ for $A\le l$. Choices of $A$ and $Z$ need not coincide. The two product decompositions are applied separately.

## 2. Which factors are compulsory?

For Student take $Z\sim\operatorname{Gamma}(B,1)$. The independent remainder includes a beta multiplier to reduce $B$ to $a$. For linked take $Z\sim\operatorname{Gamma}(B+1,1)$ and first reduce to shape $a+1$. An independent multiplier equal to one with probability $ac$ and distributed as $\operatorname{Beta}(a,1)$ otherwise gives the required gamma mixture. For $Z\sim\operatorname{Gamma}(b,1)$ direct substitution, followed by maximization of $t^p(1-t)^b$ at $t=p/(p+b)$ with $t=(x+y)/(1+x)$, gives $D_Z=C(b)$.

For beta and ordinary set $r=\delta/\alpha$, using $\alpha=1$ for beta. Any of the following beta factors is valid whenever its stated inequality holds and its second parameter is positive.
\[
\begin{aligned}
Z&\sim\operatorname{Beta}(B,h),& h&\le r,\\
Z&\sim\operatorname{Beta}(B+1,g),& g&\le r+1/\alpha-1 .
\end{aligned} \tag{2}
\]
For a proof, the log Mellin moment of the raw precision, up to a linear term in $s$, is
\[
\int_0^\infty (e^{-st}-1+st) K(t)\,\frac{dt}{t},
\qquad
K(t)=\frac{e^{-at}}{1-e^{-t}}-\frac{e^{-(a+r)t}}{1-e^{-t/\alpha}} .
\]
Indeed differentiating twice in $s$ gives the usual trigamma integral, obtained by summing the positive geometric series for $1/(1-e^{-t})$. Both sides agree at zero and a deterministic scale absorbs the first derivative. For a beta variable with parameters $b,h$, the corresponding function is $K_{b,h}(t)=e^{-bt}(1-e^{-ht})/(1-e^{-t})$. Now
\[
K(t)=K_{a,r}(t)+
\frac{e^{-(a+r+1)t}(1-e^{-(1/\alpha-1)t})}
{(1-e^{-t})(1-e^{-t/\alpha})}.
\]
The first term dominates $K_{B,h}$ for $h\le r$. For the second line of (2) bound the first term below by $K_{a+1,r}$ and the remainder below by $K_{a+r+1,1/\alpha-1}$, interpreting the latter as zero when $\alpha=1$. Their sum is $K_{a+1,r+1/\alpha-1}$.

A nonnegative difference of these kernels really does define an independent remainder. On each finite interval bounded away from zero, use a compensated sum of negative Poisson jumps with intensity $(K-K_{b,h})\,dt/t$. Independent contributions converge in mean square as the intervals exhaust the half-line, since the integral of $t^2$ times that intensity is finite. Their exponential moments at $2s$ are bounded for fixed $s\ge0$ by the full integral formula, so the moments at $s$ pass to the limit by uniform integrability. Exponentiate and rescale. Mellin uniqueness then gives the asserted product law.

## 3. An explicit sharp upper bound on the beta ratio

Let $Z\sim\operatorname{Beta}(b,h)$ with $b,h>0$. For a given $x\ge0$ the maximizing $y=y(x)$ is the unique solution of
\[
(x+y)\mu(y)=p,\qquad \mu(y)=M'(y)/M(y).
\]
The left side increases from zero to infinity because $\mu>0$ and $\mu'$ is the strictly positive tilted variance. Define
\[
\nu(x)=\frac{\mathbb E[Z^{p+1}e^{-xZ}]}{\mathbb E[Z^p e^{-xZ}]},\quad
V=\mu'(y)>0,\quad U=-\nu'(x)>0 .
\]
The derivative of the maximized log ratio in $x$ is $\mu(y)-\nu(x)$. The supremum of the maximized ratio occurs at an endpoint, $x=0$ or $x\to\infty$.

For a tilted $\operatorname{Beta}(b,h)$ with tilt $y$, integration by parts gives
\[
y(\mu-\mu^2-V)=(b+h)\mu-b .
\]
For $\nu$ replace $y,b,V$ by $-x,b+p,U$. At zero, $y>0$ and $y\mu=p$, so $(b+h+p)\mu=b+p-yV<b+p$. Hence $E=\nu-\mu$ starts strictly positive. At any later zero of $E$, subtracting the two identities gives $xU+yV=0$. Implicit differentiation of the maximizing equation now gives, at that zero,
\[
E'(x)=\frac{pV(\mu+yV)}{x(\mu^2+pV)}.
\]
The factor $\mu+yV$ is positive for $y\ge0$. For $y=-t<0$ it is $H'(t)$ with $H(t)=t\mu(-t)$. The same integration by parts identity implies
\[
tH'=H(H+1-b-h)+(b-H)t .
\]
Initially $H'>0$. At a zero of $H'$ one has $tH''=b-H$. Equality $H=b$ there would force $h=1$, in which case uniqueness for the differential equation on $t>0$ forbids contact with the constant solution $H=b$. A first zero must therefore occur at $H>b$. Reaching this value from below requires $h<1$, since at $H=b$ the derivative has sign $1-h$. In this case the trajectory cannot subsequently cross $b$ downwards, so every stationary point is a strict maximum. There is at most one.

As $x$ increases, $y(x)$ decreases strictly. While $\mu+yV>0$, the function $E$ cannot first cross zero from above. After $\mu+yV<0$, every zero crosses from above to below. At the possible single transition the maximized ratio is decreasing immediately to the left. Thus there is no interior maximum exceeding the two endpoint values.

At infinity, $y\to-\infty$, $(-y)\mu(y)\to b$ and $(-y)/x\to b/(b+p)$. The beta integrals give $M(-t)\sim\Gamma(b+h)t^{-b}/\Gamma(h)$ and $\mathbb E Z^p e^{-xZ}\sim\Gamma(b+h)\Gamma(b+p)x^{-b-p}/[\Gamma(b)\Gamma(h)]$. These follow by scaling the integration variable near zero and bounding the integral on $[1/2,1]$ exponentially. Thus the limiting ratio is $e^{-C(b)}$.

At zero, for any $v\ge0$ use the supporting line to $\log M$ at $v$. Maximizing $p\log y-y\mu(v)$ for $y>0$ gives the following usable deficit, with $m_p=\mathbb E Z^p$:
\[
D_Z=\max\left\{0,\min\left[C(b),\ p\log\mu(v)+\log M(v)-v\mu(v)-\log m_p\right]\right\}. \tag{3}
\]
The code uses the dyadic midpoint of a ball for $v=p(b+h+p)/(b+p)$ as a proposal. The direction of the bound holds for every such proposal. For the positive series of $M(v)$ the terms are $t_j=v^j(b)_j/[j!(b+h)_j]$. For $M'(v)$ they are $t_j(b+j)/(b+h+j)$. After term $j$, both remainders are bounded above by $t_j q/(1-q)$ once $q=v/(j+1)<1$. All final scalar operations use Arb.

## 4. Coverage, exclusions and reproduction

The prototype has $a\in[1/2,32]$, $\delta\in[1/32,32]$, $\alpha\in[1/8,31/32]$ for ordinary and $\alpha=1$ for beta. For the unconditional lower bounds take $h=1/32$ for beta or $1/31$ for ordinary. Gaussian has its exact sample covariance solution, evaluated with Arb. Student reference floors use the preceding determinant and Cauchy calculations in the supplied student modules.

The separate cut test uses the previous 9026 upper endpoints in the reference CSV, checked against their matching RDS digests. Their role is to set the threshold $U-0.01$. They supply no optimizer geometry or information needed by the unconditional floors. The code only uses a cut after verifying its lower bound. It needs no assumption of monotonicity for the numerical search. Once a value $h$ or $g$ works, (2) applies throughout the corresponding sector. The union in the ordinary box is
\[
\delta\ge h\alpha \quad\text{or}\quad \delta\ge(g+1)\alpha-1.
\]
The area in each slab is integrated by splitting at exact rational line intersections. Missing cuts remove nothing. A zero cut means the base inequality alone already removes that sector. Ratios are exact in JSON. In the summary CSV percentages are rounded down to hundredths and comparison gaps up to millionths. Unconditional floors are rounded down to binary64. Independent shape limits or an unbounded sharp-guard problem are outside this calculation.

Run the script with the benchmark directory as its first argument and a fresh path after --out, optionally supplying --steps 16, --seed and --bits. Only the original matrix is used by the floor solver. A nonzero seed permutes observations. Repeated precision runs use the same arithmetic library and the same proof. Any uncertainty or disagreement with the reference aborts the run.
