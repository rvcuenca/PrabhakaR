# Uniform stationary weights and attainment on the bounded prototype

Use the exact mean-one precision chart. For $p=d/2$, $M(s)=\mathbb E T^s$, $k=a+p$, write
\[
g_i(u)=\mathbb E[T^{p+i}e^{-uT}],\quad W_i=g_{i+1}/g_i,\quad W=W_0,\quad h=-\log g_0.
\]
Every shape below admits all nonnegative moments. Each $W_i$ is nonincreasing because its derivative equals the negative tilted variance.

## A single radial inequality on the full half-line

For every finite shape, all $u\ge0$ and every integer $i\ge0$,
\[
\boxed{\qquad \frac{k+i}{u+(k+i)/W_i(0)}\le W_i(u)\le W_i(0).\qquad}
\tag{1}
\]
Here is a proof including the constants. In the following formulas $s\ge0$, $x=a+s$ and $m$ denotes the mean of the unnormalized precision. For Student, linked, beta and ordinary laws, respectively, the inverse consecutive moment ratio is
\[
R(s)=\frac{M(s)}{M(s+1)}
=\begin{cases}
a/x,\\
m(1+cs)/[x(1+c+cs)],&m=a+ac,\\
m(x+\delta)/x,&m=a/(a+\delta),\\
m\Gamma(\delta+\alpha x+\alpha)/[x\Gamma(\delta+\alpha x)],
&m=a\Gamma(\delta+\alpha a)/\Gamma(\delta+\alpha a+\alpha).
\end{cases}
\]
It can always be written
\[
R(s)=b_*+\sum_{j\ge0} \frac{c_j}{x+j},\qquad b_*,c_j\ge0,
\tag{2}
\]
where the sum denotes a discrete measure on nonnegative real shifts and is finite in value. For Student use $c_0=a$. For linked set $J=1+1/c-a\ge1$, $c_0=m(J-1)/J$, $c_J=m/J$. For beta use $b_*=m,c_0=m\delta$. All unspecified coefficients vanish.

For ordinary let $0<\alpha<1$, $f(y)=\Gamma(y+\alpha)/\Gamma(y)$. Integration by parts, or integrating $1-t^y=y\int_t^1 r^{y-1}\,dr$ first, yields
\[
f(y)=\frac{\alpha}{\Gamma(1-\alpha)}
\int_0^1(1-t^y)t^{\alpha-1}(1-t)^{-1-\alpha}\,dt,\qquad y>0.
\]
In $f(\delta+\alpha x)-f(\delta)$ expand $(1-t)^{-1-\alpha}$ by its positive binomial series and integrate by monotone convergence. The result is (2) with
\[
c_0=mf(\delta),\quad
j_r=(\delta+\alpha+r)/\alpha,\quad
c_{j_r}=\frac{m\alpha}{\Gamma(1-\alpha)}
\frac{(1+\alpha)_r}{r!\,(\delta+\alpha+r)},\qquad r=0,1,\ldots .
\]
Indeed,
\[
x^{-1}\int_0^1(1-t^{\alpha x})t^{\delta+\alpha+r-1}\,dt
=1/[(\delta+\alpha+r)(x+j_r)].
\]

Since $R(0)=1$, the measure $b_*\delta_1+\sum_j c_j t^{a+j-1}\,dt$ on $(0,1]$ is a probability law for a variable $Y$. Let $T^\#$ be an independent size-biased precision. Then $YT^\#\overset{d}{=}T$, by Mellin transform uniqueness since their moments agree at each real $s>0$ on an open interval. Equivalently, tilt the law of the logarithm at an interior exponent and use uniqueness of the moment generating function there. For $K=k+i$, this gives
\[
g_i(u)=b_*g_{i+1}(u)+\sum_j c_j I_j(u),\qquad
I_j(u)=\int_0^1 t^{K+j-1}g_{i+1}(ut)\,dt.
\]
Apply $K+u\partial_u$. By integration by parts,
\[
(K+u\partial_u)I_j=g_{i+1}(u)-jI_j
\le \frac{K}{K+j}g_{i+1}(u),
\]
using $I_j\ge g_{i+1}(u)/(K+j)$. The atom contributes at most $K b_*g_{i+1}(u)$. Termwise differentiation on compact $u$-intervals is justified by the finite moments and $\sum_j c_j/(K+j)<\infty$. This avoids splitting a possibly divergent sum of individual boundary terms. Consequently
\[
K g_i(u)-u g_{i+1}(u)\le K R(p+i)g_{i+1}(u),
\]
which proves (1).

By positive covariance of $T^p$ and $T$, $W(0)\ge1$. Also $W(0)\le k/a$, because $xR(s)$ is nondecreasing by (2), and at $s=0$ equals $a$. For the Gaussian limit $W=1$. Put $k_0=p+1/2$. Uniformly on every bounded prototype box, including its entire $a=1/2$ boundary and the Gaussian point,
\[
\frac{k_0}{u+k_0}\le W(u)\le d+1,\quad
h(u)\ge h(0)+k_0\log(1+u/k_0).
\tag{3}
\]
For example $uW(u)>p+1/4$ for every $u\ge 4k_0^2$. The strict inequality follows by direct substitution. The theorem uses no grid of large arguments and no asymptotic truncation.

## An anchor for every stationary geometry

Set $z_i=(x_i^\top,1)^\top$, $M(v)=\sum_i v_i z_i z_i^\top/n$ and $q_i(v)=z_i^\top M(v)^{-1}z_i/2$. Assume full affine rank and $n>d+1$. For each row $j$ verify a strictly positive vector $v^{(j)}$ satisfying
\[
v_j^{(j)}\le \frac1{d+1},\qquad
v_i^{(j)}\{q_i(v^{(j)})+k_0\}< k_0\quad(i\ne j).
\tag{4}
\]
The condition is sufficient. Failure to exhibit such vectors is inconclusive.

At any stationary geometry let $u_i=(x_i-\mu)^\top\Omega^{-1}(x_i-\mu)/2$, $w_i=W(u_i)$, $\bar w=\sum_i w_i/n$. The usual weighted location and scatter equations imply $u_i=q_i(w)-1/(2\bar w)$, $\sum_i w_i u_i=np$. Summing (3) after multiplication by $u_i+k_0$ yields
\[
\bar w\ge 1/(d+1).
\]
Choose a row $j$ with $w_j\ge1/(d+1)$, and let $v=v^{(j)}$. If $t=\min_i w_i/v_i<1$, an attaining row $i\ne j$ satisfies $u_i\le q_i(w)\le q_i(v)/t$ by matrix order. Hence
\[
t v_i=w_i\ge\frac{t k_0}{q_i(v)+tk_0}>t v_i,
\]
a contradiction. Thus all stationary geometries lie in the single box
\[
L_i=\min_j v_i^{(j)}\le w_i\le d+1,\qquad
0\le u_i\le q_i(L),\qquad 1/(2\bar w)\le k_0.
\tag{5}
\]
On a cell where $W(0)\ge w_0\ge1$, the same argument applied to $w_i/w_0$ and $w_0u_i$ strengthens the lower endpoint to $w_0 L_i$ and the radius upper endpoint to $q_i(L)/w_0$.

## Uniform coercivity from the very same frames

For an arbitrary geometry choose $j$ minimizing $u_j$. This choice need not match the stationary anchor above. Put $v=v^{(j)}$, $r_i=v_iq_i(v)$, $\beta=u_j+1/2$. Since $\sum_i r_i=n k_0$, $r_i<k_0$ for $i\ne j$ by (4), and $\beta>0$, one obtains
\[
\frac n2\log\det\Omega\ge
\frac n2\log\det M(v)+\frac n2\log(2\beta)
+\sum_i r_i\log\frac{q_i(v)}{u_i+\beta}.
\tag{6}
\]
Indeed take $D(x,t)=(x-t\mu,t)$ and $B=M^{1/2}D^\top\operatorname{diag}(\Omega^{-1},2\beta)DM^{1/2}$. The unit vectors $e_i=M^{-1/2}z_i/\sqrt{2q_i}$ satisfy $\sum_i 2r_i e_i e_i^\top/n=I$. Apply $\log(e_i^\top B e_i)\ge e_i^\top(\log B)e_i$ in an eigenbasis of $B$, sum with these weights and use $\det D=1$.

The quantity $h(0)$ has a uniform finite lower bound by compactness and the displayed moment laws. Since $u_i+\beta\le2u_i+1/2\le 2k_0(1+u_i/k_0)$, (3) and (6) imply, for a constant $C_j$ independent of geometry and shape,
\[
F\ge C_j+\frac n2\log(2\beta)
+\sum_{i\ne j}(k_0-r_i)\log\frac{u_i+\beta}{u_j+\beta}.
\tag{7}
\]
Every term following $C_j$ is nonnegative. A finite sublevel therefore bounds $\beta$, then every $u_i$, uniformly in the finitely many choices of $j$. Positive empirical covariance and the radius bound $u_i\le R$ imply $0\prec S_X\preceq2R\Omega$. Since $h\ge h(0)$, the determinant is bounded above as well, hence both extreme eigenvalues are controlled. A bound on $\mu$ follows. Shape continuity of the moments gives weak continuity via the Mellin moment generating function of $\log T$ around zero, and higher moments give uniform integrability at all bounded radii. Thus each closed prototype box attains its minimum. This argument covers parameter sequences changing jointly with location and scatter.

## Reproduction and limitations

Run `OPENBLAS_NUM_THREADS=1 python uniform.py ROOT --out OUTPUT --bits 160 --seed 0` from the source directory. Here `ROOT` holds `A/` and `B/` data files. A nonzero seed permutes the input rows. NumPy proposes frames, and all final inequalities use Arb on exact binary64 inputs. The output stores frames, the input order, rowwise bounds, margins, times and replay checks. The higher-precision replay shares the implementation and arithmetic library. Each new shape search must also enclose the loss over its surviving boxes. A positive stationary bracket and a proof of attainment alone give no small objective gap.
