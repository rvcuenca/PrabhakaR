# Curvature of the ordinary profile in the squared alpha coordinate

The additional bound in `radial31.h` uses the coordinate
$\lambda=\alpha^2/2$. It applies to $d=5$, $1/2\le a\le2$,
$1/32\le r\le1$, $1/8\le\alpha\le5/16$. The argument below works
whenever the stated factor and resolvent conditions hold. The numeric
table covers only the displayed ranges. The method requires no estimated
geometry, stationarity premise, radius cutoff, or sampling of shape points.

## Multipliers at a fixed shape

Use $p=d/2$, $A=a+r$ and the scaled precision $T=S\exp(\alpha\psi(\alpha A))$
of ordinary-angle.md. The scale is absorbed by the free scatter. Write
$g(u)=E[T^p e^{-uT}]$ and $D=-T\partial_T$. With
$q_j=A+j/\alpha$, $w_j=j/(j+\alpha A)^2$, define
$$
 R_j=(q_j-D)^{-1}=\int_0^\infty e^{-q_j v}\exp(vD)\,dv,\qquad
 B=\sum_{j\ge1} w_j R_j .
$$
Operators on $g$ act inside the expectation on the radial function of
$T$. They commute. In particular, on the radial factor they can also be
written using $D=-p-u\partial_u$. The first log moment derivative with
respect to $\alpha$ acts as $-BD^2$. To see this, the compensated
multiplier in ordinary-angle.md at Mellin index $s$ contains
$$
 -\alpha^{-2}\sum_{j\ge1}j
 \int_0^\infty e^{-q_jv}(e^{-sv}-1+sv)\,dv
 =-\sum_{j\ge1} w_j\frac{s^2}{q_j+s}.
$$
Consequently $g_\alpha=-BD^2g$ and
$g_{\alpha\alpha}=B^2D^4g-(\partial_\alpha B)D^2g$.
Differentiation can use the vertical Mellin inversion argument in sharp.md,
or the ordinary moments directly at $u=0$. The derivative sums converge
locally on every fixed vertical line by the $j^{-2}$ bounds for
$w_j/(q_j+s)$ and its derivative, uniformly for $\Re s\ge0$ on
the parameter boxes here. The additional polynomial factors in $s$
are integrable against the vertical gamma decay.

The identity $jR_j^2/\alpha^2-R_j/\alpha=R_j^2(D-A)/\alpha$ gives
$$
 G=(\partial_\alpha B-B/\alpha)D^2
 =\sum_{j\ge1} w_j\left[
 \frac{R_j^2(D-A)D^2}{\alpha}
 -\frac{2A R_j D^2}{j+\alpha A}\right].
$$
Thus the loss obeys the exact formula
$$
 \alpha^2(-\log g)_{\lambda\lambda}
 = (BD^2g/g)^2 + Gg/g - B^2D^4g/g .
$$
The change of coordinate cancels the leading term in the derivative
of the resolvent at small $\alpha$.

## A positive power series and a triangular recurrence

Fix the shape at which the operators act. By PRUNE.md, (2), factor
$T=VZ$ with $Z\sim{\rm Beta}(m,b)$ independent of $V$,
$m=a+1$ and $1<b\le r+1/\alpha-1$. Different choices of $b$ are
allowed at different shapes, since all derivatives above were taken
before factoring $T$. Given $V$ put $x=uV$, $k=m+p$. Apart from
the positive factor $V^p E Z^p$ the conditional likelihood is
$$
 e^{-x}\sum_{i\ge0}P_i x^i/i!,\qquad P_i=(b)_i/(b+k)_i.
$$
This follows from expanding $e^{x(1-Z)}$ under the $p$th power tilt.
Represent an operator result by its coefficients relative to this
basis, so the unchanged sequence is $\mathbf 1$. In this paragraph
subscripts index sequences, not observations. Direct differentiation gives
$$
 (Df)_i=-(p+i)f_i+e_i f_{i-1},\qquad
 e_i=i\frac{k+b+i-1}{b+i-1},\qquad
 d_i=e_i-p-i=m-\frac{k(b-1)}{b+i-1}\le m.
$$
Terms multiplied by $e_0=0$ are set to zero. The sequence $v=R_j f$ has
$$
 v_i=\frac{f_i+e_i v_{i-1}}{q_j+p+i}.
$$
It is a convex combination of $f_i/(q_j-d_i)$ and $v_{i-1}$,
since $q_j>m$. In particular the operator is positive with supremum
norm at most $1/(q_j-m)$. The recurrence agrees with the shift integral.
Indeed a bounded relative sequence defines a smooth function on finite
$x$, the dilation acts by $e^{-pv}$ and $x\mapsto xe^{-v}$, and
integration by parts gives the resolvent equation. Absolute convergence
for the power series on bounded $x$ permits coefficient comparison.
A bounded relative sequence is dominated in absolute value by its norm
times the unmodified positive conditional likelihood. This permits
averaging in $V$. The finite derivatives used here have bounded relative
sequences by the formulas below, and the infinite sums converge in the
same norm. Equivalently, interchange with the initial expectation over
$T$ is justified by the radial polynomials times the exponential,
bounded in absolute value by a constant times $T^p$ for $u\ge0$.

Write $F=BD^2\mathbf 1$, $U=G\mathbf 1$, and $V_4=B^2D^4\mathbf 1$.
Each of the three ratios in the loss identity is an average of the
corresponding sequence using the **same** positive weights on the
multiplier and series index. Jensen's inequality gives
$$
 \alpha^2(-\log g)_{\lambda\lambda}
 \le\sup_{i\ge0}\{ F_i^2+U_i-(V_4)_i\}.
$$
This step retains the cancellation between first and second derivatives
within each coefficient. It bounds the actual smooth derivatives at
all radii, including zero.

## Covering both infinite indices

The generator in the audit evaluates $D^2\mathbf 1$,
$(D-A)D^2\mathbf 1$ and $D^4\mathbf 1$ as follows. For $0\le i<28$
use the exact polynomials $F_\ell(i)$ obtained after multiplying
$(D^\ell\mathbf1)_i$ by $\prod_{j=1}^\ell (b+i-j)$. Their recurrence is
$$
 F_0=1,\qquad F_{\ell+1}(i)=-(p+i)(b+i-\ell-1)F_\ell(i)
 +i(k+b+i-1) F_\ell(i-1).
$$
The selected $b$ has odd numerator on a denominator of 32, so the
finite divisions are nonzero. For all larger $i$, put $Z_0=1$ and
$$
 Z_\ell(i)=\prod_{j=1}^{\ell}
 \frac{(k+j-1)(b-j)}{b+i-j}.
$$
The bidiagonal formula gives $DZ_\ell=(m+\ell)Z_\ell-Z_{\ell+1}$.
Applying this rule up to order four gives the expressions in the audit.
Intervals cover all integer indices starting at 28, 34, 42, 52, 66, 88,
120, 170, 260, 450 and 900. The last interval includes infinity as a
limit of the reciprocal factors. Each block of a resolvent is enclosed
by the hull of the previous enclosure and the possible values of
$f_i/(q_j-d_i)$ on the block, by induction using the convex combination.

The generator retains $1\le j\le J=24$. Write $f_*=1-\alpha/(J+1)>0$,
$c=\alpha/(J f_*)$, and let $[f]$ denote any interval containing zero and
every entry of a sequence. For $j>J$, $w_j\le1/j$ and
$q_j-m\ge j f_*/\alpha$. Positivity and the operator norm bound imply
$$
 \sum_{j>J}w_j R_j f\in c[f],\qquad
 \sum_{j>J}w_j\left[
 \frac{R_j^2 g_0}{\alpha}-\frac{2A R_j f}{j+\alpha A}\right]
 \in\frac{c}{2J}\left(\frac{[g_0]}{f_*}-2A[f]\right)
$$
entry by entry, using $\sum_{j>J}j^{-2}\le1/J$ and
$\sum_{j>J}j^{-3}\le1/(2J^2)$. In the second inclusion use
$g_0=(D-A)D^2\mathbf1$, $f=D^2\mathbf1$. Apply the first inclusion at
both stages of $B^2D^4\mathbf1$.

## Table and application

The table has twelve $a$ intervals of width $1/8$ starting at $1/2$,
eight $r$ intervals of width $1/8$ starting at zero with the first
trimmed to $r\ge1/32$, and twelve $\alpha$ intervals of width $1/64$
starting at $1/8$. Every interval is closed. The generator further halves
each coordinate, yielding 9,216 subboxes. On each box use a lower endpoint
$L$ for $r+1/\alpha-1$ and take $b=\lfloor16L\rfloor/16-1/32$.
The generator checks $b>1$. It encloses elementary arithmetic by extending
the binary64 interval endpoints by one representable value in the outward
direction. The build requires IEEE binary64, nearest rounding, no fast
math and no fused contraction. Shape and interval endpoints used to
construct the grid are exactly representable. The upper bound over each
table cell is rounded up to units of $1/32$ and truncated below at zero.

For a knot pair $l<h$ take the maximum $H$ over intersecting table strips.
Use $H/l^2$ for the loss curvature in $\lambda$ and the total chord charge
$$
 \frac{nH}{8l^2}\left(\frac{h^2-l^2}{2}\right)^2.
$$
The code rounds the charge upward in Arb. It competes by minimum with
other charges only when using the common endpoint bounds and minimizing
each lower chord over its own interpolation fraction. The claim covers
that entire knot interval, so its minimum is valid on any subinterval.
Interpolation at a shared fraction of *different* coordinates would
require an additional proof. The profile argument of sharp.md applies
because the common scaled geometry covers the same free geometry set
at each shape.

## Independent checks

Run the accompanying Python audit against the extracted source directory.
It regenerates the polynomial expressions and interval table, compares
native charges to exact rational arithmetic, and challenges the result
with signed coefficient expansions. The signed check applies the
first and second derivatives of the original log Mellin transform to
the Taylor coefficients at $p+j$ and multiplies by $\exp(x)$ to recover
the positive basis. It uses 384-bit balls independently of the resolvent
recurrence. Those finite checks supplement the proof above.
