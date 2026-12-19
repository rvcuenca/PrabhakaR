# A fourth-order stopping rule for strict geometry

This argument concerns the bounded Student, linked, beta and ordinary
families, with $1\le d\le8$. The Gaussian optimum has its own bounds.
Take a fixed shape in a strict sample. Let $f$ denote the total negative
log-likelihood in the geometry coordinates below. A **retained**
minimizer is a global minimizer for this fixed shape that belongs to
the cell being tested. The cell need not contain every minimizer.
An exclusion proves that none belongs to the cell. A lower price only
needs to hold at retained minimizers. In contrast, every upper price
must come from a feasible geometry, even if the cell contains no minimizer.

## Radius and displacement

Use the reference location and lower triangular factor $\mu_0,L_0$
of `cubic35.md`. Write $z_i=L_0^{-1}(x_i-\mu_0)$ in the appropriate
data coordinates. A displacement $x=(E,b)$ gives residuals
$(I+E)z_i-b$ and uses the Euclidean norm on the entries of the lower
triangular $E$ and the vector $b$. For $\lVert x\rVert\le1/2$ the new
factor $L_0(I+E)^{-1}$ has positive diagonal and the new location is
$\mu_0+L_0(I+E)^{-1}b$. The change to the total log determinant term
is $-n\sum_j\log(1+E_{jj})$.

Set $M=n2^{42}$. Choose a dyadic power $R\le2^{-13}$ with
$4\cdot512^2 M R^4\le\epsilon$. The rule applies once the reference
guarantees $\lVert x_*\rVert\le R$ for every retained minimizer $x_*$.
The sufficient tests of `cubic35.md` remain valid. In the triangular
chart use $2T\le R^2$ with the metric of `project35.md`. In the grouped
chart require relative half-width at most $R/[8(d+1)]$ and certify
the reference rounding bound there. A failed reference check has no
exclusion power.

## A derivative bound independent of the largest observation

Let $S$ be the mean-one precision, $p=d/2$, $k=a+p$ and
$g_j(u)=\mathbb E[S^{p+j}e^{-uS}]$, where $u$ is half the squared
residual norm. Put $W_j=g_{j+1}/g_j$. For $0\le j\le3$ we claim
$$
 (1+u)W_j(u)\le256 \qquad (u\ge0).
$$
By `UNIFORM.md`, $W_j$ is nonincreasing and
$W_j(0)\le(k+j)/a\le15$. It remains to bound $uW_j(u)$ by 224.
For Student the tilted precision has gamma shape $k+j$ and rate at
least $u$. The linked precision is a mixture of two adjacent gamma
laws. After the power tilt and exponential tilt their shapes are
$k+j,k+j+1$ and both rates are at least $u$. This proves the claim for
these two families, including the trivial case $u=0$.

For ordinary and beta write $S=VY^\alpha$ with
$Y\sim\operatorname{Beta}(\alpha a,\delta)$ independent of $V>0$.
The representation in `latent36.md` absorbs the mean normalization in
$V$, and $\alpha=1$ gives the beta face. Under the tilt defining $W_j$
and conditional on $V$, the density of $r=Y^\alpha$ is proportional to
$$
 r^{K-1}e^{-tr}B(r),\qquad B(r)=(1-r^{1/\alpha})^{\delta-1},
 \quad 0<r<1,\quad t=uV,\quad 1\le K=k+j\le39 .
$$
For $t\le224$ the conditional expectation of $tr$ is at most 224.
For $t>224$ and $\delta\ge1$ the weight $B$ extended by zero above 1
is nonincreasing. Its covariance with $r$ under the gamma law of shape
$K$ and rate $t$ is nonpositive, so the conditional expectation is at
most $K$.

Suppose $t>224$ and $1/32\le\delta<1$. We have
$1\le B(r)\le(1-r)^{\delta-1}$. On $r\le3/4$ this gives $B(r)\le4$.
Using just the unweighted integral over that range in the denominator
bounds the contribution there by $4K$, by truncation of the gamma law.
On the upper range the numerator is at most $32t e^{-3t/4}$ because
$r^K\le1$ and the integral of $(1-r)^{\delta-1}$ is $1/\delta$.
The denominator on $0<r\le1/4$ alone is at least
$e^{-t/4}4^{-K}/K$. The upper contribution is thus at most
$$
 32\cdot39\cdot4^{39}t e^{-t/2}<1 .
$$
Indeed $t e^{-t/2}$ decreases there and $e^{112}>2^{112}$.
Consequently $4K+1<224$ suffices. Averaging the conditional inequalities
under the tilted law proves the claim.

Write $m_j=g_j/g_0$. The product of consecutive ratios gives
$m_j\le[256/(1+u)]^j$ for $1\le j\le4$. The first four derivatives
of $h=-\log g_0$ are the mean, negative variance, third central moment
and negative fourth cumulant of the tilted precision. Hence
$$
 h' = m_1,\qquad -m_2\le h''\le0,\qquad
 |h'''|\le2m_3,\qquad |h''''|\le3m_4.
$$
For the last bound, the central fourth moment is between zero and
$2m_4$ since $|s-\mu|^4\le s^4+\mu^4$ for nonnegative $s,\mu$.
Three times the squared variance lies in $[0,3m_4]$. Finite moments
justify the derivatives, including at zero by one-sided limits.

For a unit displacement direction at $\lVert x\rVert\le1/2$, the
residual derivative has norm at most $\sqrt{1+\lVert z_i\rVert^2}$.
The augmented residual with last coordinate 1 has norm at least
$\sqrt{1+\lVert z_i\rVert^2}/2$ by the triangle inequality. Thus
$|u'|\le4(1+u)$, $|u''|\le8(1+u)$ and $u'''=0$.
The fourth directional derivative of the row loss is
$h''''(u')^4+6h'''(u')^2u''+3h''(u'')^2$, where the derivatives
of $h$ are evaluated at $u$. The log determinant contributes at most
$96n$ in absolute value because the fourth powers of the diagonal
direction entries sum to at most one. The resulting bound is
$$
 |D^4 f[x][v,v,v,v]|\le
 n\left(96+768\cdot256^4+1536\cdot256^3+192\cdot256^2\right)
 < M,\qquad \lVert v\rVert=1 .
$$
Likewise $D^2 f[x][v,v]\le n(4+8\cdot256)<M/256$ using $h''\le0$.
These estimates need no positive lower bound on the minimizing Hessian.

## One correction

Assume a retained minimizer $x_*$ exists. Subtract its unknown value
and write $F=f-f(x_*)$. Then $F\ge0$ throughout the radius-$1/2$ ball
and $F(x_*)=0$, $\nabla F(x_*)=0$. This use of global optimality is
essential. A stationary point alone would not give these inequalities.
Suppose the current displacement $y$ obeys
$$
 \lVert y\rVert\le2R,\qquad F_0=F(y)\le\Delta=M R^4 s^2,
 \qquad s\ge256,\quad sR\le1/16 .
$$
Set $g=\nabla f(y)$, $H=\nabla^2 f(y)$, $\tau=M R^2s$ and
$P=H+128\tau I$. At $y\pm\sqrt{s}R v$ for a unit $v$, the sum of the
two Taylor expansions is nonnegative, so
$$
 v^\top H v\ge-2\Delta/(sR^2)-M s R^2/12
 =-(2+1/12)\tau .
$$
Thus $P\succ125\tau I$. Define
$$
 Q(z)=F_0+g^\top(z-y)+(z-y)^\top H(z-y)/2+64\tau\lVert z\rVert^2.
$$
Its unconstrained minimizer $z_0$ solves $Pz_0=Hy-g$. This equation
does not use the unknown subtracted constant.

For $\lVert z\rVert\le2R$, put $d_0=z-y$ and expand
$$
 F(y+t d_0)=F_0+A t+B t^2+C t^3+e(t),\qquad
 |e(t)|\le11\Delta t^4/s^2,\qquad |e'(1)|\le43\Delta/s^2 .
$$
Indeed $\lVert d_0\rVert\le4R$ and $2R+4sR<1/2$, so the bounds
hold for $|t|\le s$. Nonnegativity at $\pm s$ gives
$$
 |C|\le F_0/s^3+B/s+|A|/s^2+11\Delta/s.                         \tag{1}
$$

First take $z=x_*$. The zero value and derivative at $t=1$ imply
$B=F_0-2C+e(1)-e'(1)$ and $A=-2F_0+C-2e(1)+e'(1)$. Substitution into
(1) yields
$$
 (1-2/s-1/s^2)|C|\le
 (12+2/s+55/s^2+65/s^3)\Delta/s .
$$
Therefore $|C|\le13\Delta/s$ and
$Q(x_*)\le(64+13+11/s)\Delta/s<78\Delta/s$.

Now take any $\lVert z\rVert\le2R$ with $Q(z)\le80\Delta/s$.
Then $B\le80\Delta/s+|A|$. Nonnegativity at $\pm1/2$ yields
$$
 |A|\le 2\Delta+B/2+|C|/4+11\Delta/(8s^2).
$$
It follows that $B$ and $|A|$ are each at most $5\Delta+|C|/2$.
Equation (1) gives
$$
 (1-1/(2s)-1/(2s^2))|C|
 \le(16+5/s+1/s^2)\Delta/s ,
$$
so $|C|\le17\Delta/s$. In particular
$$
 F(z)+64\tau\lVert z\rVert^2\le(80+17+11/s)\Delta/s<98\Delta/s.
                                                               \tag{2}
$$
This forces $\lVert z\rVert<1.24R$ because $\Delta/s=\tau R^2$.
The entire segment from $x_*$ to $z_0$ satisfies $Q\le Q(x_*)$
by convexity. If it met the sphere of radius $2R$, (2) at the
intersection would contradict its norm. Thus $z_0$ lies inside that
sphere, and (2) also applies to $z_0$.

A rounded point $y_+$ of norm at most $2R$ suffices if
$\lVert P y_+-(Hy-g)\rVert\le\tau R$. Completing the square gives
$$
 Q(y_+)-Q(z_0)\le (\tau R)^2/(250\tau)=\Delta/(250s).
$$
Hence $Q(y_+)<80\Delta/s$ and $F(y_+)<98\Delta/s$ by (2).

## Iteration and ball arithmetic

Begin at $y=0$, $s=1/(16R)\ge512$. Taylor expansion from $x_*$
with the upper Hessian bound gives $F(0)\le M R^2/512\le\Delta$.
While $s>512$, apply the correction above and replace $s$ by the
smallest dyadic power at least $\sqrt{128s}$. This is at most $s/2$
for the dyadic values in the loop. Its square is at least $128s$,
so (2) preserves the assumed gap bound. The final displacement satisfies
$$
 f(y)-f(x_*)\le512^2 M R^4\le\epsilon/4 .
$$
The number of corrections grows at most as
$O(1+\log\log(1/R))$ because the binary exponent is updated to
$\lceil(7+\log_2s)/2\rceil$.

The implementation encloses each system over the full shape box.
Write $m=d(d+3)/2$ for its matrix order. A verified strict inequality
$|\det P|<(64\tau)^m$ excludes a retained minimizer because such a
minimizer would imply $P\succ125\tau I$. If the inverse succeeds, a
verified lower bound $\lVert z_0\rVert>3R/2$ throughout also excludes.
Otherwise use a common dyadic trial $y_+$ only after verifying its norm
and its residual bound throughout the box. A failed trial or unresolved
inverse gives no exclusion. All the implications hold pointwise in each
shape that could have a retained minimizer.

At the last accepted dyadic displacement, enclose the actual loss over
the shape box by $[l,h]$. Use $l-512^2 M R^4$ for the lower price and
$h$ for the feasible upper price at the nominal shape. The exact
triangular reconstruction of `cubic35.md` returns the same geometry.
No lower bound on a different shape cell follows from this one.

## Consistency and depth

At a fixed target the correction count is finite. Along a nested
unresolved path the shape widths shrink and working precision increases.
The radial enclosures of `cubic35.md` are consistent for the loss, score
and Hessian. The accepted displacements stay in a compact set. At each
stage take a convergent subsequence of reference points, shapes and
previous displacements if needed. If the limiting determinant is below
the positive exclusion threshold in magnitude, the determinant test
eventually succeeds. At or above the threshold the limiting system is
nonsingular, so the verified inverse eventually succeeds. A limiting
solution norm strictly above $3R/2$ gives exclusion. At or below $3R/2$
the midpoint satisfies the $2R$ norm bound and its residual tends to
zero, strictly below the positive allowance. These overlapping tests
preclude an infinite sequence of inconclusive attempts at any stage.
The limiting price width is at most $\epsilon/4$, strictly inside the
retirement tolerance $\epsilon/2$.

For strict data the geometric box constants and positive weight floor
are independent of the target. Taking the largest permitted dyadic
power gives $\log_2(1/R)=\tfrac14\log_2(1/\epsilon)+O_X(1)$. The
greedy metric argument of `project35.md` and the grouped relative
halving argument of `cubic35.md` therefore give a bound of
$$
 \frac{q}{4}\log_2(1/\epsilon)+O_X(1),
 \qquad q=\min\{\text{number of distinct rows},d(d+3)/2\},
$$
on geometry splits along one path as $\epsilon\downarrow0$. Earlier
valid stopping tests may terminate the path sooner. This statement
does not bound shape subdivisions, the total tree size or elapsed time.
Critical dispersion retains the separate clipping argument. The
conclusion assumes sufficient precision and resources as in
`completion34.md`.

## Critical dispersion with the original clipping allowance

The critical version retains the clipping argument of `completion33.md`
and `completion34.md`. Its reference point need not be stationary for
the unrestricted physical loss. This section replaces that assumption
in the correction proof above.

At the fixed shape, let $f_{\inf}$ be the unrestricted geometry infimum.
There is a minimizer of the clipped dual on its compact weight cube.
Choose the projected minimizing weights as in `completion34.md` and
form their weighted mean and scatter. The physical loss there is at
most the clipped dual value by the Gaussian tangent representation.
The clipping estimate therefore gives
$$
 F=f-f_{\inf}\ge0,\qquad F(x_*)\le E_c\le\epsilon/8 ,
$$
where $x_*$ is the displacement of this geometry and $E_c$ is the
recorded clipping allowance. Here a retained point means such a
clipped minimizing geometry in the cell. The triangular metric bound
with the scalar scatter floor and the grouped relative-width bound
remain valid. Both use the weighted Gaussian comparison, including
$\bar w\ge1/(d+1)$, for the projected weights. No unprojected
stationarity or attainment of $f_{\inf}$ is required.

Take a dyadic power $R\le2^{-14}$ with
$4\cdot512^2 M R^4\le\epsilon$. Normalize the fourth derivative bound
upward to
$$
 M'=\frac{\epsilon}{4\cdot512^2 R^4}\ge M .
$$
For this section use $\Delta=M'R^4s^2$, $\tau=M'R^2s$, and start at
$s_0=1/(16R)\ge1024$. At every correction $s\ge1024$, so
$$
 E_c\le128\Delta/s\le\Delta/8 .
$$
The earlier upper Hessian estimate $n(4+8\cdot256)$ is below $M'/1024$.
Expanding at $x_*$ toward 0 and $2x_*$, the linear terms cancel, giving
$$
 F(0)\le F(0)+F(2x_*)\le 2E_c+M'R^2/1024\le\Delta_0/2,
 \qquad \Delta_0=M'R^4s_0^2 .
$$
The same Taylor bounds, (1), the inequality at $\pm1/2$ and the
positivity test $P\succ125\tau I$ thus apply whenever $F(y)\le\Delta$.

For $z=x_*$ we now have only
$A+B\le E_c+|C|+11\Delta/s^2$. Substituting
$|A|\le2\Delta+B/2+|C|/4+11\Delta/(8s^2)$ gives
$$
 B\le 4.3\Delta+2.5|C|,\qquad
 |A|\le4.3\Delta+1.5|C| .
$$
In (1) this implies
$$
 (1-2.5/s-1.5/s^2)|C|
 \le (15.3+4.3/s+1/s^2)\Delta/s ,
$$
so $|C|\le17\Delta/s$ and
$Q(x_*)\le(128+17+11/s+64)\Delta/s<210\Delta/s$.

For $\lVert z\rVert\le2R$ and $Q(z)\le211\Delta/s$ we have
$B\le211\Delta/s+|A|$. The inequality at $\pm1/2$ again gives
$B,|A|\le5\Delta+|C|/2$. Thus $|C|\le17\Delta/s$ and
$$
 F(z)+64\tau\lVert z\rVert^2
 \le(211+17+11/s)\Delta/s<229\Delta/s .
$$
Hence $\lVert z\rVert<1.90R$. The segment argument gives this bound
also for $z_0$. The same verified residual at a trial $y_+$ of norm
at most $2R$ gives $Q(y_+)<211\Delta/s$. Therefore
$F(y_+)<229\Delta/s$. The determinant threshold stays unchanged.
Use $31R/16$ for the inverse solution norm exclusion threshold,
strictly between $1.90R$ and $2R$.

Replace $s$ after each correction by the smallest dyadic power at least
$\sqrt{256s}$ and stop at 512. For dyadic $s\ge1024$ this reduces the
exponent by at least one and gives
$\Delta_{\rm new}\ge256\Delta/s$. Consequently the induction holds
and the final error is at most $512^2 M'R^4=\epsilon/4$. Subtracting
this amount from the lower endpoint of the final loss enclosure
already includes the effect of clipping. The actual upper endpoint
remains a feasible price. The same overlapping tests prove eventual
resolution at a fixed positive target.

For a fresh critical cover, let $D=d+1$ and let $q$ denote the geometry
dimension as above. For fixed data the positive dyadic floor from
`completion33.md` is of order $\epsilon^D$ as $\epsilon\downarrow0$.
Thus the grouped exponent span is $O_X(1+\log(1/\epsilon))$. Its
initial exponent bisections need only
$O_X(1+\log\log(1/\epsilon))$ splits. With the largest permitted dyadic
radius, the grouped geometry depth on a single path is at most
$$
 \frac q4\log_2(1/\epsilon)+O_X(1+\log\log(1/\epsilon)).
$$
In the triangular chart, the scalar inverse metric may grow as
$O_X(\epsilon^{-D})$. With bounded initial widths the sufficient
coordinate scale is proportional to $R\epsilon^{D/2}$. The resulting
upper bound on the geometry depth of a path is
$$
 q\left(\frac D2+\frac14\right)\log_2(1/\epsilon)+O_X(1).
$$
The extra term accounts for the loss of a target-independent scatter
floor. These asymptotic statements apply to the respective charts at
a fixed target per search, without counting restarts, shape splits
or the number of other paths.
