# Linked weight contraction and region bounds

Use the strict-sample assumptions, raw coordinates, total weight equations
and ball conventions of enclose35.md. Put $c=n/2$, $k=a+d/2$,
$e=v k/[(1-v)a]$, $s_i=1/(1+u_i)$ and
$\lambda_i=e s_i/(1+e s_i)$. The raw weight is
$w_i=s_i(k+\lambda_i)$. Since $\bar w=a+\bar\lambda\ge1/2$,
$b=c/\sum_i w_i\le1$. Hence at a minimizing geometry
$$
 w_i q_i(w)=k+\lambda_i-(1-b)w_i\le H_i,
 \qquad H_i=k_{\rm hi}+\lambda_{i,\rm hi}.
$$
Here $q_i(w)=c z_i^\top A(w)^{-1}z_i$ for the augmented design.
Suppose $w\le h$, $H_i<c$ and $r_i=c/q_i(h)-h_i>0$.
Replacing just $h_i$ by $w_i$ preserves positive definiteness.
The rank-one inverse formula and matrix order give
$q_i(w)\ge c/(r_i+w_i)$. Combining the two inequalities yields
$$
 w_i\le H_i r_i/(c-H_i).
$$
This is used only on the first four sweeps, with positive denominator
and remainder certified. There is no division by an unverified pivot.

For the restricted tangent fallback the unique positive inverse of
$w=s(k+es/(1+es))$ is the positive root of
$e(k+1)s^2+(k-ew)s-w=0$. The derivative of the forward map is positive.
Use the rationalized root when $k-ew>0$, the ordinary root otherwise,
then intersect with the original interval in linked36.md.

If the relative width is near one, a large proportional improvement in
its complement can look negligible. The stopping heuristic also tests
that complement. Unresolved comparisons leave the fixed iteration cap
in force. The integer product enclosure of enclose35.md uses reciprocal
column scalings derived from the weight floors. These change resolution,
while the outward errors and all verification inequalities still apply.

For a bounded linked rectangle, each child is priced over all relevant
geometries. The parent bound is inherited. Commit the split only when
both child prices succeed. The minimum of the live lower bounds is
valid over the rectangle and the best feasible price gives an upper
bound. Choosing the next cell, precision and split axis is heuristic.
An inconclusive test cannot remove the parent. A promoted completion
record can use the same lower bound at all linked descendants of the
original root. Upper prices always describe one feasible point.
