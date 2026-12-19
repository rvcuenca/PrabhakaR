# Ordinary likelihood over the full bounded prototype

The search uses a closed superset in (a,r,alpha), with r=delta/alpha.
The starting rectangle is [1/2,32] times [1/32,256], and each column
covers 1/8 through 31/32 in alpha. This contains every physical point
because 1/31 <= r <= 256. Some interpolation vertices are outside the
physical domain. Their prices are never used as feasible upper bounds.
All profile floors in a column concern every real location and every
positive-definite scatter. The pinned frames in UNIFORM.md and the
tail argument apply unchanged to each such ordinary shape.

## What is computed once per column

At fixed (a,r) let A=a+r. A new column starts with the six alpha
knots 1/8, 3/8, 5/8, 13/16, 15/16 and 31/32. For the order-eight
coefficients b_j in factor.md write
$$
 H(F)=F(0)-\sum_{j=0}^8 b_j F(p+j),\quad
 D_t(A)=H(s\mapsto\log\Gamma(1+t(A+s))),\quad
 D_0^*(A)=H(s\mapsto-\log(A+s)).
$$
The gamma recurrence and the vanishing constant and linear terms give
$H(\log\Gamma(t(A+s)))=D_t(A)+D_0^*(A)$.
Here and below a charge is multiplied by the observation count.

1. A Student floor at a transfers to a knot t by subtracting
   $n(D_t+D_0^*)$. The missing independent multiplier is a scaled
   Gamma(tA,1) raised to t, with Levy density
   $e^{-Av}/(v(1-e^{-v/t}))$. The proof of transfer.md is identical,
   including convergence near zero.
2. For $1/128\le a/A\le127/128$ a verified linked profile uses the
   exact mixture probability a/A enclosed in an Arb ball. Its charge
   is $nD_t$. The binary proposal affects only the iteration cap.
3. BETA-COMPARISON.md gives an induced beta shape and a normalization
   correction. Use the full beta floor only if the enclosure of that
   shape is inside [1/32,32]. If $s=t(A+p)$ the effective shape is
   $1/[\Gamma(s+2t)\Gamma(s)/\Gamma(s+t)^2-1]-a-p$.
4. Each direct trial at (a,r,t) uses the exact product rt inside Arb.
   See vertex.md, contract.md and fast.md. A numerical refusal contributes no
   direct floor. Its earlier comparison bounds are retained.

The cache is specific to one matrix and precision. In tree mode it persists across calls.
Only exact binary64 keys in the ordered maps match. Refined columns may
strengthen neighboring rectangles on their next visit.

## From knots to entire intervals

For consecutive alpha knots l,h take the largest credit
$L_t+nD_t(A)$ from knots $t\le l$, then subtract $nD_h(A)$.
This holds throughout the interval by the positive Levy difference
in transfer.md. Arithmetic forms the credit from the ball before
rounding its lower endpoint. It never subtracts two rounded upper charges.

After both knots have been tried, also use sharp.md in the coordinate
$x=1/(1-\alpha)$. If the two endpoint floors are L and U and c is
the nonnegative total worst chord correction, the lower quadratic is
$(1-z)L+zU-4cz(1-z)$ for $0\le z\le1$. Its minimum is
$$
 \min(L,U)-\frac{\max(0,4c-|L-U|)^2}{16c}
$$
for positive c, and the smaller endpoint for zero c. Use the stronger
of these two bounds on every closed interval, then the smallest over
the column. The angular table is regenerated and checked in the audit.
The width factor in x is $(h-l)/(1-h)$ after dividing by the left x.

## From columns to a full rectangle

For fixed alpha, ordinary-integral.md expresses the loss at common raw
geometry as a normalizer minus the log of a positive integral with
affine exponents in a and r. Holder's inequality gives concavity after
subtracting the normalizer. For either coordinate u with other
coordinate at most D, the following function dominates the pure
normalizer curvature at all alpha in the search:
$$
 C_D(u)=\log\Gamma(u)-\log\Gamma((u+D)/8).
$$
Indeed $t^2\psi_1(ty)=\sum_{j\ge0}(y+j/t)^{-2}$ increases in t
and decreases in y. Also $C_D$ is convex by the same series.
An infimum over geometry and any common remaining coordinates preserves
concavity after this subtraction. Thus any supporting tangent T to
$C_D$ gives a floor $\min_i\{L_i+n[T(u_i)-C_D(u_i)]\}$ at the
two endpoints. Tangent selection uses only proposals. First interpolate
in r separately at both a endpoints. For r in [l,h] a second floor is
the column floor at h minus the following charge, using the original
factor-free coefficients from transfer.md at both endpoints
$$
 n[(D_{31/32}+D_0^*)(a+l)-(D_{31/32}+D_0^*)(a+h)] .
$$
Indeed the excess Levy density of the law at h over the law at r is
$(e^{-(a+r)v}-e^{-(a+h)v})/[v(1-e^{-v/\alpha})]$.
It increases as r decreases and alpha increases. Apply the same
nonnegative charge integral. Take the better r bound at each endpoint
and, if h <= 1, also take the maximum with the log-coordinate
chord proved in logr.md. Then interpolate in a with D=h. The infimum over alpha at the endpoints
can be taken independently. The argument never interpolates fitted
geometries or assumes a differentiable profile.

## Coverage and interpretation

Every rectangle also inherits the prior floor for each overlapping
closed a slab, with its h cut when the lower r meets h and its g cut
when the lower r plus 1/31 meets g. These follow from delta=alpha r.
Take the smallest over intersected slabs. A cut refers to the physical
part only and is combined after interpolation on the superset.
The rectangle keeps the maximum of this floor, its new profile bound
and its parent floor. Revisiting a column replaces one rectangle by
itself. A split replaces one by two closed rectangles sharing the exact
binary split. No cell is dropped. The heap minimum is therefore valid
at every completed step, including all end faces and seams.
The search stops at the feasible price minus the requested gap plus a
small numerical reserve (at most 0.00001), the attempt cap, or the node
stopping rule checked before each iteration at ten times that cap.
The public wrapper compares the outward total gap with the declared cap
(default 3) using exact binary rational arithmetic. A vertex may stop at
a rough weight target. Its actual verified regret is always charged.
The worst rectangle and a limiting alpha interval are diagnostics.
They are neither a localization certificate nor a confidence region.
The search is a finite-budget procedure without a complexity guarantee.
