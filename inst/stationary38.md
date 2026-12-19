# Conditional stationary-weight enclosures for ordinary shapes

## Scope and invariant

The target at a fixed shape is the minimum total negative log-likelihood
over an unrestricted location and positive definite scatter. Use the
mean-one precision chart of vertex.md. Take a strict, full-affine-rank
sample, $p=d/2$, $k=a+p$, $c=n/2$, $z_i=(x_i^\top,1)^\top$ and
$G(w)=\sum_i w_i z_i z_i^\top$. At a minimizer,
$$
 q_i(w)=c z_i^\top G(w)^{-1}z_i,\qquad
 u_i=q_i(w)-c/\sum_j w_j,\qquad w_i=W(u_i).
$$
Here $W=h'$ decreases since $W'$ is minus a tilted variance. The
identity $\sum_i w_i u_i=np$ follows by taking a trace. The standard
moment bound in UNIFORM.md implies
$aW(0)/k\le\bar w\le W(0)$. The old enclosure or the verified pins
multiplied by $W(0)$ supply the initial box as in vertex.md. The
solver only invokes this method where the pin and stationary hypotheses
apply. The physical kernel also covers the beta endpoint as justified
in physical36.md. Critical clipping, the grouped determinant test,
linked pricing and fourth-order completion retain their own proofs.

Each live box has lower and upper vectors $0<l\le h$ and a conditional
lower bound. The invariant is that every global minimizing weight vector
belongs to at least one live box, and the conditional lower bound of a
box holds whenever a global minimizer belongs to that box. A discarded
region may contain other stationary solutions.

## Contraction and splitting

Use the intersected mean and cross-leverage inequalities of contract.md.
The accelerated LDL calculation translates each column by a represented
median. Any translation is an invertible change of augmented basis.
With more than 128 observations the rescue computes each symmetric
cross product once and applies the two primary multipliers of contract.md.
Both directed gains use the opposite row's width and ratio. The same
nonnegative accumulation error allowance covers the triangular sum
order. The operation count per sweep is quadratic in $n$ at fixed $d$.
If interval factorization refuses, evaluate the two endpoint leverages
with ball arithmetic and combine them with the opposing bounds on the
mean. For up to 128 rows, a whitened row whose coordinate uncertainty
exceeds $10^{-7}$ times its largest stored absolute coordinate also
triggers ball projections after six sweeps. Every eighth sweep retries
the cross-leverage bound. This can help even when all pivots pass the
binary64 positivity checks. The comparison merely chooses which
enclosure to evaluate. Neither a failed pivot nor a failed radial evaluation excludes a box.

A proved empty intersection of the sum bounds, radius bounds or weight
bounds excludes that branch. Otherwise the solver can split the widest
relative weight interval. A direct split at a represented interior
point $m$ uses $w_k\le m$ and $w_k\ge m$.

For a coupled split, choose any represented $t>0$ and cover
$u_k\le t$ and $u_k\ge t$. A trial inversion only chooses $t$.
Monotonicity gives respectively $w_k\ge W(t)$ and $w_k\le W(t)$.
Both children retain the common boundary with outward rounding.
For another row $j$, set
$$
 D_{jk}^2=c(z_j-z_k)^\top G(l)^{-1}(z_j-z_k).
$$
By block inversion the squared distance between the two observations
in the fitted metric divided by two is the same form with $G(w)$.
It is at most $D_{jk}^2$ by inverse matrix order. The triangle inequality
implies $|\sqrt{u_j}-\sqrt{u_k}|\le D_{jk}$. For $\eta>0$, the first
child therefore satisfies
$$
 u_j\le(1+\eta)t+(1+1/\eta)D_{jk}^2.
$$
For $0<\eta<1$, the second satisfies
$$
 u_j\ge\max(0,(1-\eta)t-(1/\eta-1)D_{jk}^2).
$$
The latter follows by applying the upper inequality to
$\sqrt{u_k}\le\sqrt{u_j}+D_{jk}$ with multiplier $\eta/(1-\eta)$.
Both bounds use an upper endpoint for the squared distance. Whitened
coordinate intervals use the lower endpoints and error bounds proved
in contract.md. The square root used to choose $\eta$ has no role in
the proof beyond supplying a positive represented number within the
required range. Monotonicity propagates both inequalities to the other
rows. If the optional propagation is inconclusive, both tentative
children are reset before a direct split. No numerical root count or
assumption of a unique mode is needed.

## Objective enclosures and finite budgets

For a surviving box let $v=(l+h)/2$. At the exact weighted geometry
defined by $v$ let the total price lie in $[P^-,P^+]$. Its upper endpoint
is feasible regardless of whether a solution lies in the box.
The two Gaussian regret inequalities in moving-box.md bound the
excess of this midpoint price over any global minimum in the box by
$B$. Raise the inherited lower bound to at least $P^- - B$ and take
the smallest available upper price $U$. A lower bound strictly above
$U$ proves that the box is irrelevant to global minimization.
The minimum conditional floor among all remaining leaves is a global
lower bound. A better feasible midpoint may belong to an earlier
node. It is kept with its actual weight vectors. No average of
competing geometries is priced as their substitute.

The earlier finite interval is retained by using its lower bound as
the root floor and its upper bound as the initial feasible price.
The optional method runs after a vertex refusal or width above
$10^{-7}$. The retry uses the same contour proof, increases the
trapezoidal accuracy parameter from 22 to 36 before the shape term,
and uses at least eight dyadic segments per unit, or 32 for $k\ge8$.
Midpoint prices use interval Horner. All root values and split
thresholds remain subject to the directed arithmetic of vertex.md.
A failed optional cover reverts to the earlier enclosure, or reports
failure if none was obtained. The fixed-shape price still has binary64
endpoints even when represented by exact fractions.

| Rows | Maximum boxes | Extra sweeps |
| --- | ---: | ---: |
| 1 through 32 | 1535 | 9000 |
| 33 through 64 | 383 | 4000 |
| 65 through 128 | 63 | 1600 |
| 129 and above | 7 | max(160, floor(60000/n)) |

The depth cap is 44. The algorithm reserves capacity for pending
siblings. It prices every unresolved leaf when its budget ends.
For more than 128 rows only direct splits are used. All stopping tests,
order choices and budgets affect sharpness and time only.

For the selected physical vertex, diagnostics report the initial
relative half-width, the final bound rho on the relative half-width
of the componentwise hull of possible minimizing weights, and the
number of iterations represented by the successful calculations.
The hull need not include other stationary points or the feasible
midpoint. The counters boxes, empty, leaves, coupled and sweeps give
visited boxes, exclusions by empty intersection, priced terminal boxes
(including any removed by price), propagated splits and extra contraction
sweeps. A positive capped count records terminal boxes above the
contraction threshold when no further splitting capacity remained.
Zero boxes means that the prior enclosure sufficed or that the
optional method failed. In the latter case capped is -1.

## Cached knots, old checkpoints and replay

The new ordinary batch method interior38 keeps the reciprocal and
common-grid comparisons. It may reprice a competitive inherited
vertex even if it already used 640 iterations. An untried endpoint
can still be visited on a narrow alpha interval. A successful reprice
intersects the old and new intervals. Knot iteration counts record work
represented by current prices, as in recovery36.md. They are not lifetime
CPU counters.

A source vertex $(a_0,r_0,t_0)$ can also raise the floor at any knot
$(a,r,t)$ with $a_0\le a$, $r_0\ge r$, $t_0\le t$, where
$t=\alpha$ and $r=\delta/\alpha$. The kernel in physical36.md becomes
$$
 e^{-(a+p)v}\left\{(1-e^{-v})^{-1}
               -e^{-rv}(1-e^{-v/t})^{-1}\right\}.
$$
The nonnegative kernel is largest at the source by the three separate
orders. The identical mean-one multiplier and conditional Jensen proof
in physical36.md gives the lower bound
$L_0-n[O(a_0,r_0,t_0)-O(a,r,t)]$. Here, with $y=t(a+r+p)$,
$$
 O=p[\log(a+p)+\log\Gamma(y)-\log\Gamma(y+t)]
   +\log\Gamma(a)-\log\Gamma(a+p)+\log\Gamma(y)-\log\Gamma(t(a+r)).
$$
This argument needs only positive $r$ and the indicated order.
Even a source outside the physical search window supplies only a
lower comparison. Its price cannot become a physical incumbent.
The implementation uses a previously priced lower endpoint and
outward ball operations. An eligible column update counts as one
unary event. Earlier bounds, siblings and the physical search window
are retained.

Complete checkpoints use the 9037 engine with a stationary38 marker
equal to the number of batches preceding the upgrade. Old records
omit the marker. A voluntary upgrade resets a stalled allocator once
within its remaining lifetime limit. Verification first replays the old
batches and then activates the new method at that boundary. Each tree
batch replays under its own recorded method. This is an implementation
check. The validity of the mathematical bounds is a separate question.

## Large unseeded searches

For an unseeded completion with more than 128 rows the existing
single-vertex shape comparison is used on coarse rectangles. When
any upper-to-lower shape ratio exceeds 5/4, the solver defers the
quadratic pairwise refinement on that path. The cutoff is a work
allocation choice. Coarse and refined vertices have separate cache
keys. Direct fixed-shape requests and full vertex batches retain the
new method. All earlier bounds remain applicable.
