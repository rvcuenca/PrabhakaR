# A common alpha partition for ordinary cells

> **Historical implementation note.** This describes an earlier research
> interface. Some named routines are private in 9042. For current calls
> use the installed workflow and migration.md.

The proof uses the same five-family prototype, existence screen, precision
laws and raw-scale convention as ordinary-tree.md. The comparison is
between infima of total negative log-likelihood with free location and
positive definite scatter. It does not identify an optimizing parameter.
The R function interiorJointPN stores its own batch type. Replay dispatches
each earlier batch to its original method. The numerical inputs are trusted
checkpoints. The checksum alone cannot establish validity after editing.

## The interval calculation

Take a rectangle $[a,b]\times[r,s]$ in the first two coordinates, where
the second coordinate is $\delta/\alpha$. Intersect its alpha interval
with $[1/(32s),32/r]$, rounding the lower endpoint down and the upper
endpoint up. Every physical point is retained. An empty projected cell can
use any finite lower bound and is assigned at least the current goal. A
singleton remains a valid interval. This restriction is used only to select
alpha. The four columns still price the entire rectangle at that alpha,
even where some vertices are outside the physical model.

Each column has a distinct ordered set of knots. On any consecutive knot
pair take the stronger of the one-sided transfer envelope and the
available minimized chords from ordinary-tree.md, ordinary-angle.md,
alpha31.md and radial31.md. Every chord uses the same two endpoint
floors. If its maximum cost is $c$, the unit-fraction quadratic from
endpoint floors $u,v$ is
$$
 (1-t)u+tv-4ct(1-t),\quad 0\le t\le 1.
$$
Its minimum $Q(u,v,c)$ equals the smaller endpoint when $c=0$ and
otherwise equals
$$
 \min(u,v)-\frac{(4c-|u-v|)_+^2}{16c}.
$$
This scalar result decreases with the cost. Hence charges proved for
different coordinate systems can compete by minimum when each chord
is minimized separately. An arbitrary common fraction across these
different coordinate systems would generally be invalid.

Split the projected alpha interval at the interior cuts 1/4, 3/8, 1/2,
5/8, 3/4, 7/8 and 15/16. Within each band sweep the union of all four
knot sets. Each elementary interval is covered by a full span of each
column. At a shared endpoint either adjacent closed span suffices. At
each corner take the larger of its full-cell column floor and the
corresponding span floor. Call these four values $L_{00},L_{01},L_{10},
L_{11}$ in order of increasing ratio within each first-coordinate endpoint.

At the two endpoints $i=0,1$ let $c_i$ be the smallest of the applicable
ratio costs in axis31.md, logr.md, ratio31.md and high31.md. The last three use a
logarithmic coordinate. The full-range transport cost $T_i$ is the
outward difference of the two order-eight charges of ordinary-tree.md.
Take
$$
 B_i=\max\{Q(L_{i0},L_{i1},c_i), L_{i1}-T_i\}.
$$
For any fixed alpha in the elementary interval these bounds hold for
every ratio. Use the uniform first-coordinate cost $c_a$ in axis31.md
and take $Q(B_0,B_1,c_a)$. This is a lower bound throughout that
piece. Take the **minimum over every piece**. Then take the maximum
with the existing full-span shape interpolation, slab and inherited
parent floors. No step assumes the optimal alpha or geometry is unique
or differentiable. All final charges and support subtractions are
evaluated with outward real-ball arithmetic. A cost or focus reported
in a node is a scheduling diagnostic and may refer to a weaker support.

## Refinement

A new selection first checks whether the new bounds or shared cache
raise the cell floor. If so it records that refresh. Otherwise choose a
corner from the weakest common piece. When one-sided transport conceals
a cheaper repair at the other endpoint, the scheduler can switch corners.
It tries to cover the remaining deficit and the smaller of one total NLL
unit and the estimated shape charges. When both knots have been tried,
cap the extra margin at 80 percent of the nonnegative difference between
the smaller knot floor and the span floor. An interval no wider than
1e-11 triggers spatial refinement instead of another alpha trial.
These constants select work and confer no numerical allowance. Every
new vertex is charged its actual validated regret. Each new node inherits
its parent. Fair mode uses the existing oldest-eligible service and
longest-side splitting rule. The method provides no upper bound on the
number of events or the time required to reach a requested tolerance.
