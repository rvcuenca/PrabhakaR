# Comparing close fits and refining a selected point

> **Historical implementation note.** This describes an earlier research
> interface. Some named routines are private in 9042. For current calls
> use the installed workflow and migration.md.

Supply finish = list(calls = 16L, steps = 4L, target = 1e-9) to searchPN or
allocatePN. Only calls is required. Set steps to zero for ranking alone.
A NULL argument preserves normal behavior. Inspect z$finish for the final
answer and z$fits for the original endpoints. The original selection is
available in z$selected. The final selected name identifies the starting
path of the returned model, which may have moved.

## Accounting

For searchPN the requested calls follow all paths. For allocatePN, calls
must fit inside budget. The initial path remains outside budget. Additional
paths receive budget minus calls by default. Unused calls are not transferred.
The top-level work and allocation describe the original exploration.
Add finish$spent to sum(z$work$units) for all evaluator requests including
the initial fit. The top-level spent includes finishing and excludes the
initial fit. Moving capacity to finishing can sacrifice an unexplored basin.
No monotonicity is asserted when the allocation rule or reserve changes.

A receipt counts one requested scalar or derivative evaluation, including
a refusal. Native precision retries are internal. The optional allocation
CPU clock starts after the initial path and covers the final stage. A
request can overrun. A time stop after a move can leave optimality NULL.
Automatic construction, numerical bookkeeping and actual cost per request
can vary. There is no elapsed time guarantee.

## Experimental split in allocatePN

With split = "adaptive" and a positive finish maximum, attempt
each challenger once before any base iteration. Retain room for
unvisited paths during polishing. For the adaptive and progress
strategies, the first pilot iteration favors the most distant live
location from the protected fit when available. Sum the ratios of
absolute location difference to that difference plus both marginal
scatter square roots, one ratio per coordinate. Other turns follow
the requested strategy. A time stop can prevent even a first visit.

Near the maximum reserve, recompute the desired hold before each base
turn. Also check it before polishing a completed challenger. Overlapping
leaders retain the full maximum. A unique leader needs no ranking-only
reserve. With steps enabled and a satisfactory residual and no proved
negative direction, retain up to four calls. Otherwise, during the
two-iteration pilot, or when twice another active path's latest drop
in upper NLL would move it ahead, retain up to two calls plus two per
step for at most four steps for a leading challenger. For the initial
leader count at most two steps. For multiple bounded coordinates count
three per step for up to four steps in either case. Other situations
with a leader retain the maximum. These margins estimate the cost of
a successful step. Backtracking, repricing or a new winner can exhaust
the remaining budget. There is no lower bound on available finishing
calls, even with a positive requested maximum. A final challenger
diagnostic uses surplus beyond that maximum. No unused finish calls
are recycled. Raising a budget can change the search and the winner.

## Protected first iterations in allocatePN

Use split = "protected" with an explicit finish list. Let K be the
number of supplied plus automatic challengers, m the number of free shape
coordinates, C the maximum finish calls and S the requested steps.

For max_iter > 0, each first iteration costs at most 3 + 2m requests.
This includes the first price, one posterior vector, one geometry price
(the initial extrapolation factor equals one), and at most two poll
prices per free coordinate. When max_iter = 0, only the first price
is required. Multiply this cost by K and add C to obtain split$required.
This sufficient cap assumes eligible, constructible starts, successful
evaluation, a passed existence screen and no time cutoff. A failed
or truncated first turn cannot count as complete. No posterior request
alone establishes completion. The initial fit lies outside this cap.

Let F = min(C, 2 + (2 + I[m > 0]) min(S, 4)) when S is positive.
For ranking alone set F = 0. The two opening requests allow a fresh
price and an assessment. Each step estimates a trial and reassessment,
with one more trial for free shapes. This heuristic excludes extra
ranking and backtracking. While coverage is pending, hold at least F.
After coverage restore up to C and use only surplus for deeper work.
At zero capacity the ordering still applies. The positive parts of
required minus budget and required minus C plus F minus budget are
shortfall and floor_shortfall. Neither substitutes for achieved
coverage. A clock stop can prevent any use of the reserve.

Adaptive and progress first favor one pilot, with a price and, when
affordable, one iteration. For each coordinate take the log of the
ratio (s + t + abs(mu - current)) / (s + t + distance(mu, data range)),
where s and t are marginal scatter square roots for the initial fit
and proposed start. Maximize the sum, breaking ties by order. The
remaining prices precede the other first iterations. Balanced and
sequential omit the pilot. Priority for first turns precedes the usual
strategy and any challenger polishing. The pilot can favor an unhelpful
start and is sensitive to coordinate choices.

## Optional joint updates

For linked, beta or ordinary models with free shapes, set joint = TRUE
in finish. With a dense Hessian, write y = h(x) for the intrinsic
chart as a function of the free shapes and geometry. If g and H are
the intrinsic derivatives, the quadratic uses J' g and

    J' H J + sum_i g_i Hessian(h_i).

Omitting the second term changes the quadratic, including at some
constrained solutions. Regularize the scaled geometry block and
eliminate it. Intersect the shape bounds with relative changes of
at most 0.75 and try the faces of that box, at most 27. Retain the
best improving quadratic proposal with zero as a fallback. Recover
geometry conditionally and damp both together. The quadratic is
numerical. Only the interval comparison can accept a trial. An
available bounded_joint proposal appears on its assessment receipt.
A trial records action bounded_joint. The previous geometry and
shape trials remain available. Student behavior is unchanged.

For these three families, the experimental setting
    finish = list(calls = 16L, steps = 6L, joint = TRUE, backtrack = TRUE)
tries the full joint move, then a half joint move, then full separate
fallbacks. Each further joint fraction precedes the fallbacks at twice
that fraction. Both sequences end at 1/64. This order applies only
if the calls remaining after assessment cover both initial joint trials,
all full separate fallbacks and one reassessment. Otherwise the joint
trial at each fraction precedes the separate trials at that same
fraction, as in the default order. In the experimental mode a
bounded_joint receipt includes the fraction of the capped proposal
even if pricing failed. A successful half step can preempt a more
effective separate move. The setting can worsen the final NLL or
increase CPU use under a fixed call limit.

## Decision rules

Final scalar requests at tolerance 1e-26 or tighter try MPFR first.
A precision or representation limit permits a binary64 retry within
the same soft clock. A tiny NLL can still fit in binary64. Public automatic
precision selection and derivative routing retain their original order.


1. Check each candidate's scalar evaluation against its exact trace bounds.
   A path can remain a contender only when its lower endpoint is no larger
   than the smallest upper endpoint. Preserve the selected point until it
   is strictly dominated. Reprice surviving overlaps at progressively
   smaller absolute tolerances of 1e-26, 1e-42 and 1e-60, skipping levels
   no finer than the original request. Intersect bounds on the same model
   in exact rational arithmetic. Disjoint enclosures are an error.
2. If refinement is enabled and at least four calls remain, retry a wide
   selected interval at 1e-26 or the tighter input tolerance. Reconsider
   the ranking before moving. The before record describes this stage.
   Each bound in the final table refers to the original endpoint except
   that the selected row refers to the returned model. An evaluation
   gives a single enclosure. Its intersection with previous enclosures
   may be tighter. Partial coverage precludes a strict win.
3. Reassess the selected point at the input derivative tolerance.
   A residual upper bound no larger than target stops refinement unless
   the geometry check proves a negative direction. This is a scaled
   first-order stopping rule in the reported units. For more than 128
   active coordinates only first derivatives are requested.
4. For bounded Student shape, a numerical positive definite Hessian
   permits a joint proposal in rho = 1/a and geometry. Eliminate geometry
   in the quadratic model, project rho into the reciprocal interval,
   and solve for geometry conditional on that increment. Cap the largest
   absolute scaled geometry increment at one, scaling the joint step
   together. Numerical Cholesky is a proposal device. The separate formal
   curvature report concerns the geometry block alone.
5. Fallback proposals use regularized geometry Newton steps or a verified
   negative direction in either sign. A violated shape sign permits a
   trial toward its feasible boundary, choosing the largest guaranteed
   absolute violating derivative. Backtrack by halves through 1/64.
   The first successful joint step takes precedence. Other proposals
   compete by upper endpoint at the first successful fraction.
6. Require the trial upper endpoint to be strictly below the current lower
   endpoint. Reserve one call for reassessment. Clear stale diagnostics
   immediately after a move. Refusals do not displace the candidate.
   A strict ordering compares the available endpoints under the reported
   coverage rule. Neither this ordering nor a small residual establishes
   global optimality, uniqueness, or statistical accuracy.

## Large geometry charts

Above 128 active coordinates, finishing still uses an enclosed gradient.
The curvature report remains `size_limit`. The optional proposal routine
uses binary64 arithmetic and cannot certify a curvature sign. It operates
only during finishing and leaves per-path polishing unchanged.

Write the current scatter as L L' and let z = L^{-1}(x - mu). A lower
triangular B and a vector h change z to (I + B)z + h. This gives a new
factor L* = L (I + B)^{-1} and a new location mu - L* h. The trial caps
the Frobenius norm of [B h] at 0.75 before backtracking. For all families,
a fallback `scaled_score` uses the negative mean gradient in this chart,
halving the diagonal B components.

For a Student model let p = d/2, q = z'z/2 and w = (a + p)/(a + q).
The numerical radial Hessian acts on D = Bz + h as

    w (D - z (z'D)/(a + q)).

Apply the transpose of the linear map from [B h] to D and average over
rows. Add the diagonal B entries for the determinant contribution.
Truncated conjugate gradients use up to 48 matrix products to propose a
`student_cg` geometry step. Working arrays require order n d + d^2
storage. The implementation retains a descent iterate when available
and otherwise uses the score fallback. Bounded Student models can use
a second solve for the cross derivative in log(a). When both relative
residuals reach 1e-8 and the numerical scalar Schur complement exceeds
1e-10, project log(a) onto its interval and adjust geometry for that
increment. A descending `student_cg_joint` trial takes the same precedence
as a dense joint step. This option requires a between 1e-6 and 1e5.
Shape polls remain available. Every acceptance requires the strict NLL
interval comparison.

A large-chart assessment receipt can contain `proposal` with the geometry
move, the number of internal matrix products, both solve statuses and
whether a joint step was proposed. The products do arithmetic on local
arrays, make no evaluator calls and use no additional request units.
The CPU gate, when enabled, is checked before each product. Work per
request can therefore vary substantially.
