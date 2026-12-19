# Bounded likelihood completion

Use `fit <- fitJointPN(X, epsilon="1/100", steps=64L)` for a checked report.
The original checkpoint is available in `fit$checkpoint`.
On continuation, omit epsilon to keep the recorded target. Supply epsilon
only to change the requested gap. In `verifyCompletePN()`, an explicit
epsilon instead checks that the target matches. Point extraction checks
the recorded history and digest. Use verification for a full replay.

Inspect global_value_certified. The independent global_optimality_certified flag
continues to refer to separately proved Gaussian optimality. A successful
replay of an open bracket does not establish a requested tolerance.
For a verified finite fit, `fit$point` gives the exact feasible witness.
Preserve the original data order and labels. Save only in a private location
and load trusted files. Replay reconstructs the proof, including any
optional seed. The preliminary time allowance is cooperative. It does not
limit the completion batch or verification.

## Stationary refinement in 9038

Fresh completion uses the fixed-shape method of stationary38.md by
default. To extend a saved adaptive 9037 fit z with this method, use
`fitJointPN(X, checkpoint=z, epsilon=z$target, stationary=TRUE)`.
Omit stationary and adaptive on continuation to retain the recorded
method. An upgrade does not increase the lifetime allocation limit.
The new marker records the number of batches before the upgrade.
An already upgraded fit cannot be downgraded in place.

## Changes in the adaptive-9037-v1 engine

Fresh searches use the linked enclosures of linked37.md, adaptive
ordinary refinement as detailed in adaptive37.md, and the original
9036 methods below. See packet37.md for the determinant reduction
and quartic37.md for the fourth-order geometry depth and critical
case. The asymptotic bounds concern a single path at fixed target.
Omit the adaptive argument to resume existing checkpoints in their
recorded mode. Use adaptive=TRUE to promote a 9036 checkpoint to the current engine.
With stationary=FALSE this promotion uses the earlier 9037 method. The scope of the value certificate is unchanged.

## Changes in the profile-9036-v1 engine

The earlier proof below still applies. For fresh searches the optional
prepass first tries 1,024 reciprocal ordinary events before the other
refinements. See interior36.md, inverse36.md and recovery36.md. When a
Student witness has already met the ordinary target, linked and beta can
proceed directly to completion. Their unresolved lower bounds remain in
the global minimum.

On strict samples the physical calculations in physical36.md, latent36.md, latent-log36.md
and strong36.md apply before any geometry subdivision for a cell. The
linked method also uses linked36.md. The standalone normalized spectral
pin is kept separate from the seed pins. A failed test leaves the previous
floor in force. The unseeded Student comparison in anchor36.md needs no
new geometry prices. The new optional steps end before shape depth 64.
A large unseeded sample (more than 128 observations) uses one corner
through depth 31 and the conditional test in mean36.md. On an unseeded sample of at most d+2 rows with d at
least 4, the solver keeps the previous completion schedule for these
physical prices. These are scheduling thresholds. They add no assumptions
to the bounded problem or the termination proof.

For the restricted ordinary rectangle only, maintain a finite cover of
closed children. A split commits both children or neither. Inherit the
parent floor on both. Every corner used to improve the feasible upper
price belongs to the original rectangle. A point alone supplies only an
upper price if a broad box falls back to the envelope of floors34.md.
The minimum over all remaining lower bounds and the best feasible upper
price give the reported interval. The default permits 96 splits.
Verification replays this procedure and recognizes older records.

## Original 9035 guarantee

The joint-9035-v1 engine retains the problem, arithmetic, critical
allowances, heap, stack, parking, and scalar and beta methods of
completion34.md. Earlier checkpoint types continue to use the matching
engines. To use the new bounds with an existing preliminary tree, start a new
completion with its non-null seed. Prior geometry cells do not transfer.

## Order of the proof

1. The classification and exact clipping argument are in completion33.md.
   The model and earlier assumptions are in completion32.md. The finite
   infimum concerns the bounded five-family shape domain only.
2. Retain the verified shape cover and previous floors. The new stationary
   tests are restricted to strict data. On a seed, keep the individual
   proof pieces in physical coordinates when there are at most 32,768 per
   family. For ordinary, delta is in [r_low alpha_low, r_high alpha_high].
   All factors are positive. The product rectangle is an outer cover.
   Intersect each child with the bounding rectangle of all intersecting
   pieces having lower bound at most the incumbent. Retain equality. If
   none survives, exclude it. Otherwise inherit at least the minimum of
   their floors. This optional operation runs for at most 128 shape splits
   per path. The seed remains authoritative even if this step is skipped.
3. The projection and metric in project35.md apply before branching.
   The joint and chord calculations in joint35.md can cover every possible
   geometry for the relevant shapes. A strict, fixed-shape optimum always
   has a stationary geometry, even on a shape face. Any joint or chord
   refusal leaves earlier bounds intact. The beta procedures remain in
   betabox34.md and betavertex34.md. The remaining strict boxes are also
   eligible for the uniform third-order stopping test in cubic35.md.
4. The fractional counters and comparisons, aggregate retirement key and
   restart conditions follow completion34.md. A smaller tolerance retains
   earlier global bounds. Recompute depth caps and the third-order cutoff
   when necessary. A stored quadratic charge is tested against the current
   target. Chord and joint work has a finite head start. Once shape depth
   reaches 384 the normal cyclic rule has priority over any split proposal.
   The strict cubic rule and both quadratic rules force eventual shape-only
   refinement. Criticality retains the original projected-weight argument
   and does not use stationarity of the physical loss.
5. For fixed positive tolerance any infinite processed path would ultimately
   have nested, convergent geometry endpoints and every shape width tending
   to zero. After the finite preliminary rules, either the conventional
   center proof of completion34.md applies or the consistent regularized
   model in cubic35.md applies. A valid cubic freeze persists under inward
   contractions. The model eventually excludes a cell or bounds it within
   strictly less than half the requested tolerance. The quadratic argument
   gives the same conclusion. At an unresolved key the Gaussian precision
   increases as before. Finite branching now gives finite termination
   under the unbounded-resource assumptions of completion34.md.

A finite batch may end with open_gap. The number of geometry splits on a
single path bounds neither the size of the whole tree nor total time. A
tolerance on the objective is not a bound on parameter error. In particular,
attainment can remain unknown at critical dispersion. The package does not
give a uniform time bound, or a guarantee for an unrestricted shape domain.
