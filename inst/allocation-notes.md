# Request-limited exploration with a protected initial fit

> **Historical implementation note.** This describes an earlier research
> interface. Some named routines are private in 9042. For current calls
> use the installed workflow and migration.md.

This note describes the default without finishing. With finishing enabled,
apply these rules to the exploration allowance. See finish.md.

The initial candidate is exactly the first path of searchPN with the
same controls. Additional starts share its data, labels, family, fixed
coordinates and bounds. One existence screen precedes the search.
An unbounded or undetermined screen suppresses every path. For the
Gaussian family use fitPN.

## What is counted

One request means one call to nllPN for a scalar, one call to posteriorPN
on the observations, or one call to nllPN for derivatives, whether or not
a usable answer results. One attempted base iteration calls the posterior
once. Rejected scatter proposals need not reach the evaluator. A single
request can include multiple native attempts. Work excludes screening,
start construction, R bookkeeping and the full initial path. The work
table includes that path so the total is sum(z$work$units). The identity
z$spent + z$remaining == z$budget concerns only alternative paths.
No bound on elapsed time or total computational effort follows.

## Continuation and comparison

In supplied order, followed by automatic starts, apply the chosen rule.
Unvisited paths have depth minus one. The first turn constructs the
initial evaluation, subsequent base turns each attempt one iteration.
Sequential picks the first active path. Balanced picks the first with
minimum depth. Adaptive uses balanced choices until each active path has
at least two attempted iterations, then repeats three choices minimizing
the exact current NLL upper endpoint followed by one balanced choice.
Use start order for ties. An unavailable seed retires without substitution.

Preserve the current enclosure, trace, extrapolation multiplier and
shape poll width. Never skip a scheduled path merely to use spare units.
An iteration requires room for a posterior and at least one scalar call.
When the path stops normally or reaches its iteration limit, refine
its geometry immediately if enabled and affordable. A partially funded
poll or two-sided direction keeps the best strictly descending trial
already evaluated. Retain the previous point if there is no such trial.

A budget B of at least two reserves one request for a missing terminal
assessment of the best challenger. There is no reserve at B = 0 or 1.
The allocation labels start, iteration and polish record search work.
The optional final refine row pays only for a read-only assessment.
An exhausted or unrequested diagnostic can be absent. A returned report
always describes the actual represented endpoint. Ranking remains partial
if a path was unavailable or unvisited. An additional path is a candidate
even when work ended before it could be fully refined.

## Two different guarantees

Let [L0,U0] be the protected NLL enclosure and V the minimum upper
endpoint of an available challenger. When V < L0, select its first
minimizer. Then the decrease in actual total NLL from the represented
initial fit is at least L0 - V > 0. Otherwise return the initial fit.
This rule is necessary for the stated strict comparison, since a smaller
upper endpoint alone can accompany a worse true value. If the initial
point is unresolved, select the smallest available upper endpoint and
report unavailable protection. Ranking describes the returned endpoints,
not the chance of discovering a better fit.

Disable timing, fix all controls other than B and assume identical numerical operations
and evaluator outcomes, including refusals. The funding for search work
is nondecreasing in B. Every decision up to the last partially funded turn
is independent of the horizon. A limited poll preserves the best eligible
trial so far. Finishing the same poll can only decrease or retain that
upper endpoint because all extra accepted steps are strictly separated
from the previous point. The same argument holds for comparing opposite
curvature directions. New candidates can only lower or preserve V.
The selected upper endpoint is U0 while V >= L0, and V thereafter.
It therefore cannot increase with the budget. With no protected fit
the analogous statement starts at the first available candidate.

This is a property of the certified upper endpoints across deterministic
replays. When two selected challenger intervals overlap, neither strict
true ordering nor exact equality follows. Resource-dependent numerical
outcomes can change between runs. The interface does not resume a prior
call from a serialized object. Work is shared within a single call.
There is no guaranteed search completeness, global optimality gap,
stationarity, superiority over other allocation policies or time limit.

## Experimental scheduling and process CPU

Progress and adaptive share the two-iteration pilot. Progress then uses
two projected choices, one current choice and one least-advanced choice
per cycle. For each active path take U and P, the exact upper endpoints
at the close of the last two base iterations, latest first. Each projected
choice minimizes U - 2(P - U). It is a heuristic linear extrapolation.
A poll and a geometry change can occur in the same iteration. The
previous accepted row alone can give the wrong score. Projections
never replace enclosures. Every active path can receive more work.

The optional soft CPU limit covers the interval from immediately after
the initial fit through assembly of the extra fits and their work log.
Use the sum of process user and system times from proc.time(), excluding
child processes. Check before automatic setup, before each start, and before
each additional scalar, posterior and derivative request, including
the last assessment. The hard request budget is independent of time.
A time stop can leave the initial fit as the only evaluated point, end
an iteration with only a posterior, or interrupt a poll or polishing
block. No later request can restart a closed clock. Return any verified
improvement already found, with no stale endpoint derivative.

The clock does not preempt a call, place a bound on overshoot, cover
the initial fit, or constrain wall time. The final combined ranking
and the combined work table are outside the clock. Use an external
timer for the whole operation. The stopped field records a gate that
actually refused work. Timing can change results between repetitions.
The deterministic request monotonicity argument requires timing off.

## Exact coordinates at a face

The generated poll points are binary64. Skip a point only if its
represented value equals the active coordinate exactly. A supplied
rational may have the same rounded display and still merit a trial.
This correction can change work and results for text-valued shape
coordinates in fitPN, searchPN and allocatePN.
