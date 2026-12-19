# Bounded joint total NLL in PrabhakaR 0.2.0.9034

> **Historical implementation note.** This describes an earlier research
> interface. Some named routines are private in 9042. For current calls
> use the installed workflow and migration.md.

In 9034 the fresh call used completeJointPN with acceleration and 64 steps.
Continue with the same observations, checkpoint=z and an explicit epsilon.
A new run uses regret-9034-v1. Earlier completion records use their original
engines. See completion32.md and completion33.md for the prior arguments.
A trusted schema-3 seed can initialize a new run. Supply an earlier completion's
seed field only if it is non-null. Only a new call can run the optional
cooperative shape search. It can finish before the new cover starts.

The five bounded families, n <= 1000, 1 <= d <= 8, exact data interpretation,
rational targets, witnesses and rank classification are unchanged.
A finite call may end with open_gap. The mathematical completion claim is
for fixed positive epsilon with arbitrarily much finite precision, time
and storage. It neither guarantees a runtime nor estimates parameter error.
An infimum at critical dispersion need not be attained. Only Gaussian
optimality has a separate exact flag. Always inspect the actual gap.
verifyCompletePN replays the proof with the same implementation. Use
trusted files only. The observations are embedded in each checkpoint.

## What must stay in the search

Set D=d+1 and p=d/2. Use the dual function F(w) and the clipping proof in
completion33.md. For every fixed shape minimize the dual on the compact
weight cube [lambda,D]^n. The excess over the unrestricted infimum is
at most E, where E is zero on strict data and at most epsilon/8 at equality.
At a minimizing vector use the weighted mean and centered scatter C_w with
divisor n. Minimizing the joint tangent expression in both orders permits
the choice w_i=max(lambda,W(u_i)) where W=h' is the tilted mean precision.
Indeed each tangent term is convex in w_i and minimized at W(u_i) before
clipping. At u_i=0 choose W(0) in its flat minimum. Replacing the weights
this way leaves the joint minimum unchanged, so its geometry must still
be the weighted optimum. Identical rows can consequently share one weight.

On strict data the clipped optimum is an unrestricted optimum. The original
stationary equation w=W(u) and all independently verified weight bounds
can be imposed together. At critical dispersion only the projected equation
is required. The spectral bounds in pin34.md are optional on strict data.
The shape exclusions in floors34.md and the scalar proof in univar34.md
hold without strict dispersion. For strict beta rectangles see
betavertex34.md and betabox34.md. Each method supplies an independent
lower bound. The solver takes maxima of valid floors. It never adds
the gains of unrelated inequalities.

## Geometry constraints

Use standardized coordinates Y of exact diagonal covariance S with
1 <= S_jj < 4. Let H=W(0), s_i=w_i/H and m=mean(s). Then s_i<=1 and
s_i>=k/(k+H u_i), k=a+p, by UNIFORM.md. Since sum(w_i u_i)=np,
m>=a/k. In particular w_i<=1+p/a and mean(w)>=a/k. Write mu for the
weighted mean in these coordinates. Decompose the unweighted scatter
into two centered sums for s and 1-s. Their between-group term gives

    C_w/H + m/(1-m) mu mu' <= S.

When m=1 the location is zero and C_w/H=S. For any a>=A the factor
L of C_w=L L' therefore satisfies

    L L' + (1+A/p) mu mu' <= (1+p/A) S.

Left-scale the concatenation of L and sqrt(1+A/p) mu by the inverse
square root of the right side. Every row and every column then has norm
at most one. The contractor sums squared coordinate distances from zero,
rejects a violation, and bounds each coordinate by the unused squared
norm after accounting for the others. In the grouped chart use the
individual upper bound and lower bound on the total with multiplicities.
Only verified contractions change endpoints.

## Quadratic cost of replacing the geometry

Let w be the relevant minimizing weight vector, C_w=L L', and let
(mu0,L0) be the geometry center of a cell containing its geometry.
For every shape the loss at that center is at most F(w) plus the excess
in the weighted Gaussian objective, by evaluating the dual majorant at w.
The excess equals n/2 times

    ||L0^{-1}(L-L0)||_F^2
    + 2 sum_j [t_j - log(1+t_j)]
    + mean(w) ||L0^{-1}(mu-mu0)||^2,

where t_j=(L_jj-L0_jj)/L0_jj. This is the exact trace and determinant
identity. It compares to the clipped dual, so even critical data need
no unprojected first-order condition. For |t|<=r<1,

    2[t-log(1+t)] <= r^2/(1-r).

Use forward substitution with absolute coefficients and the cell half
widths to bound the two squared norms, with D in place of mean(w).
The local bound uses the actual center, so a failed calculation can
always fall back to the following global estimate.

Suppose C_w >= lambda I and put S0=sum(delta_L^2)+D sum(delta_mu^2)
for the half widths. If 4 S0<=lambda, the least singular value of L0
is at least sqrt(lambda)/2. The norm terms sum to at most 4 S0/lambda.
Taylor's theorem applied to the log at the two positive diagonals,
both at least sqrt(lambda)/2, bounds the remaining sum by 4 S0/lambda.
Thus B=4n S0/lambda is sufficient. The standardized scatter floor may
be stronger than the original weight cutoff.

For grouped weights let rho be the largest (hi-lo)/(hi+lo). The relative
augmented weighted moment matrix has all eigenvalues in [1-rho,1+rho].
The weighted Gaussian excess equals n/2 times its trace-minus-logdet
divergence minus the nonnegative scalar divergence for the weight sum.
Consequently B=nD rho^2/[4(1-rho)] suffices. See beta-proof.md for the
block identity, which is independent of the precision family.

When B<=epsilon/4, price the physical likelihood at the center geometry
over the whole remaining shape interval. Subtract B and E from its lower
endpoint. Center prices remain feasible without any charge. Otherwise
use the original physical lower calculation with E alone. The center
comparison is needed only on a path containing a relevant optimum.
Ordinary feasible prices at any other geometry remain valid upper bounds.

## Finite geometry depth and storage

In the Cholesky chart split the largest full width with location widths
multiplied by D. For q geometry coordinates, put

    2^e <= sqrt(lambda min(1,epsilon/(4n))/q) < 2^(e+1).

Once all scaled widths are at most 2^e the global test must pass. Thus
each starting width W>0 needs at most max(0,ceil(log2 W)-e) halvings.
The code uses a conservative integer upper bound from numerator and
denominator bit lengths. On fixed strict data the resulting geometry
depth is at most (q/2) log2(1/epsilon)+O_X(1) as epsilon tends to zero.
For a critical Cholesky cutoff the dependence on lambda must be retained.

In the grouped chart split the largest relative width. While hi>4 lo
bisect the integer span between floor(log2 lo) and floor(log2 hi) at
the upper integer midpoint and use its power of two. This needs at most
ceil(log2(max(1,span))) splits per axis. Afterward, arithmetic bisection
at most 1-e times suffices, where e=floor(log2 sqrt(min(1/4,epsilon/(2nD)))).
Indeed the initial width is at most three times the lower endpoint.
All contractions are inward. The cap is a bound on geometry splits along
a path, not a count of all nodes, shape evaluations, or wall-clock time.

The heap is best-first up to 2048 cells. At that breadth, put one branch
on a depth-first stack with sibling minima. Aggregate cells already within
epsilon/2 of the incumbent using their least proved key. Keep that key in
the global minimum. On a tighter request restart if this aggregate no longer
suffices or the critical allowance is too large. Retain both global bounds.
The number of live cells is at most 2048 plus a term linear in active
depth. The temporary vertex cache is bounded by 512 entries. Precision,
checkpoint history, the optional seed, data and individual node sizes
have separate memory costs. No absolute byte limit follows.

## Termination

With fixed epsilon the preliminary schedules are finite. The geometry
depth bound forces any infinite processed path eventually to refine only
shapes. Every nonconstant shape coordinate then shrinks by cyclic splitting.
The geometry intervals can still contract inward, so their centers converge.
If geometry were still unfrozen infinitely often, the finite number of
geometry splits would force a geometry split at the next eligible step,
a contradiction. The original fixed-rule enclosure at the center therefore
becomes consistent on that path as precision and level increase. The feasible
upper prices and the corresponding lower keys are eventually separated
by at most E+B in the limit, at most 3 epsilon/8, strictly less than
epsilon/2. Such a cell would be retired or excluded, contradicting an
infinite processed path. A finitely branching infinite tree has an
infinite path. Infinite Gaussian refinements alone also force the gap to
zero, since each such event requires no smaller active key and retired
keys remain within epsilon/2. This proves termination under the stated
resource assumption even when the controller switches to depth-first work.
