# Resumable joint likelihood search

> **Historical implementation note.** This describes an earlier research
> interface. Some named routines are private in 9042. For current calls
> use the installed workflow and migration.md.

## Contract

The legacy prototype used a retained tree for region extraction,
refinement and verification. Keep the
entire R object. Schema 3 is available only after all four trees, the Gaussian
bound and the stationary weight box have been computed. Initial failure returns
a status without a new tree. Use an initial vertex limit of at least 13,
1 to 8 variables and more than d+1 and at most 1000 observations. A small
initial cap and finite batches allow work to be checkpointed before a hard
external deadline. Existence, precision and numerical conditions still apply.
Complete 9028 model records remain readable. Old summary proofs lack the
information to restart and require a new fit.

The objective is the total negative log-likelihood J. For a cell B let
F(B) be its infimum, with location and positive definite scatter free. The
stored floor satisfies L(B) <= F(B). A shape vertex can bound every geometry
without identifying a stationary point. U bounds J at one feasible represented
model from above. The reported global bracket uses the smallest of five
family floors. It can be conservative because ordinary interpolation uses a
superset and because fine physical clipping is done by the query.

## Coverage and monotonicity

Each tree has a finite initial cover. Student starts on [1/2,32], linked
on [1/2,32] times [1/128,127/128] in (a,ac), and beta on the six products of
the consecutive intervals cut at a=0.625 and delta=1.6,2.55. Ordinary starts
on [1/2,32] times [1/32,256] times [1/8,31/32] in (a,r,alpha), r=delta/alpha.
The physical delta range is [1/32,32]. Gaussian is a singleton.

A unary replacement refreshes the floor on the same closed cell. A binary
split gives two closed children with identical shared endpoints on one axis.
All other coordinates are unchanged. The partition union is therefore
invariant, including lower-dimensional faces. Ordinary alpha splitting inserts
both faces as exact knots in every corner column and minimizes only over
the consecutive intervals between the two faces. Transport from a knot to
the left remains valid. The chord inequalities in ordinary-tree.md hold
uniformly for any common restricted alpha interval. The full-range charge for
r still dominates the restricted one. Bounds based on physical slab cuts
are combined only after interpolation. See PRUNE.md and ordinary-tree.md.

Every replacement inherits the parent floor by a maximum. Hence a family
minimum cannot fall, and neither can the minimum across families. The
initial Student and beta transfer bounds are frozen in proof$reference to
keep ordinary continuation independent of batch boundaries. Improving
family prices also compete for the joint incumbent. Trials use certified
NLL upper bounds only. Every committed update satisfies

    L_old <= L_new <= inf J <= J(new model) <= U_new <= U_old.

Neither strict contraction nor an exact optimizer follows. Equal values
are routine. A smaller upper endpoint alone need not prove a strictly better
model. A failed transaction returns no new checkpoint. Retain the last
successful RDS file. Deadlines are cooperative.

## Inspecting a checkpoint

- proof$trees contains student, linked, beta and ordinary. In each nodes
  matrix, leaf=1 selects the current cover. Keep all rows for ancestry.
  Student, linked and beta IDs start at 1 with parent 0 for a root.
  y is unused for Student, ac for linked and delta for beta. Axis records
  the proposed or actual split. cache stores the solved (a,y) lower bounds.
  state contains price endpoints, public model, work counts and numerical
  workspace inputs. Do not edit or re-sort these buffers.
- Ordinary IDs start at 0, root parent -1. The alpha endpoints in nodes are
  geometric bounds. The four corner floors correspond in order to
  (a_lo,r_lo), (a_lo,r_hi), (a_hi,r_lo), (a_hi,r_hi). The separate vector
  proof$ordinary reports a limiting alpha interval for one column. That
  diagnostic cannot replace the full leaf interval.
- columns holds the fixed (a,r) cache and knots records every alpha trial.
  Code -1 indicates no direct attempt, 0 success, a positive code a refusal.
  A refusal preserves a comparison bound. A missing linked comparison is
  marked by -1e100. meta counts operations. On resume the geometry workspace,
  anchor calculations and needed transcendental charges may be rebuilt.
  Previously attempted ordinary knots and cached shape prices are reused.
- proof$cover contains 96 slabs and their h and g cuts. The profile and
  universal bound arguments are in the installed technical notes.
  proof$trials, when present, describes the optional probes. control$batches
  records every completed continuation, including targeted calls that skip
  cleared trees. New elapsed time refers only to the last operation before
  checksum creation.

## Exact survivor queries

The query first compares each family, leaf, overlapping closed a slab and
applicable sector bound against the threshold. At zero gap, a piece can be
excluded only by a strict lower bound above U. This keeps possible ties.
At e>0 the relevant condition is J < U-e. A floor equal to U-e suffices
for exclusion. Even the global optimizer can be outside this query. The
threshold uses exact rational arithmetic on the supplied values. For an
exact decimal use a string. A missing cut is inactive. Shared faces and
closed outer boundaries of cuts may be reported more than once.

For an ordinary piece, absorb an active h into r_hi. At alpha=t intersect

    max(1/32, r_lo t) <= delta <= min(32, r_hi t, (g+1)t - 1).

Omit the final term when g is inactive. Nonemptiness requires r_lo<=r_hi,
t>=1/(32 r_hi) and t<=32/r_lo. Active g also requires g+1>r_lo and
t>=max(33/[32(g+1)],1/[g+1-r_lo]). Intersect these bounds with the node's
alpha endpoints. This gives the returned exact alpha strings. For beta use
t=1, so both active cuts apply to delta. Empty pieces are accounted for
in the ledger. The cover is a union of possible regions. A small floor
does not furnish a feasible witness. See tree-geometry.md for the stationary
weight image and its exact projections.

## Fairness and its limits

In fixed-work mode (gap_cap=NULL), fair=TRUE directs every fourth event
per tree to an oldest eligible leaf. Other events use a smallest available
floor. Refreshing an ordinary leaf preserves its age. A split retires its
age and assigns both children later ages. A fixed eligible leaf has only
finitely many predecessors, and every oldest-leaf split removes one. Thus
with indefinitely many successful fair steps on that tree, every such leaf
is eventually divided. This argument requires continuing to select the
tree. A targeted call can stop or skip a family.

In ideal real arithmetic the chosen longest width is halved in logarithmic
coordinates, with linked ac split on a linear scale. The secondary trees
scale widths by the chart spans. On an infinite branch all widths must
therefore vanish. There are finitely many cells down to any fixed depth,
so fair refinement gives arbitrarily small mesh under these assumptions.
In the implementation, floating-point resolution, memory, precision, time
and numerical refusals can intervene. The secondary trees limit cumulative
splits to one million each. The native bridge also limits individual buffers
to 100 million doubles. No claim of infinite execution is made.

Even ideal mesh convergence alone does not establish likelihood-gap convergence.
That would require sufficiently tight local floors and feasible prices
approaching the optimum. The current vertex tolerances, unphysical parts of
the ordinary chart and limited point proposals do not guarantee either
property. The unrestricted PN problem and uniqueness are outside this result.

## Integrity and verification

A checksum of version-2 R serialization screens for accidental changes. It
is not an authentication mechanism. Use only trusted serialized inputs.
For numerical validation call verifyTreePN with the original data. It
regenerates the initial fit and executes each recorded batch from scratch.
It compares all substantive fields, including the trees, fitted parameters,
statuses and caches. Only elapsed time and the associated checksum are
omitted from the final comparison. Verification can fail under an insufficient
time budget or a change of numerical environment. An open-gap replay
confirms reproducibility at its stated precision, not closure. The separate
verifyJointPN interface also requires value certification.
