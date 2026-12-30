# PrabhakaR 0.2.3.9005

* Added two-sided point escape bounds and certified finite comparisons
  for critical Student fits, including a nearest-site bound on the line.
* Added longer translated inequalities and reference weight bounds on
  critical flats for proving a finite unattained supremum.
* The guarded solver writes version 3 records. Verification accepts
  versions 1 through 3. The bounded fitter and checkpoints are unchanged.

# PrabhakaR 0.2.3.9004

* Added guarded line witnesses, stronger Gaussian comparisons, translated
  nonattainment tests and a rational cover for critical Student transfer.
* Version 2 records include all normalized shape representatives for
  recovered laws. Verification retains support for version 1. The bounded
  fitter and checkpoint formats are unchanged.
* Added the cumulative likelihood manuscript and review protocol to the
  repository. General equality and arbitrary exact sets remain open.

# PrabhakaR 0.2.3.9003

* Added `mleSetPN()` and `verifyMLESetPN()` for guarded global maximizing
  laws, with separate attainment, escape, critical flats, exclusions,
  multiplicity, outer bounds and field-level verification.
* Added rational geometry and shape tests and a bounded native Student
  comparison on the line. Full recovery requires proof across all five
  families. Incomplete work preserves independent conclusions.
* Existing diagnostics, restricted fits, checkpoints and dependencies
  retain their previous interfaces.

# PrabhakaR 0.2.3.9002

* Added `attainmentPN()` and `verifyAttainmentPN()` for sufficient
  conditions for global MLE existence or nonexistence at the critical
  guard. The result distinguishes a finite unattained supremum,
  an unbounded likelihood and an unresolved question.
* Added a cyclic basis screen to `criticalGuardPN()`. Successful screens
  certify the exact point guard and exclude ties with larger flats.
  Failed screens retain the previous bounds and search.
* Fitting domains, checkpoint formats and dependencies are unchanged.

# PrabhakaR 0.2.3.9001

* Added `criticalGuardPN()` for the sample-dependent lower bound on the
  reduced shape a. It reports exact rational bounds, a witnessing set of
  rows, affine rank, work counts and the geometry at a = 1/2.
* A nonspanning sample has no finite guard. A stopped search with
  unequal bounds leaves the guard unresolved. Computing the guard
  alone does not settle attainment at equality.
* The existing 15 exported functions, their checkpoints and the package
  dependencies are unchanged.

# PrabhakaR 0.2.3

* Fixed a failure in `prabhakar_cm()` when the ordinary value is too
  small to represent but its logarithm can be evaluated accurately.
  For example, `prabhakar_cm(5000, 1, 1, 1, log = TRUE, precision = "auto")`
  now returns -5000. The same correction applies to `precision = "mpfr"`.
* The portable evaluator checks the size of interval midpoints and
  radii before converting them to exact fractions. This avoids a
  low-level FLINT conversion error for extreme inputs. Some ordinary-scale
  MPFR requests that bypassed a conversion limit under directed rounding
  now report `RESOURCE_EXHAUSTED`.
* All 15 exported functions retain their arguments. The 18 registered
  S3 methods and package dependencies are unchanged.

# PrabhakaR 0.2.2

* If the native evaluator declines an eligible batch, `dPN()` now
  retries each distinct finite squared radius in the native evaluator
  before using the portable calculation for that radius. This applies
  to densities, log densities and optional log-density scoring in `rPN()`.
* A new parabolic contour handles additional ordinary and beta models
  with large shifted second indices. For example, with zero location,
  unit scatter, `a = 3`, `alpha = 5/8` and `b = 750`, both scales now
  succeed at `x = 3.5` with `tol = "1e-9"`. The source file
  `inst/density-batch.md` describes the parameter limits, error bounds
  and regression checks. To locate the installed note in R, use
  `system.file("density-batch.md", package = "PrabhakaR")`.
* For log densities, the `fallback` attribute in `dPN()` diagnostics
  records only changes of method. A retry within the same method
  leaves no fallback record for that observation.
* If any of the three bounds used to propose quadrature steps exceeds
  the largest finite double, the portable evaluator uses fixed step
  proposals without converting those bounds to double precision.
  The accuracy checks are unchanged.
* The README illustrates how shape parameters affect univariate and
  bivariate densities and explains the scope of certified error bounds.
  The benchmark tables report results for PrabhakaR 0.2.1.
  The 15 exported functions and 18 registered S3 methods are unchanged.

# PrabhakaR 0.2.1

* License the corrected package, including the incorporated code and
  calibration data, under GPL-3. The earlier local builds remain unchanged.
* Repair the 9042 stationary geometry check on the reported Windows path.
  Exact weighted orthogonalization with GMP vectors replaces a rectangular
  FLINT rational cross-product and matrix solve. Require positive pivots,
  exact leverage bounds, the trace identity and strict anchor inequalities.
* Retain the 15 public functions, 18 S3 methods, numerical kernels,
  checkpoint formats and original tests. Add exact frame regression tests.

# PrabhakaR 0.2.0.9042

* Reduced the public namespace to 15 named functions. All 23 withdrawn
  names remain implemented internally. The 18 S3 registrations and all
  numerical sources are unchanged from 9041.
* Updated help, examples, the vignette, workflow and tests. Inspect a
  trusted completion checkpoint with fitJointPN(..., inspect = TRUE).
  Use verifyCompletePN() to check replay against the intended exact target.
* See migration.md for the complete mapping. Existing scripts that directly
  call withdrawn names require migration or an isolated 9041 installation.

# PrabhakaR 0.2.0.9041

* Shared rational priority queue operations, Gaussian precision checks,
  endpoint commitments and event counting across the compact and adaptive
  completion engines. Preserve queue order when reloading checkpoints.
* Shared exact witness decoding and beta pin and point handling. Kept
  the beta box and vertex calculations separate, along with the density,
  total likelihood and derivative recovery methods.
* Unified finite-scalar and active-shape checks, batch precision settings
  and status messages. Reused input handling for multiple starts, cache
  cleanup, candidate selection and analytical cover checks.
* Retained the 38 named exports and 18 S3 registrations. The 23 functions
  scheduled to become internal in 9042 are deprecated in the documentation.
  See migration.md for alternatives and reproducibility advice.

# PrabhakaR 0.2.0.9040

* Retained all 38 exports, their arguments and the 18 registered S3 methods.
  Native numerical sources and calibration data are unchanged.
* Shared batch diagnostics across moments, posterior moments, observed
  radii, radial densities, probabilities and quantiles. Consolidated tree
  refinements and completion dispatch while retaining historical engines.
* Rejected malformed conversion status fields before sampling. Standardized
  missing-input handling in density, simulation and fitting. Applied one
  fractional-order check to model and pilot summaries. Explicitly empty
  eta arguments and partial object names are rejected.
* Validated recorded targets and history when extracting a completion point.
  Point extraction alone does not replay a checkpoint.
* Replaced release-by-release README instructions with one installation
  and workflow guide. Added a worked vignette and runnable help examples
  for all exports. Distinguished the loaded version from saved record tags.

# PrabhakaR 0.2.0.9039

* Added fitJointPN() for restricted five-family estimation, with replay,
  summaries, optional separate evaluation of a rounded model and inspection
  without an additional batch. All previous exports remain available.
* Changed completeJointPN() to retain the previous tolerance on a restart
  when epsilon is omitted. Specify "1/100" to request the earlier default.
* Added optional exact target matching to verifyCompletePN(). Scalar
  budgets now reject matrix inputs. No numerical search kernel changed.

# PrabhakaR 0.2.0.9038

- Fresh completion and ordinary physical bounds use a conditional cover
  of stationary weights. Verify with `verifyCompletePN()` or
  `verifyGeometryPN()`. Inspect `diagnostics$cover` for the selected
  physical vertex. Its weight hull encloses potential global minimizers
  after exclusions. It can omit other stationary points.
- Use `completeJointPN(X, checkpoint=z, epsilon=z$target, stationary=TRUE)`
  to opt in on a trusted 9037 checkpoint. Add `adaptive=TRUE` for a 9036
  checkpoint. Omit both switches to preserve the recorded method.
  `interiorJointPN(X, tree, stationary=TRUE)` refines a saved ordinary tree.
- The earlier bounds remain available. Large unseeded searches defer
  pairwise refinement on broad single-vertex comparisons. There is no
  uniform time guarantee. See `inst/stationary38.md` for the derivation,
  computation limits and the scope of the reported weight widths.

# PrabhakaR 0.2.0.9037

- Use `completeJointPN(X, accelerate=TRUE)` for the preliminary stage
  and adaptive ordinary-tree refinement. Fresh unseeded calls with
  acceleration disabled use the geometric and shape bounds directly.
- To upgrade a trusted 9036 completion record, use
  `completeJointPN(X, checkpoint=z, epsilon=z$target, adaptive=TRUE)`.
  Omit the adaptive argument to resume any supported engine in place.
- Linked stationary enclosures now handle nearly saturated relative
  widths. Linked rectangles support the same split budget as ordinary
  rectangles. See `inst/linked37.md` and `inst/adaptive37.md`.
- A determinant bound handles certain small designs. A fourth-order
  rule reduces the asymptotic geometry depth per path. The exhaustive
  search can still take exponential work. See `inst/completion.md`.

# PrabhakaR 0.2.0.9036

- The optional preliminary search compares the entire ordinary family
  with a feasible incumbent. Use `interiorJointPN(..., reciprocal=TRUE)`
  to run this method on a saved schema-3 tree.
- The completion engine uses shape bounds in physical coordinates,
  one-corner comparisons, and Student supports. The third-order stopping
  test, critical-data treatment and earlier fallbacks remain available.
- `boundGeometryPN(..., family="ordinary", splits=96L)` also accepts
  broad rectangles. Always inspect status and total gap.
- Trusted 9032 through 9035 checkpoints resume under their recorded engines.
  Start a new search to apply the new bounds. See `inst/completion.md`.
  Total work can still be exponential.

# PrabhakaR 0.2.0.9035

- The bounded joint search tests Student, linked and ordinary shape boxes
  using stationary weight enclosures and the full joint Hessian. It retains
  the beta certificate, the scalar tests and the critical-data allowance.
- On strict data a third-order bound reduces the asymptotic geometry depth.
  The total work can still be exponential. See inst/completion.md.
- Use boundGeometryPN() and verifyGeometryPN() for a single rectangle.
  A restricted result gives no assurance about the other shapes or families.
- Existing completion records from 9032, 9033 and 9034 use their original
  replay engines. Start a fresh run for the new procedures.

# PrabhakaR 0.2.0.9034

- Fresh calls to `completeJointPN` use a quadratic bound on the cost of
  fixing geometry, spectral weight bounds and a bounded best-first queue.
- A simultaneous beta score and Hessian certificate can eliminate all
  remaining geometry splits. A separate scalar test proves Gaussian
  optimality on some univariate samples including critical cases.
- The original public arguments, optional schema-3 acceleration, exact
  rational witness and verification interface remain available. Earlier
  9032 and 9033 checkpoints retain their own replay engines.
- See `inst/completion.md` for proofs, scope, costs and limitations.
  The full bounded problem can still require exponential work.

# PrabhakaR 0.2.0.9031

- `interiorJointPN` continues trusted schema-3 trees from 9029, 9030
  or 9031. It retains the feasible incumbent and all other family bounds.
- Ordinary cells use a common refinement of the four alpha grids,
  sharper shape and log-ratio bounds and additional alpha chords.
  See the six installed notes ending in `31.md` for derivations and scope.
- `verifyTreePN` replays each batch in order using its original method.
  An open gap remains possible. A value certificate applies to the
  bounded five-family prototype. It asserts no exact parameter solution.

# PrabhakaR 0.2.0.9030

- `accelerateJointPN` continues schema-3 prototype checkpoints from 9029 or
  9030. It adds curvature bounds for ordinary shapes, adaptive refinement
  effort and strictly verified incumbent corrections.
- `tightenGeometryPN` bounds stationary location and scatter using the
  tie-preserving shape cover and exact rational witness checks.
- `verifyTreePN` replays legacy and accelerated batches in their recorded
  order. Keep trusted checkpoints and the original observations.
- The target is a total negative log-likelihood value on a bounded model.
  A finite search can return `open_gap`. No result asserts exact optimality.

# PrabhakaR 0.2.0.9029

* Retain the complete bounded search with keep_tree=TRUE. Record parent
  links, closed leaves, ordinary refreshes, cached prices and batch controls.
* Add regionsJointPN for exact threshold comparisons, clipped shape pieces
  and stationary geometry bounds. Use refineJointPN for resumable splits and
  optional incumbent probes, and verifyTreePN for fresh replay.
* Preserve complete 9028 model records. Start new trees from the observations.

# PrabhakaR 0.2.0.9028

* Set the prototype total NLL limit to 3 with a 180-second joint budget.
  Expose gap_cap for a stricter target. Keep the 0.01 regional controls.
* Extend the bounded joint likelihood proof with a shared ordinary-shape
  search and an in-memory cache of profile bounds. Add a parabolic
  inversion kernel and stationary bounds using the mean weight.
* Preserve prior 9027 model records. An open gap remains inconclusive.

# PrabhakaR 0.2.0.9027

* Introduce moving-box and bounded joint value certificates.

# PrabhakaR 0.2.0.9026

* Add certifyPN and verifyPN for computing and checking bounds on the
  global infimum of the total negative log-likelihood in supported
  Student problems and fixed-shape beta, linked and ordinary problems.
* Retain the previous 20 exports and preserve the engine tags of
  complete schema-1 model records through 0.2.0.9025.

# PrabhakaR 0.2.0.9025

* Add an optional reserve for a second search in a symmetric exponential
  chart on fixed Student models in dimensions 1 to 8. Only interval
  improvements can replace the finished candidate. See allocatePN.
* Accelerate eligible ordinary scalar totals with a shared midpoint
  Mellin contour and a precision scout on the requested MPFR grid.
* Try a capped derivative residue sum at selected large beta arguments.
* Allow earlier joint half steps with finish controls joint = TRUE and
  backtrack = TRUE. The default order of proposals is unchanged.
* Retain all 20 exports and intact schema-1 models through 9024.

# PrabhakaR 0.2.0.9024

* Try a capped, positive series for eligible beta derivatives when
  fast_derivatives is enabled. Keep the original tolerance checks.
* Add optional joint shape and geometry proposals to the final stage of
  linked, beta and ordinary searches with free bounded shapes.
* Add split = "protected" to allocatePN. Report each first iteration,
  the minimum finishing reserve and any shortage of calls.
* Retain all 20 exports and intact schema-1 models through 9023.
  The default split is fixed and the new joint option defaults to FALSE.

# PrabhakaR 0.2.0.9023

* Add split = "adaptive" in allocatePN. Preserve the default fixed split.
  Record decisions separately from the exact endpoint comparisons.
* Try direct MPFR for tight final scalar requests. Validate scalar
  precision, field structure and independent endpoint readback.
* Add matrix-free Student proposals and a scaled gradient fallback
  above the dense Hessian limit. Keep strict interval descent.
* Retain the 20 exports and support intact schema-1 models through 9022.

# PrabhakaR 0.2.0.9022

* Opt into final interval comparisons and guarded refinement in searchPN
  and allocatePN. The latter reserves calls inside the existing cap.
  The original search results remain visible. Use the finish element
  for the final candidate and its separate work record.
* Add a constrained joint Newton proposal for bounded Student fits.
  Keep previous defaults, the native evaluator and all 20 exports.
* Accept intact schema-1 models through 9021.

# PrabhakaR 0.2.0.9021

* Recover eligible ordinary derivative rows inside the existing joint pass.
  Use a smaller guarded coefficient table when its companion rows defeat
  the common upper band. Try an unrotated gamma bound on qualifying tails.
* Validate the two new method labels and their term counts in R.
  Keep one observation order, deadline, aggregation and output conversion.
* Accept complete, unmodified 9020 model records.

# PrabhakaR 0.2.0.9020

* Reuse validated search inputs and local scatter and shape calculations.
* Add a restricted wider contour retry for high-precision derivatives.

# PrabhakaR 0.2.0.9019

* Added shared derivative tables for ordinary point likelihoods. Use
  fast_derivatives = TRUE at order 1 or 2. Search and allocation use this
  option for their derivative assessments. The direct default is unchanged.
* Added a tolerance-guided trial on the requested precision grid to both
  accelerated modes, with ordinary scheduling on a miss. The CPU budget
  remains soft. Rounding and decisions at close ties can change.
* Preserved all 20 exports and schema-1 records from 0.2.0.9018.

# PrabhakaR 0.2.0.9018

* Accelerated order-zero ordinary point likelihoods using local moment
  tables, rigorously bounded Taylor remainders and earlier tail evaluation.
* Preserved the exact normalized first moment at zero. Added same-precision
  fallback for a failed storage check after an accelerated evaluation.
* Enabled the new routes in fitting. Direct nllPN calls use the previous
  path unless accelerated = TRUE is requested.
* Retained the existing derivative and regional routines, the exports,
  and schema-1 model compatibility through 0.2.0.9017.
* Tightening or changing enclosures can change rounding and near-tie decisions.
  CPU budgets remain soft.

# PrabhakaR 0.2.0.9017

* Fixed redundant shape polls in bounded fits at exactly equal text
  coordinates. Distinct rationals remain distinct even if their
  binary64 displays coincide. Limited searches can return better points.
* Added optional cpu_seconds to allocatePN(). Check process CPU before
  each automatic start and additional evaluator call. Retain any verified descent if time
  expires during a poll or polishing. The limit is soft.
* Added an experimental progress strategy. The default remains adaptive.
* Avoided repeated array permutations in the weighted geometry update
  and unused summary calculations in total likelihood evaluations.
* Kept the previous request-only interface and schema-1 model records
  through 0.2.0.9016.

# PrabhakaR 0.2.0.9016

* Added allocatePN() with a protected, polished initial path, a shared
  existence decision, a hard request budget for additional starts,
  three allocation rules and separate work counters.
* Retained EM extrapolation and shape poll state between scheduling turns.
  Challengers can displace a valid initial fit only by strict interval descent.
* Preserved the existing fitPN() and searchPN() defaults and earlier
  schema-1 model records through 0.2.0.9015.

# PrabhakaR 0.2.0.9015

* Added searchPN() with shared screening, deterministic starts, bounded
  shape starts, a univariate concentration window and exact endpoint comparison including incomplete results.
* Added geometry refinement, interval curvature checks and one-sided
  first-order diagnostics for the specified constraints.
* Reduced fitPN() trace and tolerance overhead and retained the numeric
  vector path during bounded searches. Bounded shape containers may
  now remain vectors. Use named double brackets for individual entries.
* Preserved schema-1 models through 0.2.0.9014.

# PrabhakaR 0.2.0.9014

* Added fitPN() with exact affine concentration checks, explicit
  unboundedness witnesses and conservative undetermined results.
* Solved the Gaussian problem in exact fractions and distinguished
  exact, rounded and unavailable binary64 models.
* Added non-Gaussian EM and bounded shape search with strict interval
  descent. The estimator exposes numerical stops and makes no global
  claim for these candidates. The estimatePN() pilot is unchanged.
* Preserved schema-1 model records through version 0.2.0.9013.

# PrabhakaR 0.2.0.9013

* Added a positive Kummer quotient for beta posterior moments when the
  direct Laplace calculation cannot supply a bound.
* Refined regionPN() decisions for exact scalar inputs with relative
  intensity below one. Use display = TRUE to replay rounded coordinates
  conservatively. Scaled enclosures preserve tiny positive endpoints
  and narrow profile gaps. Scalar requests also report scaled bounds
  for endpoints that exceed the binary64 range.
* Removed rectangular rational matrix products from a geometry test and
  the external derivative reference. Retained the derivative tolerances.
* Preserved all 17 exports and schema-1 model tags through 0.2.0.9012.

# PrabhakaR 0.2.0.9012

* Extended nllPN() to orders 1 and 2 on all five canonical families.
  The total, intrinsic gradient and dense Hessian or requested Hessian
  products share one storage format with absolute bounds per entry.
* Added gradient signs, stationarity exclusion, interval pivot counts,
  curvature classification and per-observation method diagnostics.
* Added a differentiated tail bound and a positive Kummer series on the
  beta face. Checked every MPFR derivative readback as an exact dyadic.
  Unresolved derivatives have no partial output.
* Retained the order-zero result contract and all 17 exports. Intact
  schema-1 records through 0.2.0.9011 retain their original tags.
  The experimental estimator is unchanged.

# PrabhakaR 0.2.0.9011

* Added nllPN() for the total negative log-likelihood at a fixed model,
  with an absolute error bound including summation and storage. Order zero
  supports automatic MPFR promotion and a second tail calculation on the
  ordinary and beta strata. Diagnostics record recovered observations.
* Added regionPN() for the joint fractional shape region. Obtain both
  kurtosis endpoints, signed vertical margins and conditioning diagnostics.
  Inspect the active model to disambiguate a rounded boundary.
* Preserved all 15 earlier functions, schema-1 records through 0.2.0.9010
  and the experimental status of estimatePN(). Added two public functions.
  Nested row binding of likelihood diagnostics preserves MPFR values.

# PrabhakaR 0.2.0.9010

* Fixed an integer overflow in MPFR batch readback on affected Windows
  systems. The existing zero-safe converter checks exact zeros and
  nonzero entries together, including absolute error bounds.
* Added regressions for exact, mixed and automatically promoted output
  and kept all 15 public functions. Complete schema-1 records from
  0.2.0.9009 retain their original engine tag.
* Marked the unused internal shape-jet entry point with the C++17
  maybe_unused attribute.

# PrabhakaR 0.2.0.9009

* Kept 15 public functions. Complete schema-1 models through 0.2.0.9008
  retain their original engine tag. Keep complete records for replay.
* Added bounded recovery for two numerical resource refusals on the log
  density scale. Inspect `attr(result, "fallback")` on diagnostic output.
  Other failures propagate. The tolerance is unchanged.
* Reworked Student fractional summary rounding and reentry. Require a
  sign-resolved interval for nontrivial log moments of mean-one precision.
* Reused exact determinant computation. Model inspection tolerates an
  unrepresentable optional unit-determinant display. Simulation still
  checks floating-point resolution independently.
* Consolidated batch precision controls, MPFR assembly and public text
  limits. Oversized valid numerals use RESOURCE_EXHAUSTED. Malformed
  numerals use INVALID_INPUT. Catch package checks with PN_error.
* Edits, incomplete schemas and ordinary data-frame conversion drop
  diagnostic provenance. Full row subsets remap row-specific attributes.
* When the Gaussian family is explicitly specified and radial phase is
  unresolved, use the fixed-geometry Gaussian profile scale before the
  projected score update. Preserve the separate small-sample warning.
* Added the experimental student_rescue pilot for extreme spread in
  Student or automatic estimation. See help(estimatePN) and inspect
  fit$rescue. An automatic Student restriction does not identify the law.
  Small heavy-tailed samples can still give severe errors. No uncertainty,
  optimization or uniform recovery guarantee accompanies this fit.

# PrabhakaR 0.2.0.9008

* Added posteriorPN() for real moments of normalized or raw mixing
  precision given each observation, with a default of E[T | X = x].
* Added exact posterior integrability checks, certified linear and
  log output, and diagnostic handling of divergent and unresolved rows.
* Retained schema-1 model replay through 0.2.0.9007.

# PrabhakaR 0.2.0.9007

* Use `projectPN()` for affine transformations, linear contrasts and
  ordered marginal models. The projected model retains the active
  precision law. Diagnostics describe the representation of the new
  location and scatter.
* Use `radiusPN()` to evaluate standardized distances of observed
  points under the mean-one precision convention. Squared distances and
  logarithms are available. The absolute tolerance applies to the selected
  output scale.
* Complete schema-1 models from versions 0.2.0.9000 through 0.2.0.9006
  retain their historical engine tags when validated and reused. Keep the
  complete model record for serialization.
