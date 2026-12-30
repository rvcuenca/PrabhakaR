# Global maximum likelihood for Prabhakar–normal laws
## Mathematical development and comparative evidence for 0.2.3.9004

December 30, 2026 • Research candidate for independent review

### Question and scope

For an affinely spanning multiset of observations, impose the smallest safe lower shape bound on the reduced law. Let B denote the largest likelihood approachable by leaving every compact geometry region. Let L be the full supremum, suppressing the same normal constant in both values. The practical question has two parts. Does some finite law attain L? Can we give exactly all such laws and their parameter representations?

Strict improvement over B establishes existence. A finite fit equal to a valid upper bound on B also suffices, because either L is larger or that fit attains L. Equality of L and B alone settles neither question. Rank deficiency instead gives unbounded likelihood by Gaussian collapse. For every empty-set certificate with finite supremum one needs both an escaping sequence and a proof against all finite competitors. This distinction determines the design of the separate output fields.

### Development by argument

1. **All dimensions and geometries.** Sections 1–5 use positive supporting weights, determinant expansions in affine bases and ordered pivot coordinates. Every potentially singular product has nonnegative powers after the guard is imposed. A positive limiting face needs active critical cuts. This treats motion of the location, scatter spectrum and shape together. The finite enclosure procedure for values has a weaker output than a complete set certificate.
2. **Exact recovery and limits.** Sections 8–10 give both inclusions for a noncompact continuum, an exact shear/rank decision and a paired example. For 64 observations in dimension seven, changing one coordinate preserves the value and escape equality while destroying all finite fits. Companion computations validate the changed block ranks, residual inequalities, corrupted-weight rejection and 255 centers with Hausdorff error at most 1/16. Use arbitrary integers for the scale 2^(-34000). Converting to double destroys the example. Sections 14–15 add a countable construction with no unknown optimal value in the selection predicate. It exhausts positive weights, prunes using recorded feasible lower bounds and takes a nested intersection on each compact box before union. Compact preimages give the reverse inclusion even when maximizers form a continuum. Finite emptiness on one box does not decide emptiness on their union.
3. **Parameter representatives.** The inverse map separates normalization, cancellation, chart sources and original positive generator indices. At the critical guard a Gaussian has a face and an edge of representatives. A critical Student law has an interval. The extra canceled source of a higher Student law may lie outside this cube. Section 15 describes all cases. Version 2 returns normalized chart boxes for every finitely recovered law. Count laws before expanding boxes.
4. **Low shape and escape.** Section 16 uses v = a + z and delta = a(1−z)/v. The shifted first shape a+1 permits a half-order margin in a negative moment uniformly to zero. The scaled radial profile has a continuous limit and an absolute error of order x^(-1/2). When the limiting coefficient vanishes this cannot certify a logarithmic error. The three-term comparison from Boundary-Rates controls the simultaneous approach to Gaussian cancellation. Without the guard the maximal compact-scatter blowup has power n−mp, where m is the largest multiplicity and p = d/2. The Student path with shape A+epsilon gives a factor t^((n−m_F)epsilon) along a collapsing critical flat. This is why pointwise replacement of the shape can give a wrong limiting comparison.
5. **Stationarity and termination.** The comparison of all weighted fits retains singular and nonisolated candidates automatically. On each smooth face free scores must vanish and every incident one-sided direction must be checked. Theorems 11–12 use fixed multiplicities and varying distinct sites. For d at least 2 and G at least d+4 the stated attainment certificates cover almost all configurations. The line threshold is seven. For generic recovery with a finite uniqueness or emptiness certificate use G at least max(d+4,9), or eleven on the line. Exact algebraic arithmetic or refinable data with the required rank information, strict margins and effective enclosures matter. These statements give neither a finite bound at an arbitrary exceptional point nor a fast package algorithm.

### Adversarial checks of the research brief

| Lead | Attempted failure and resolution | What the implementation can use |
|---|---|---|
| §2 strict comparisons | A single heaviest site is unsafe. At (0,1,9) the products differ. The score resultant in §18 excludes a finite critical Student optimum, while a linked witness gives fourth power of the ratio between 1.0727 and 1.0728. Raw and normalized scatter differ by the precision mean. | All heaviest sites under the work limit. Linked rational powers, Student and beta lower bounds, Gaussian signs. The 620 archived trials pass a separate arithmetic check. The software searches from the data. |
| §3 modal interval | Recheck both endpoint signs and polynomial tails. Justify existence of the modal normalization. Loss outside the interval is paid by every copy of the offending site. | The least multiplicity exponent strictly improves the single-row condition at sites 0,5,6 with counts 5,2,3. Strict code may abstain at the theoretical endpoint. |
| §4 empirical radii | Transplanting the old A at most 1 theorem above its range is invalid. Below one the x/A bound has the wrong direction. The reciprocal-gamma Jensen step must change for 1<p<2. Monotonicity near a unit split also fails. | §17 gives a dimension-dependent normalization, second bound for wide splits and a separate rigidity proof for escape. Counts 3,5,5,5,5 pass a strengthened test. Negative individual exponents invalidate clipping. |
| §5 translates | A negative coefficient does not refute positivity. Retain rank constraints even when optimal reference masses are unknown. | §19 replaces a single derivative bound by two slopes. The proof allows arbitrary valid group bounds and block length. The program tries a fixed small list, exact interpolation and nonnegative coefficients. Independent clearing and evaluation reproduce eight additional empty sets. |
| §6 obstruction | A relaxed vector can put positive weight at a radius where an actual score must vanish. The original relaxation admits counterexamples even after higher-order refinement. | The archived computation found 2,794 mean and 142 site obstructions alongside 188 already resolved line records. §20 proves a sharper common-geometry condition. No exclusion is inferred from the failure of a sufficient condition. |
| §6 transfer | One surviving root interval supplies only an upper count unless existence, true value comparison and other families are controlled. A symmetric pair requires a proof excluding the center and every additional winner. | A tighter envelope and rational partition on the full hull suffice in separated cases. Degrees 9 and 25, scale monotonicity, strict finite trials and reflection validate counts 1 and 2. Native leaves 4 and 8 differ from the older independent covers of 8 and 18. Cover size has no inferential meaning. |
| §§7–8 implementation | Exact trial identity and computational search are different obligations. Rounding a rational witness changes its likelihood. | The checker binds integer proposals to their rational laws. Independent checks include a signed beta Taylor lower bound and a separate public evaluator check. A different valid certificate can pass. No authentication claim is made. |

### Matched evaluation

The acceptance plan was committed before tuning. The historical order is the original oracle order. The 3,124 lines and 785 triangles contain repeated and reflected designs. There are 2,119 historical classes after the stated symmetry and replication grouping. The unit of the comparison remains one row per frozen design. The 24 scaling inputs, five external simplexes, two separated inputs, six adversaries, sixteen moment curves, eight each balanced, duplicated and deficient inputs add 77 public rows. The independent holdout draw followed software selection, used OS-derived seed 245050083 and retained all 32 draws with no rejection. There were no earlier exposed holdouts used to choose the software. The released seed and rows now support regression replay only.

| Cohort | Rows | Decisions .9003 | Decisions .9004 | Complete sets .9003 | Complete sets .9004 |
|---|---:|---:|---:|---:|---:|
| Historical lines | 3,124 | 1,893 | 2,513 | 188 | 222 |
| Historical triangles | 785 | 620 | 628 | 546 | 595 |
| Scale and budget | 24 | 21 | 21 | 6 | 6 |
| Higher simplexes | 5 | 0 | 5 | 0 | 5 |
| Separated | 2 | 2 | 2 | 0 | 2 |
| Adversarial | 6 | 2 | 5 | 0 | 1 |
| General-position curves | 16 | 4 | 4 | 0 | 0 |
| Balanced | 8 | 8 | 8 | 8 | 8 |
| Duplicated | 8 | 8 | 8 | 8 | 8 |
| Deficient | 8 | 8 | 8 | 8 | 8 |
| Held out | 32 | 9 | 9 | 5 | 5 |
| Total | 4,018 | 2,575 | 3,211 | 769 | 860 |

| Version | Attained | Finite unattained | Unbounded | Existence unresolved | Exact nonempty | Exact empty | Set unresolved |
|---|---:|---:|---:|---:|---:|---:|---:|
| .9003 | 2,044 | 503 | 28 | 1,443 | 238 | 531 | 3,249 |
| .9004 | 2,672 | 511 | 28 | 807 | 321 | 539 | 3,158 |

The two endpoint comparisons use independent reference computations subject to the analytic premises in the matrix. For each version, all decided attainment outcomes and all complete set classifications, including family and count, matched their references. Each of these two comparisons has zero incorrect, zero unverified and zero failed rows under that grading rule. The remaining rows are unresolved. That statement does not grade every internal enclosure or intermediate claim. Field-level evidence and its limits must be considered separately before any review pass. The holdout shows no gain. The historical gain of 628 and 83 is conditional on the development grid. Its 778 additional Gaussian exclusions overlap the decisions.

The public and held runs used the same R environment, compiler flags, case order, limits, single-thread settings and warm-up, with separate installs. Per-arm process peaks, object sizes, replay and median times and the five outcome columns appear in runs/summary.csv. Its time columns are repeated for the two endpoints. Do not add them twice. Total call times were 67.623 and 83.552 seconds, with 75.419 and 93.084 additional replay seconds. Public peak RSS was 323,356 and 308,032 KiB. Held peaks were 169,040 and 171,404 KiB. No aggregate arm or cohort call-time or memory threshold was crossed. Separated-case replay rose from 0.024 to 0.148 seconds. It now checks a rational hull cover and up to 305 moment orders in R. Additional exact work also increased line time. One timed call per row on a shared host with concurrent compilation is insufficient for speed inference.

### Reproduction, attempts and boundaries

Use qa/REPRODUCE.md in the verification archive. Raw CSV and RDS records, the seed and session logs accompany the stratified table. The grade generator reads fresh proofs in qa/reference-grid.py, qa/extra.py, qa/independent.R and qa/radial-reference.R. The original 620 trials are reference inputs only. The installed code neither imports them nor uses design identifiers. Exact determinants, algebraic isolation and reflection justify the separated counts independently of the proposal implementation.

The API comparison matched 20 exports and 21 S3 registrations with formals. The versions inspected and resumed each other's one-event checkpoints. The continued two-event state matched a fresh two-event search modulo batch history and checksum. All 4,018 schema 1 records replayed with .9004, preserving their conclusions. Schema 2 is intentionally rejected by .9003. Tests include wrong data, altered proofs, altered representative boxes, tiny budgets and changed checkpoint state. These are controlled stops between events. No atomic file-write guarantee follows.

The attempt ledger is in record/ATTEMPTS.md. The Linux package check completed the manual, vignette and 89 test scripts. Native Windows execution is outstanding. The Windows kit records a new check on a separate host. Review decisions and closure audits belong outside the candidate hash. This report assigns no review pass. The cumulative register specifies what the software and theory still leave open.

### Supplemental field verification

The external field checker reads each saved result without loading the package. For each arm it reconstructed the 3,990 complete guards, 10,268 critical flats and all 3,083 decided critical Student slice outcomes on the line. It checked the claimed strict escape comparisons, exclusions on unresolved sets, empirical matrices, cutoff applicability, slice coordinates, multiplicities and value formulas. It also checked the 640 closed parameter boxes for the 323 returned winning laws across 321 nonempty .9004 results. It uses the primary independent proofs for global attainment and winning families. Details, exact arithmetic, coverage and residuals are in qa/fields.md and runs/fields.log. These checks exercise the recorded inputs. They cannot establish that every branch is correct on all supported inputs.

The Linux build regenerated the vignette and reported that previously generated files were ignored. The check printed a network diagnostic for the CRAN index. The installed dependencies were available and the check completed with Status OK. Neither message establishes a current CRAN submission result.
