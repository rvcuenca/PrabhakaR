\name{mleSetPN}
\alias{mleSetPN}
\alias{verifyMLESetPN}
\alias{print.PN_mle_set}
\title{Certify Maximizing Laws at the Critical Shape Guard}
\description{
Tests sufficient conditions for existence, escape, exclusion and complete
recovery of maximizing Prabhakar-normal laws. Uses all five families with
free location and positive definite mean-one scatter. This domain differs
from the bounded search in \code{\link{fitJointPN}}.
}
\usage{
mleSetPN(x, ..., max_flats = 10000L, max_work = 10000000L,
  max_windows = 10000L, max_pairs = 1000000L, max_basis = 1000L,
  max_prefix = 305L, max_direction = 32L, max_centers = 64L,
  max_moments = 305L, max_degree = 32L, max_refine = 1024L,
  max_bits = 2097152L)

verifyMLESetPN(x, certificate, ..., details = FALSE)

\method{print}{PN_mle_set}(x, ...)
}
\arguments{
\item{x}{Plain finite numeric observations as in \code{\link{criticalGuardPN}},
one row per observation. A vector denotes univariate data. Up to 1000 rows
and 8 variables. For printing, a result from \code{mleSetPN}.}
\item{...}{Reserved. Use full argument names for controls.}
\item{max_flats, max_work, max_windows}{Nonnegative integers as in
\code{\link{attainmentPN}}, applied separately to the original and
normalized passes. The tie search has its own flat and work allowances.
Caps are 1000000, 1000000000 and 1000000.}
\item{max_pairs}{Site pairs allowed for the optional component calculation.
Cap 1000000. Simplexes have known components.}
\item{max_basis}{Primitive labeled rows allowed for the balancing proposals.
Cap 1000.}
\item{max_prefix}{Last order in the independent-flat power test. Cap 1024.}
\item{max_direction}{Last Gaussian derivative order. Cap 64. One further
moment may be used for a tail bound.}
\item{max_centers}{Trial centers for Student comparisons. Cap 128. A spare
slot also enables a separate reflection trial.}
\item{max_moments}{Last order for transferring a line comparison to the
full domain. Cap 1024.}
\item{max_degree}{Degree limit for the two-cycle calculation. Cap 64.}
\item{max_refine}{Binary subdivision depth for isolation and comparison.
Cap 4096.}
\item{max_bits}{Integer width budget in bits for optional large arithmetic.
Cap 4194304. See Details.}
\item{certificate}{A complete, unedited version 1, 2 or 3 \code{PN_mle_set} object.}
\item{details}{Logical. Return a record of verified fields.}
}
\details{
The guard \eqn{A_X} applies to every reduced shape with a free
\eqn{a}. The Gaussian is included. Observations are exact stored binary
values. Normalization retains dimensions, labels and row order. Uniform
replication preserves the maximizing laws. The additional pass works on
sorted sites after dividing all counts by their greatest common divisor.
The original pass preserves the decisions of \code{\link{attainmentPN}}.

The critical Student line calculation requires at most 64 primitive rows. It tries squared
adjacent gaps and unit scatter, powers of ten from 10 to 1000000 and gap
fraction 9/10. Only a full-domain transfer and exhaustive stationary and
escape comparisons can give an exact Student set. A Student subproblem
can be solved while the full problem remains open.

Version 2 adds a line witness search using up to 64 sites, at most eight
starts per family and 160 iterations, subject to \code{max_centers} and
\code{max_refine}. The escape product uses every heaviest site within
\code{max_centers} and \code{max_windows}. Separate limits on the cell
cover are 4096 visits within \code{max_pairs}, depth 16 and 80 scale
splits within \code{max_refine}. Grouped translates use lengths at most
five within \code{max_prefix} and charge \code{max_work} separately.
The radial test and trials use \code{max_bits}. Replay checks retained
rational proposals independently of floating point discovery.

Version 3 compares feasible line trials against all critical Student
winners and can bound the whole slice by nearest-site distances for
equal counts. Point escape intervals require proof that every critical
flat is a point. These use at most 32 distinct off-site vectors and
32 refinement steps within the work, basis, center, window, refinement
and bit allowances. Extra grouped comparisons use lengths through
1024 within \code{max_prefix}, with separate work and bit screens.
A critical-flat mass bound also uses \code{max_basis}. An exclusion
of Student at the guard leaves larger Student shapes eligible.
See the installed note for exact charges, bracket units and signs.

Zero disables the corresponding optional work. Limits apply to the
specified stages. Exact input conversion, small rational operations,
empirical geometry, outer bounds, mandatory legacy arithmetic and library
scratch space have separate costs. These are neither time nor memory
limits. Budget exhaustion retains independent conclusions. The returned
object contains the data. For assumptions, resource accounting and the
proof rules see \code{system.file("mle-set.md", package="PrabhakaR")}.
}
\value{
\code{mleSetPN} returns a \code{PN_mle_set} list with these fields.
\describe{
\item{schema, domain, data, control, sites}{Version, domain, original data,
limits, distinct sites, row map, counts, primitive counts and replication.}
\item{guard, guard_complete, guard_bounds}{Rational strings or missing
values. Rank loss leaves the guard undefined.}
\item{ties_complete, flats, dimensions, points_only}{Whether all critical
flats were found, lists of site indices, affine dimensions and whether
only points are critical. Missing means undecided.}
\item{attainment}{One of \code{attained}, \code{nonattained} (finite
supremum), \code{unbounded} or \code{unresolved}.}
\item{escape, student_escape}{Comparison with the full escape supremum
(\code{strict}, \code{tie}, \code{unknown} or \code{inapplicable}) and
whether equality of full and critical Student escape levels is proved.}
\item{mle_set, maximizers, coverage}{An \code{exact} nonempty list,
an \code{empty} list, or \code{unresolved} with \code{NULL}. Coverage
lists the five families when the full set is determined.}
\item{representatives}{Versions 2 and 3. Per winning law, closed boxes in
coordinates \eqn{(1/a,a/k,\alpha)} with rational endpoint pairs.
Use the corresponding mean-one geometry. Empty list for an empty set,
\code{NULL} for unresolved recovery.}
\item{multiplicity}{A lower bound on distinct laws, an exact count when
proved and an optional strict lower bound on center separation.}
\item{value}{Symbolic negative log likelihood for resolved sets. In the
formulas, \eqn{p=d/2}, \eqn{s=A_X+p}, \eqn{K_A=\Gamma(s)/\Gamma(A_X)}
and \eqn{B_{St}} omits the common normalizing factor.}
\item{excluded_families, excluded_slices, student, cutoff}{Exclusions,
a separate critical Student comparison when computed on the line, and
the scope of a sufficient cutoff theorem. No numerical cutoff is claimed.}
\item{outer}{When the guard is known, the convex hull generators, upper
scatter in positive semidefinite order and precision moment bounds.}
\item{proof, stops}{Reproducible evidence and incomplete steps.}
}
Coordinates use lower triangular column order and mean-one precision
moments of orders 2 through 15. Algebraic coordinates give a defining
polynomial, a rational root isolator and polynomial coordinate maps,
all in descending powers. Intervals are enclosures only.

\code{verifyMLESetPN} replays the proof with the recorded limits, returning
a logical indicating a valid record. This includes a valid record of
partial conclusions. It never endorses an unresolved field.
With \code{details=TRUE} the list contains \code{valid} and a named
\code{verified} vector with \code{TRUE} for proved fields and \code{NA}
otherwise, or \code{NULL} on rejection. Malformed observations raise an
error. The print method returns its input invisibly.
}
\examples{
x <- c(0, 0, 0, 1, 1)
a <- mleSetPN(x)
a$maximizers[[1]]$Omega
verifyMLESetPN(x, a, details = TRUE)
mleSetPN(c(0, 0, 0, 1))$attainment
}
