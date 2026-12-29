\name{criticalGuardPN}
\alias{criticalGuardPN}
\alias{print.PN_guard}
\title{Compute the Critical Shape Guard from Affine Concentration}
\description{
Diagnose concentration on proper affine subspaces before fitting a
Prabhakar-normal model. Reports an exact threshold for the reduced
shape \eqn{a}, a rank deficiency, or rigorous bounds when enumeration
stops early. No model is fitted.
}
\usage{
criticalGuardPN(x, ..., max_flats = 10000L, max_work = 10000000L)

\method{print}{PN_guard}(x, ...)
}
\arguments{
\item{x}{A plain numeric vector for one variable, or a numeric matrix
or data frame with plain numeric columns. Supply 1 to 1000 finite rows
and 1 to 8 variables. Columns with names require unique nonempty names.
A row is an observation, including each repetition. For printing,
supply the returned \code{PN_guard} object.}
\item{...}{Supply options by their full names. The print method ignores
extra arguments.}
\item{max_flats}{Whole number from 0 to 1000000. Maximum number of
basis prefixes processed across the search. Each prefix can test
many extensions at once.}
\item{max_work}{Whole number from 0 to 1000000000. Cumulative work limit
for the same search. Processing a prefix of length \eqn{k} costs
\eqn{n(d-k+1)k^2} units for \eqn{n} observations in dimension \eqn{d}.}
}
\details{
Coordinates are interpreted as the exact stored binary numbers.
Rounding prior to the call can change the affine rank and the guard.
Exact decimal strings and factors are unsupported.

For an affinely spanning sample, let \eqn{m(F)} count the observations
on a proper affine subspace \eqn{F} of dimension \eqn{r(F)}. The guard is
\deqn{A_X = \max_F \frac{d\,m(F)-n\,r(F)}{2(n-m(F))}.}
It is the least positive \eqn{a} for which every such flat satisfies
\eqn{(2a+d)m(F) \le n(2a+r(F))}. The point of largest multiplicity
gives a positive lower bound. For one variable, with largest count
\eqn{m}, the answer is \eqn{m/(2(n-m))}.

It suffices to check flats spanned by sample rows. Replacing an occupied
flat by the affine hull of its observations preserves its count and
can only decrease its dimension. The search groups all one-dimension
extensions of a prefix by exact proportionality after eliminating the
current span. An increasing greedy basis reaches every required flat.
At fixed dimension the threshold increases with count. Bounds on counts
from rank and independent blocks can therefore eliminate entire dimensions.

For \eqn{G\ge\max(16,2d+1)} distinct sites with \eqn{d\ge2}, a
preliminary cyclic basis test can prove the point guard
\eqn{dm/(2(n-m))} and exclude ties on larger proper flats.
Each cyclic block of \eqn{d+1} sites in first-occurrence order must
remain a basis under any single exchange with an outside site.
For every \eqn{0<r<d} the largest \eqn{\lceil (G-1)r/d\rceil}
multiplicities must sum to less than \eqn{m+(n-m)r/d}.
If either check is inconclusive the ordinary bounds and search apply.

Both limits apply to this enumeration. Validation, rank, point counts
and preliminary bounds are outside these limits and may settle a case
even with zero budgets. Neither limit bounds elapsed time or memory.

The comparison at \eqn{a=1/2} concerns the existing restricted domain
of \code{\link{fitJointPN}} with free location and positive definite
scatter. A guard above that endpoint implies unbounded likelihood
there, since the Student family is included. Equality is critical.
A guard below the endpoint gives strict dispersion. The diagnostic
does not change that domain. Computing \eqn{A_X} alone does not decide
attainment in a search using \eqn{a \ge A_X}.
}
\value{
A list of class \code{PN_guard}. The print method returns it invisibly.
\describe{
\item{\code{status}, \code{complete}}{\code{"computed"} for a proved
guard, \code{"nonspanning"} when the data admit Gaussian scatter
collapse for every finite guard, or \code{"unresolved"} when a limit
leaves unequal bounds. Only the last case sets \code{complete} to false.}
\item{\code{reason}}{\code{"point"}, \code{"point_cover"}, \code{"flat_search"},
\code{"rank_deficient"}, \code{"flat_limit"} or \code{"work_limit"}.}
\item{\code{n}, \code{d}, \code{affine_rank}}{Sample size, dimension
and dimension of the affine hull of the observations.}
\item{\code{guard}, \code{lower}, \code{upper}}{Reduced rational strings.
The guard is \code{NA_character_} unless computed. On spanning data
the endpoints enclose \eqn{A_X} and coincide on completion. Both
endpoints are missing on nonspanning data.}
\item{\code{witness}}{A list with \code{dimension}, \code{count},
\code{basis} and \code{rows}. The last two are one-based input row
indices of an affine basis and all observations in its span. The
flat realizes the lower bound, or the full sample hull if nonspanning.
Only one witness is returned, even in a tie.}
\item{\code{restricted}}{Geometry at \eqn{a=1/2}. Values are
\code{"strict"}, \code{"critical"}, \code{"unbounded"} or
\code{"undetermined"}. Even partial bounds can establish a strict
comparison. This field describes the restricted domain only.}
\item{\code{examined}, \code{work_units}, \code{max_flats}, \code{max_work}}{
Prefixes processed, work units charged and corresponding limits.}
}
}
\seealso{\code{\link{attainmentPN}}, \code{\link{fitPN}}, \code{\link{fitJointPN}}}
\examples{
g <- criticalGuardPN(c(0, 0, 0, 1))
g
g$witness$rows
stopifnot(g$guard == "3/2", g$restricted == "unbounded")

X <- cbind(1:8, c(0, 0, 0, 0, 0, 1, 3, 7))
criticalGuardPN(X, max_flats = 0L)
criticalGuardPN(X)
criticalGuardPN(cbind(1:3, 2:4))
}
