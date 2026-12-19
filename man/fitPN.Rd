\name{fitPN}
\alias{fitPN}
\title{Screen Likelihood Existence and Refine a Prabhakar-Normal Model}
\description{
Check existence before fitting. Solve the Gaussian problem in fractions.
For non-Gaussian models refine location and scatter and optionally
search a closed box of active shapes. Each accepted step must strictly
improve the total log-likelihood by an interval comparison.
}
\usage{
fitPN(x, model, ..., scope = "fixed", bounds = NULL, max_iter = 50L,
      max_flats = 10000L, rel_tol = 1e-8, tol = "1e-10")
}
\arguments{
\item{x}{Finite numeric observations, one row per observation, as a
matrix or data frame with plain numeric columns. A vector gives a batch in
one dimension and one observation otherwise. Supplied coordinate names
must agree with model labels in order. One to 100000 rows, at most 64
columns and at most one million entries. The stored binary values are exact
inputs for the existence check and the Gaussian solution.}
\item{model}{A starting specification or an intact \code{PN_model}
from \code{\link{pn_model}}. This selects one family. Statistical
conversion concerns the stored native law. The Gaussian solution
ignores the starting geometry.}
\item{...}{Reserved. Use full argument names for options.}
\item{scope}{Exactly \code{"fixed"} for fixed shape, \code{"bounded"}
for closed intervals on selected coordinates, or \code{"unrestricted"}
for all shapes in the selected family. Location and positive definite
scatter are always free.}
\item{bounds}{For bounded fits only, a nonempty named list of increasing
pairs of finite positive numbers. Each pair contains the starting
coordinate. Use active names \code{a}, \code{c} for linked, \code{delta}
for beta or ordinary, and \code{alpha} for ordinary, as applicable.
The starting parameterization must use \code{c} instead of \code{k}
and \code{delta} instead of \code{b}. Omitted coordinates stay fixed.
The entire box must satisfy the strict shape constraints, including
\eqn{ac<1} for linked and \eqn{\alpha<1} for ordinary.}
\item{max_iter}{Integer from 0 to 1000. Zero evaluates just the initial
non-Gaussian model after a successful existence test.}
\item{max_flats}{Integer from 0 to 1000000. Maximum number of affine basis
prefixes for the optional enumeration. Each prefix checks groups of
extensions. Exact rank, point counts and block bounds are separate.}
\item{rel_tol}{Number strictly between zero and one. Heuristic threshold
for relative objective change and the fraction of the log interval used
in the shape poll.}
\item{tol}{Positive numeric or exact text tolerance on the total NLL
as in \code{\link{nllPN}}. This is a per-evaluation absolute tolerance.}
}
\details{
Within one fitting call the implementation can reuse the validated
observations and exact tolerance, up to eight exact shape reductions,
and one exact scatter factorization at dimensions 3 through 16.
See \file{prepared-search.md} in the installed package. These private
intermediates do not replace validation of supplied records or permit
reuse of an old likelihood result.

Scalar trial evaluations request \code{nllPN(..., accelerated = TRUE)}.
For ordinary models a changed enclosure can affect near ties. The same
interval descent tests apply.

Let \eqn{a_*} be the fixed shape \eqn{a} or its smallest allowed value.
For every proper affine flat of dimension \eqn{k} containing \eqn{m}
of the \eqn{n} observations, compare
\deqn{m(2a_*+d)\quad\hbox{with}\quad n(2a_*+k).}
A strict excess implies that the likelihood is unbounded as scatter
collapses normally to the flat. If every comparison is strictly below,
a finite maximum is attained. Equality without a strict excess is left
undetermined. The bounded calculation can also be inconclusive if it
exhausts the prefix budget or a work limit of ten million units.
For \eqn{u} distinct rows a prefix of length \eqn{j} costs
\eqn{u(d-j+1)j^2} units.
All families have unbounded likelihood for rank-deficient data.
For free non-Gaussian shapes, taking \eqn{a=d/(4n)}, centering at one
observation and shrinking isotropic scatter suffices for unboundedness.
See the installed file \file{likelihood-theory.md} for proofs and scope.

For full-rank Gaussian samples the exact mean and scatter use divisor
\eqn{n}. Componentwise binary64 rounding is checked for overflow and
loss of positive definiteness. No diagonal perturbation is applied.

After a strict existence decision for a non-Gaussian model, propose the
posterior-weighted location and weighted scatter about the new location,
dividing the scatter by \eqn{n}. Try extrapolation after success, with
the ordinary EM proposal as fallback. For bounded shapes, poll both
directions in each log coordinate, clipping at the supplied endpoints.
Halve the mesh after an unsuccessful complete poll. Let \eqn{[L,U]} denote
the current total NLL enclosure. Accept a trial only when its upper
endpoint is strictly below \eqn{L}. When the mesh fraction is small
enough, stop on no verified decrease or a decrease bounded above by
\code{rel_tol} times \eqn{1+|L|} using the pre-iteration lower endpoint.
Finite numerical budgets can also stop the search. The iteration limit
does not bound elapsed time.

Strict descent checks concern represented models. They do not prove
stationarity, a global gap, convergence, uniqueness or sampling accuracy.
Check the final \code{reason}. Use \code{\link{nllPN}} for derivatives
within the family, remembering which parameters were fixed or at a bound.
No random numbers are used.
}
\value{
A plain list. Use its \code{model} component when available.
Inspect \code{existence$status} first. It is \code{"attained"},
\code{"unbounded"} or \code{"undetermined"}. The latter two suppress
fitting and return a null \code{model}. The existence record also gives
the reason and any witness. For a flat the witness records original
row indices, basis, dimension and count. The unrestricted non-Gaussian
witness instead supplies a center, a shape and a collapse path.

Gaussian \code{status} is \code{"exact_mle"}, \code{"rounded_mle"}
or \code{"exact_only"} when no valid rounded model exists.
\code{exact} contains fraction strings in \code{mu} and \code{Omega}.
\code{global_optimality_certified} applies to the returned model and
is true only when it represents the exact Gaussian optimum.

A non-Gaussian \code{"candidate"} may be the starting model.
\code{"unresolved"} indicates an unavailable initial NLL.
\code{evaluation} is the diagnostic total for the returned model
when available. The exact Gaussian solution survives a numerical
evaluation failure. \code{trace} for candidates gives the initial
and accepted steps with exact rational endpoint strings \code{lower}
and \code{upper}. The binary64 \code{nll} and \code{abs_error} columns
include display conversion, may exceed the requested tolerance in
error, and are missing for an unrepresentable center. Other fields
include \code{iterations}, NLL \code{evaluations}, \code{refusals}
(including rejected numerical proposals), \code{reason}, \code{start},
\code{scope}, \code{bounds}, \code{family}, \code{n}, \code{d}
and \code{inference}. No sampling inference is performed.
}
\seealso{\code{\link{pn_model}} for starting values, \code{\link{nllPN}}
for derivatives and \code{\link{fitJointPN}} for a restricted
comparison across families.}
\examples{
g <- list(mu=0, Omega=1, family="gaussian")
fitPN(1:12, g)$exact
x <- c(-2, -1, 1, 2)
m <- list(mu=0, Omega=8, family="student", shape=c(a=0.5))
fitPN(x, m, scope="unrestricted")$existence
z <- fitPN(x, m)
z$model
z$trace[, 1:5]
fitPN(x, m, scope="bounded", bounds=list(a=c(0.5, 3)), max_iter=4)$model
}
