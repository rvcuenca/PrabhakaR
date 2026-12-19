\name{pPNrad}
\alias{pPNrad}
\title{Tail Probabilities of the Standardized PN Radius}
\description{
Evaluate a lower or upper tail probability for the standardized
Prabhakar-normal radius or its square, optionally on the log scale.
}
\usage{
pPNrad(q, model, ..., squared = FALSE, lower.tail = TRUE, log.p = FALSE,
       tol = "1e-12", precision = "double", diagnostics = FALSE,
       control = NULL)
}
\arguments{
  \item{q}{Vector of evaluation points on the selected radial scale.
  Use plain integers or doubles, including numeric infinities, or
  exact finite decimal or rational strings.}
  \item{model}{An intact \code{PN_model} or a complete active or
  statistical specification accepted by \code{\link{pn_model}}.}
  \item{...}{Reserved. Name all options in full, supply each argument
  once and omit unused options.}
  \item{squared}{Logical scalar. Use the squared radius when true.}
  \item{lower.tail}{Logical scalar selecting the lower tail when true
  and the upper tail otherwise.}
  \item{log.p}{Logical scalar. Return natural log probabilities when true.}
  \item{tol}{Positive scalar absolute tolerance on the selected output
  scale. Supply a number or an exact decimal or rational string.}
  \item{precision}{One of \code{"double"}, \code{"mpfr"} and \code{"auto"}.
  Automatic selection tries binary64 first and may promote the batch.}
  \item{diagnostics}{Logical scalar. Return bounds and per-row status.}
  \item{control}{\code{NULL} or a named list of working precision
  and time limits. See \code{control} in \code{\link{momentPN}} for
  the allowed settings, defaults and ranges.}
}
\details{
Let \eqn{T=S/E[S]} be the mean-one precision, and let
\eqn{X\mid T\sim N_d(\mu,\Omega/T)}{X | T ~ N_d(mu, Omega/T)}.
As in \code{\link{dPNrad}}, the standardized squared radius is
\deqn{R^2=(X-\mu)^\top\Omega^{-1}(X-\mu).}{R^2 = (X - mu)' Omega^(-1) (X - mu).}
It has the law of \eqn{2G/T}, with \eqn{G} independent of \eqn{T}
and gamma distributed with shape \eqn{d/2} and rate one. The full
model must be valid. Only the dimension and precision law affect
these probabilities.

Write \eqn{Y=R} by default and \eqn{Y=R^2} for \code{squared = TRUE}.
For \eqn{q>0} let \eqn{u=q^2/2} on the radius scale and
\eqn{u=q/2} on the squared scale. If \eqn{P(h,x)} and \eqn{Q(h,x)}
are the regularized lower and upper incomplete gamma functions,
respectively, then
\deqn{F(q)=\Pr(Y\le q)=E[P(d/2,uT)],\qquad
      \Pr(Y>q)=E[Q(d/2,uT)].}{F(q) = Pr(Y <= q) = E[P(d/2,uT)], Pr(Y > q) = E[Q(d/2,uT)].}
The lower tail is zero for \eqn{q\le 0}{q <= 0} and one at positive
infinity. The upper tail has the complementary values. There is no
atom at zero. The logarithm of a zero probability is \code{-Inf}.

For example, under the Gaussian model \eqn{R^2} is chi-squared with
\eqn{d} degrees of freedom. Under the Student model with shape
\eqn{a}, \eqn{R^2/d} has the \eqn{F_{d,2a}}{F(d,2a)} distribution.

The Gaussian, Student and linked cases use incomplete gamma or beta
functions, with elementary formulas for the two-dimensional Gaussian
and Student models. At large Student or linked shapes a positive series
can evaluate a regularized beta ratio with a geometric remainder bound.
For beta and ordinary precision laws, available
routes include integrated power series, a tail expansion and Fourier
inversion on the logarithmic scale.

Use \code{lower.tail = FALSE} for small upper tails. Computing
\code{1 - pPNrad(q, model)} in binary64 can lose the entire tail. A linear
probability can round to zero or one. The tolerance applies to the
stored probability or log probability returned by \code{pPNrad}.

Numeric arguments denote their actual stored values. Exact text limits
and MPFR transfer limits are as in \code{\link{momentPN}}. Each batch
may contain zero through one million arguments. Missing values and
NaN are invalid. Finite arithmetic and time limits can prevent
certification even for valid inputs. The function draws no random
numbers. Bounds pertain to the represented native law. They exclude
parameter estimation and numerical inversion of statistical model
coordinates.
}
\value{
By default, a double or \code{mpfr} vector in input order with names
preserved. A numerical refusal raises an \code{UNRESOLVED} condition
unless diagnostics are requested. Invalid input raises an error.

With \code{diagnostics = TRUE}, a \code{prabhakar_evaluation} data frame
with the following columns.
\describe{
  \item{\code{q}}{Original arguments with input type preserved.}
  \item{\code{squared}, \code{lower.tail}, \code{log.p}}{Logical flags.}
  \item{\code{value}, \code{abs_error}}{Double or MPFR centers and
  absolute error bounds. Each certified finite center \eqn{v} satisfies
  \eqn{|v-v_{\rm exact}|\le\mathrm{abs\_error}\le\mathrm{tol}}{abs(v - exact) <= abs_error <= tol}.
  Exact support infinities have zero error. An unresolved row has
  missing center and bound. Missing MPFR entries may print as NaN.}
  \item{\code{status}, \code{reason}}{Character status \code{"certified"}
  with missing reason, or \code{"unresolved"} with an explanation.}
  \item{\code{precision_bits}, \code{iterations}}{Integer working
  precision and count of evaluations at the final working precision.
  A direct interior formula counts once. Support endpoints require neither.
  Repeated arguments may share a computation.}
  \item{\code{label}}{Character names, present only for named inputs.}
}
For \code{pPNrad}, the \code{rounded_zero} attribute indexes positive
linear probabilities returned as zero with positive error bounds.
The \code{log_zero_indices} attribute indexes returned log probabilities
equal to zero. Converted or projected inputs attach the \code{model}
and \code{conversion} records. Diagnostics include these records for
native inputs as well. Row binding compatible intact diagnostic tables
preserves precision dispatch and clears batch attributes. Mixing numeric
and text inputs converts finite stored values to exact rational text
or refuses the bind if the values cannot be represented within limits.
}
\seealso{\code{\link{pn_model}}, \code{\link{dPNrad}}, \code{\link{radiusPN}},
\code{\link{momentPN}}}
\examples{
m <- pn_model(list(mu = c(0, 0), Omega = diag(2), family = "gaussian"))
pPNrad(c(0, 1, 2), m)
pPNrad(c(0, 1, 4), m, squared = TRUE, lower.tail = FALSE, log.p = TRUE)
pPNrad(c(0, 1, 2), m, diagnostics = TRUE)
stopifnot(abs(pPNrad(2, m) - pchisq(4, 2)) <= 1e-12)
}
