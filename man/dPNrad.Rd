\name{dPNrad}
\alias{dPNrad}
\title{Density of the Standardized PN Radius or Its Square}
\description{
Evaluate the density of the standardized radius or its square for
a validated Prabhakar-normal law, optionally on the log scale.
}
\usage{
dPNrad(x, model, ..., squared = FALSE, log = FALSE, tol = "1e-12",
       precision = "double", diagnostics = FALSE, control = NULL)
}
\arguments{
\item{x}{A vector of at most one million plain numbers, including
\code{-Inf} and \code{Inf}, or exact finite decimal or rational strings.
Use a radius when \code{squared = FALSE} and a squared radius otherwise.
Numeric arguments denote the actual stored values. Missing values and
NaN are invalid. Zero length is allowed.}
\item{model}{An intact \code{PN_model} or a complete active or statistical
specification as in \code{\link{pn_model}}.}
\item{...}{Reserved. Name all options in full. Omit unused options.
Explicitly empty arguments are invalid, including through dots forwarding.}
\item{squared}{Logical scalar. Select the squared radius and its own
Lebesgue density when true.}
\item{log}{Logical scalar for the natural logarithm of the density.}
\item{tol}{Positive scalar absolute tolerance on the requested output
scale, as a number or an exact decimal or rational string.}
\item{precision}{One of \code{"double"}, \code{"mpfr"} or \code{"auto"}.
Automatic selection first tries binary64 and can promote the batch.}
\item{diagnostics}{Logical scalar. Include bounds and per-argument status.}
\item{control}{\code{NULL} or a named list of working precision
and time limits. See \code{control} in \code{\link{momentPN}} for
the allowed settings, defaults and ranges.}
}
\details{
Let \eqn{T=S/E[S]} be the mean-one precision in the represented native
model. For \eqn{X\mid T\sim N_d(\mu,\Omega/T)}{X | T ~ N_d(mu, Omega/T)},
set \eqn{h=d/2} and
\deqn{R^2=(X-\mu)^\top\Omega^{-1}(X-\mu).}{R^2 = (X - mu)' Omega^(-1) (X - mu).}
Then \eqn{R^2} has the law of \eqn{2G/T}, where \eqn{G} is independent
gamma with shape \eqn{h} and rate one. Only the dimension and the
reduced precision law enter these radial distributions. The location
and scatter must still define a valid model. This radius can differ from
both the Euclidean distance and a distance formed using the covariance.

Write \eqn{L_h(u)=E[T^h\exp(-uT)]}{L_h(u) = E[T^h exp(-u T)]}.
On positive arguments the densities are
\deqn{f_{R^2}(y)=\frac{y^{h-1}}{2^h\Gamma(h)}L_h(y/2),\qquad
f_R(r)=2r f_{R^2}(r^2).}{f_R2(y) = y^(h-1) L_h(y/2) / (2^h Gamma(h)), f_R(r) = 2 r f_R2(r^2).}
Both densities vanish on negative arguments and at positive infinity.
At zero use the right limits. The radius density is
\eqn{\sqrt{2/\pi}E[\sqrt{T}]}{sqrt(2/pi) E[sqrt(T)]} in one dimension
and zero otherwise. The squared-radius density is infinite in one
dimension, one half in two dimensions and zero in higher dimensions.
In dimension two the log density of the squared radius at zero is
computed directly as \eqn{-\log 2}{-log(2)}. For large positive gamma
arguments the evaluation can bound log gamma differences using
log convexity and a finite product.

The evaluator uses exact rational reduction of the argument, rigorous
ball arithmetic and a final bound on the stored value, including
normalization and the Jacobian. It handles each scale directly. In the
ordinary family the power series uses integrated upper and lower Taylor
bounds. Other routes include parabolic contour integration, ray bounds
and the beta family's confluent hypergeometric representation. The
limits on input text and MPFR transfer are as in \code{\link{momentPN}}.
Kernel enclosures and arithmetic have finite budgets. A refusal is
possible even on the support. Bounds apply to the represented law and
exclude model estimation and numerical parameter inversion uncertainty.

Use \code{\link{radiusPN}} for observed distances and
\code{\link{pPNrad}} for probabilities. For \eqn{r\ge 0},
\eqn{\Pr(R\le r)=\Pr(R^2\le r^2)}. The two densities differ by
the Jacobian factor shown above for \eqn{r>0}.
}
\value{
\code{dPNrad} normally returns a vector of doubles or an \code{mpfr}
vector in input order with names retained. The log of zero is
\code{-Inf}. An unresolved entry raises an \code{UNRESOLVED} condition
unless diagnostics are requested. Invalid input raises an error.

With diagnostics the return is a \code{prabhakar_evaluation} data frame
containing \code{x} (input type), \code{squared} and \code{log} (logical),
\code{value} and \code{abs_error} (double or MPFR), \code{status} and
\code{reason} (character), and \code{precision_bits} (integer working
precision, zero when no numerical evaluation was needed). Named inputs
also give a character \code{label} column. For \code{"certified"}
finite results the absolute error is at most the reported bound, which
is at most \code{tol}. Exact support limits including signed infinities
use a zero bound. An \code{"unresolved"} entry has missing value and
bound. MPFR missing values can print as NaN.

The \code{rounded_zero} attribute indexes positive densities rounded to
zero with positive bounds. The \code{log_zero_indices} attribute indexes
zero values on the log scale. Mixing text and numeric arguments in
intact diagnostic row bindings preserves the latter as exact rational
text or refuses if a nonfinite or oversized value cannot be represented.
A combined table no longer carries a single model or conversion record.

For converted or projected models the result carries the \code{model}
and \code{conversion} records. Diagnostics include these attributes
for native models as well.
}
\seealso{\code{\link{pn_model}}, \code{\link{momentPN}}, \code{\link{dPN}},
\code{\link{radiusPN}}, \code{\link{pPNrad}}}
\examples{
m <- pn_model(list(mu = c(0, 0), Omega = diag(2), family = "gaussian"))
dPNrad(c(0, 1, 2), m, diagnostics = TRUE)
dPNrad(c(0, 1, 4), m, squared = TRUE)
stopifnot(dPNrad(0, m, squared = TRUE) == 0.5)
r <- 2
stopifnot(abs(dPNrad(r, m) - 2 * r * dPNrad(r^2, m, squared = TRUE)) < 1e-11)
}
