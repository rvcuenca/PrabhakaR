\name{posteriorPN}
\alias{posteriorPN}
\title{Posterior Moments of Mixing Precision Given Observations}
\description{
Evaluate one real-power moment of the conditional precision at each
observed row. The default gives the conditional mean of the mean-one
precision. The model parameters stay fixed.
}
\usage{
posteriorPN(x, model, ..., order = 1, target = "T", log = FALSE,
            tol = "1e-12", precision = "auto", diagnostics = FALSE,
            control = NULL)
}
\arguments{
\item{x}{Finite observations as in \code{\link{radiusPN}}. Supply one row
per observation in a numeric matrix, numeric data frame or matrix of
exact number strings. A numeric or exact character vector gives a batch
in dimension one, or one observation of length \eqn{d} otherwise.
Coordinate names, when supplied, must agree in order with model labels.
Stored numbers are interpreted as their exact binary values.}
\item{model}{A complete native or statistical specification, or an intact
\code{PN_model} as in \code{\link{pn_model}}.}
\item{...}{Reserved. Use full names for options.}
\item{order}{One finite real exponent, numeric or exact decimal or
rational text. The same exponent applies to all rows.}
\item{target}{Exactly \code{"T"} for the mean-one precision or
\code{"S"} for the canonical raw precision.}
\item{log}{Logical. Take the natural logarithm of the moment after
conditioning. This differs from the conditional mean of a logarithm.}
\item{tol}{One positive absolute tolerance on the requested scale,
numeric or exact text.}
\item{precision}{\code{"double"} for binary64, \code{"mpfr"} for MPFR
or \code{"auto"} to promote the batch when needed.}
\item{diagnostics}{Logical. Request one status and error bound per row.}
\item{control}{\code{NULL} or a named list of working precision
and time limits. See \code{control} in \code{\link{momentPN}} for
the allowed settings, defaults and ranges.}
}
\details{
Write \eqn{m=E[S]}, \eqn{T=S/m}, \eqn{h=d/2} and
\deqn{u=(x-\mu)^T\Omega^{-1}(x-\mu)/2.}
Here \eqn{\Omega/T} is the conditional covariance. Each row has its own
latent precision. Bayes' formula tilts the law of \eqn{T} by
\eqn{T^h\exp(-uT)}. If \eqn{L_j(u)=E[T^j\exp(-uT)]}, the two moments are
\deqn{E[T^s\mid X=x]=L_{h+s}(u)/L_h(u),\qquad
E[S^s\mid X=x]=m^s L_{h+s}(u)/L_h(u).}
The Gaussian has \eqn{S=T=1}. For each other family the moment exists
exactly when \eqn{s> -a-h}, including at the location. The finite
exponential tilt does not change integrability at zero. All positive
moments exist. At the location in dimension two,
\eqn{E[T^{-1}\mid X=\mu]=1} because \eqn{E[T]=1}.
For the Student family the posterior of \eqn{T} is gamma
with shape \eqn{a+h} and rate \eqn{a+u}. For a Cauchy model with
unit scatter and zero location the posterior mean is \eqn{2/(1+x^2)}.

The quadratic form and the domain test use exact rational arithmetic.
Gamma and linked-gamma cases admit direct formulas. The beta and ordinary
cases use separately tilted positive Laplace transforms on the original
raw scale, enclosing the ratio before rounding. If the direct beta
calculation fails, a second method cancels the common exponential
in Kummer's transformation and encloses each positive series with
a geometric remainder bound. This method permits up to 131072 terms
per series and working precision. For large shifted beta shapes,
a further fallback integrates even and odd Taylor bounds for the
truncated beta factor against a gamma law, up to degree 4096.
When the polynomial terminates, up to 4096 additional gamma moments
bound its contribution beyond the integration endpoint.
For linear results the
absolute error must also be at most \eqn{2^{-40}} times the stored
positive value. For log results the guarantee is absolute. A zero log
with a nonzero bound need not represent an exact identity. Bounds cover
the represented model, excluding estimation, statistical conversion,
projection and subsequent arithmetic. No random numbers are used.

Limits are one million rows and four million coordinates. Exact input
text and MPFR transfer limits are as in \code{\link{momentPN}}.
Extreme orders, shapes, observations or precision requests can exhaust
the finite kernel, exponent, time or memory budgets.
}
\value{
A double or \code{mpfr} vector in observation order with explicit row
labels when present. Divergence gives positive infinity on either scale.
A finite result without an adequate enclosure raises \code{UNRESOLVED}
unless diagnostics are requested. Invalid inputs are errors.

Diagnostics produce a \code{prabhakar_evaluation} data frame with
\code{index}, \code{order}, \code{target}, \code{log}, \code{value},
\code{abs_error}, \code{exists}, \code{status}, \code{reason},
\code{precision_bits} and optionally \code{label}. Status is
\code{certified}, \code{divergent} (no bound) or \code{unresolved}
(finite but missing value and bound). MPFR missing entries can display
as NaN. Zero working bits indicate that no precision loop ran.
The \code{model} and \code{conversion} attributes accompany diagnostics
and converted or projected models. Row binding of compatible intact
tables retains row information and drops batch provenance.
\code{log_zero_indices} identifies returned zero logarithms.
}
\seealso{\code{\link{momentPN}}, \code{\link{radiusPN}}, \code{\link{dPN}}}
\examples{
m <- pn_model(list(mu=0, Omega=1, family="student", shape=c(a="1/2")))
x <- c(center=0, middle=1, far=3)
posteriorPN(x, m)
posteriorPN(x, m, target="S", order=2, log=TRUE)
posteriorPN(x, m, order="-1/2", diagnostics=TRUE, tol="1e-30")
posteriorPN(x, m, order=-1, diagnostics=TRUE)
}
