\name{PrabhakaR}
\alias{PrabhakaR}
\alias{[.prabhakar_evaluation}
\alias{rbind.prabhakar_evaluation}
\alias{$<-.prabhakar_evaluation}
\alias{[<-.prabhakar_evaluation}
\alias{[[<-.prabhakar_evaluation}
\alias{names<-.prabhakar_evaluation}
\alias{dimnames<-.prabhakar_evaluation}
\alias{row.names<-.prabhakar_evaluation}
\alias{as.data.frame.prabhakar_evaluation}
\alias{print.prabhakar_evaluation}
\alias{prabhakar_cm}
\alias{dPN}
\alias{rPN}
\alias{print.PN_fit}
\alias{coef.PN_fit}
\alias{summary.PN_fit}
\alias{print.PN_summary}
\alias{print.PN_model}
\title{Core Operations for Prabhakar and Prabhakar-Normal Models}
\description{
Evaluate the completely monotone Prabhakar function, compute a
Prabhakar-normal density or simulate independent observations.
The registered methods also support saved models, diagnostic tables
and earlier pilot fits.
}
\usage{
prabhakar_cm(x, alpha, beta, gamma, ..., log = FALSE, tol = "1e-12",
             precision = "double", diagnostics = FALSE, control = NULL)
dPN(x, model, ..., log = FALSE, tol = "1e-12", diagnostics = FALSE,
    method = "density")
rPN(n, model, ..., return_log_density = FALSE, tol = "1e-12")
\method{print}{prabhakar_evaluation}(x, ..., digits = getOption("digits"))
\method{print}{PN_model}(x, ...)
\method{print}{PN_fit}(x, ...)
\method{coef}{PN_fit}(object, ...)
\method{summary}{PN_fit}(object, ..., eta = NULL)
\method{print}{PN_summary}(x, ...)
}
\arguments{
\item{x}{Kernel arguments are finite and nonnegative. For a density, supply
a numeric vector, numeric matrix or data frame containing only plain numeric
columns. Rows are observations. A vector is a univariate batch or one
multivariate observation of the specified dimension. NA and NaN are errors.
An infinite coordinate gives zero density and negative infinite log density
on the default route. For printing, supply the respective object.}
\item{alpha,beta,gamma}{Positive real shapes satisfying
\eqn{\alpha\le 1,\ \beta\ge\alpha\gamma}. The kernel accepts finite
numbers, exact decimal strings and rational strings. Each input, including
tolerance, is scalar or has the common batch length.}
\item{...}{Reserved. Supply subsequent options by their full names.
Unsupported options are errors. The diagnostic printer passes display options to the data frame printer.}
\item{digits}{Significant digits used when printing a numerical diagnostic.}
\item{log}{Logical scalar. Evaluate on the natural log scale directly.}
\item{tol}{Strictly positive absolute error tolerance on the requested
scale. An exact decimal or rational string is permitted. Scalar except for
the kernel. Validated even if optional scoring is off.}
\item{precision}{One of \code{"double"}, \code{"mpfr"} or \code{"auto"}.
Automatic precision can promote the batch.}
\item{diagnostics}{Logical scalar. Return values and absolute error bounds.}
\item{control}{NULL, or a named list selecting the portable kernel with
one or more of \code{precision_start}, \code{precision_step},
\code{precision_max} in bits and \code{max_seconds} as a soft limit.
The precision limits default to 128, 128 and 640 bits, and time to
35 seconds. Other evaluators with a \code{control} argument use the
limits documented under \code{\link{momentPN}}.}
\item{model}{A named list specified below, or an intact \code{PN_model}
from a fit, a density diagnostic or an optional scored simulation.}
\item{method}{Use \code{"density"} or \code{"row_nll"}. The latter is
explicit, log only and requires 1 to one million finite rows.}
\item{n}{A nonnegative whole number up to one million. A draw is
limited to ten million entries.}
\item{return_log_density}{Logical scalar. Also score the returned rows
using the marginal density on the log scale.}
\item{object}{An intact \code{PN_fit} saved from an earlier pilot analysis.}
\item{eta}{Positive numeric fractional order. The default \code{NULL}
uses \eqn{\nu/(\nu+16)} for non-Gaussian models and one for a Gaussian.}
}
\section{Choosing an operation}{
\describe{
\item{Model and parameters}{Construct a \code{PN_model} with
\code{\link{pn_model}}. Use \code{\link{momentPN}} for power moments
and \code{\link{regionPN}} for joint attainability of fractional
coordinates.}
\item{Distribution}{Use \code{prabhakar_cm} for the kernel, \code{dPN}
for the density and \code{rPN} for simulation. Apply \code{\link{projectPN}}
to a contrast or marginal. Compute observed distances with
\code{\link{radiusPN}} and their density and probabilities with
\code{\link{dPNrad}} and \code{\link{pPNrad}}.}
\item{Likelihood}{Use \code{\link{posteriorPN}} for conditional
precision moments and \code{\link{nllPN}} for the total negative
log-likelihood (NLL) and optional derivatives at a given model.}
\item{Fitting}{Use \code{\link{fitPN}} to fit one family.
Use \code{\link{fitJointPN}} to compare five families on a restricted
shape domain. Use \code{\link{verifyCompletePN}} to replay its raw
checkpoint and optionally check the requested tolerance.}
}
The installed technical notes describe the algorithms and their
development history. Older notes may mention internal routines.
Use the functions listed above in new analyses. Locate the joint
search notes with \code{system.file("completion.md", package = "PrabhakaR")}.
}
\details{
The kernel is \eqn{E_{\alpha,\beta}^{\gamma}(-x)}. Its complete monotonicity
condition alone does not guarantee PN normalization.
Supply each required argument once. Omit unused options. Empty named
arguments, including those mixed with positional values, are invalid.
Numeric shape and kernel inputs denote their actual stored values.
Use exact text to express identities when necessary. Numerical failures
signal errors. Domain and resource refusals can be diagnosed with
\code{tryCatch}. Positive kernel inputs as text use base-ten decimals
or ratios of signed integers. See \code{\link{momentPN}} for the
limits on external exact text. For malformed and over-budget text,
check the condition's \code{status}. Package validation conditions
inherit from \code{PN_error}. R itself may reject a malformed call
before evaluation.
Precision controls are integers from 1 to 100000, the start is at
least 64, the maximum is at least the start, and the positive soft time
limit is at most 3600 seconds. No method silently weakens the specified tolerance.
Repeated short batches may use cached series coefficients. Evaluations
can differ within the reported bounds. Compare intervals across calls.

\strong{Model syntax.} Supply a finite location vector \code{mu} of
length 1 through 64 and one symmetric positive definite numeric matrix.
A scalar can stand for a one-dimensional matrix. Its name, if present,
labels both axes of the matrix. Supplied coordinate names
must be unique and consistent across location, matrix axes and data.
Unnamed inputs are positional. For a univariate data vector the names
label observations. The active and statistical specifications are exclusive.

\strong{Statistical input.} Give \code{mu}, \code{C_eta}, \code{nu},
\code{kappa_eta}, \code{D_eta} and optionally \code{eta}. Inputs are
numeric. The default order is \eqn{\eta=\nu/(\nu+16)}. The full tuple
requires \eqn{\nu>4\eta}. With \eqn{a=\nu/2} and \eqn{D_\eta=1},
the rounded theoretical Student value of fractional kurtosis is required.
Only Student and numerically resolved ordinary interior tuples are
supported in this input form. The joint image is checked using
the linked and beta boundary profiles. Unresolved endpoints, including
boundary-valued statistical inputs, require active coordinates.
No snapping or nearest-law substitution is performed. The inverse is
a numerical approximation. Error bounds refer only to the represented law.

\strong{Mixed batches.} When the native density calculation declines a
non-Gaussian batch of multiple observations, finite observations
with the same exact squared radius share one calculation.
The evaluator first tries that radius alone in the
native density engine. A decline leaves the portable density calculation
available. This applies on both scales, at the original tolerance.
A native retry in the same method does not generate an alternate-method
receipt. For the ordinary and beta families, a further parabolic
contour is available when \eqn{512 < b + \alpha d/2 \le 2048} and
\eqn{a + d/2 \le 16}. Its vertex is the shifted second index.
The bound covers \eqn{0 < \alpha \le 1}, including the beta endpoint.
Every successful result must pass the requested error test.
This does not guarantee success for all inputs.

\strong{Log-density recovery.} With \code{log=TRUE}, the density
kernel may exhaust the dyadic rational exponent budget or the row
likelihood route may fail its radial enclosure. Only these two
resource conditions qualify for recovery. Affected rows can be evaluated
individually and by the other engine under the original tolerance.
No recursive retry is allowed. Where an alternate route is used,
the diagnostic object's \code{fallback} attribute identifies the
row, requested and used methods, primary status and reason. Linear
density calls retain their original engine.

\strong{Active input.} Give \code{mu}, \code{Omega}, \code{family}
and a named \code{shape} vector or list of scalar numbers or exact strings.
The conditional covariance is \eqn{\Omega/T} where \eqn{T>0} is a shared
row precision with expectation one. The matrix is generally different from
the observation covariance and raw scatter.
For Gaussian omit shape. Student uses positive \code{a}, with degrees
of freedom \eqn{2a}. Linked uses positive \code{a,c} with \eqn{ac<1}
or \code{a,k} with \eqn{k>a}. Beta uses positive \code{a,delta}.
Ordinary uses positive \code{a,alpha,delta} with \eqn{\alpha<1},
or \code{a,b,alpha} with \eqn{b>\alpha a} and \eqn{0<\alpha<1}.
Only reduced shapes are accepted. Coefficient displays and rounded
statistical summaries are unsuitable for exact replay.

\strong{Fractional coordinates.} Write \eqn{M(s)=E[T^s]}.
For the non-Gaussian families \eqn{\nu=2a},
\eqn{C_\eta=M(-\eta)^{1/\eta}\Omega} and
\eqn{\kappa_\eta=3(M(-2\eta)/M(-\eta)^2-1)}.
Writing the moment factor of \code{\link{momentPN}} at argument
\eqn{-t}, ordinary and beta models have
\eqn{H(-t)=\Gamma(b)/\Gamma(b-\alpha t)} where
\eqn{b=\alpha a+\delta} and beta has \eqn{\alpha=1}.
Linked uses \eqn{H(-t)=1-ct} with \eqn{c=1/k}.
Student uses \eqn{H(-t)=1}. The relative intensity is
\eqn{D_\eta=H(-a)/H(-\eta)^{a/\eta}}. Here \eqn{H(-a)} is a
factor evaluated at the boundary. The moment \eqn{M(-a)} diverges.
A raw precision with mean \eqn{m} has raw scatter \eqn{m\Omega}.
}
\value{
Kernel and density return vectors or diagnostic data frames with
\code{value} and \code{abs_error}. Kernel results may use MPFR.
A \code{rounded_zero} attribute flags zero entries for positive finite
targets on the ordinary scale. Distinguish a mathematically valid zero
from a positive target rounded to zero. On the log scale,
\code{log_zero_indices} marks all returned zeros, including exact ones.
An unresolved evaluation lacks the required numerical enclosure; it
does not establish a zero or a divergent moment. For moment existence
and divergence, see \code{\link{momentPN}}. Before transforming results,
inspect the diagnostic columns, relevant attributes and absolute error
bounds to assess resolution. For the density,
diagnostics and converted or projected models add
\code{model} and \code{conversion} attributes. Numeric conversion receipts
report the actual order, family and residuals and are never certificates
of the requested statistical tuple. The \code{whitened_error} field displays
the larger whitened Frobenius residual for the stored native matrix times
the displayed dispersion factor and the forward dispersion matrix, relative
to the supplied statistical matrix. The squared residuals are compared
exactly on represented matrices against 1e-20. The earlier numerical screen
is retained separately as \code{floating_screen}. Neither check bounds
errors in the theoretical dispersion multiplier or in the shape inverse.

Valid whole-row selections reindex zero flags and fallback positions.
The index column, where present, records the source row. Partial or
reordered column selections, introduced missing rows, renaming and
conversion by \code{as.data.frame} clear diagnostic provenance.
Treat lists, manually edited attributes and other custom coercions
as user data. Binding
batches with \code{rbind} or editing entries with replacement operators
clears batch-level model and index attributes. Edited tables become
ordinary data frames. When binding intact diagnostic tables for total
likelihoods, posterior moments, power moments, radial densities and
radial probabilities, the result keeps the evaluation class for later
precision dispatch. The same applies to kernel tables with a receipt
column. Bound multivariate density tables are ordinary data frames.
Mixed binary64 and MPFR diagnostic batches with matching
columns promote their numeric results to MPFR when row-bound.
Treat the values and receipts of edited rows as user data.
For unaltered diagnostic provenance retain the original return object.
A subnormal intermediate log moment ratio or subnormal tail intensity
is reported as unresolved in statistical summaries.

Simulation returns an n by d matrix including for zero rows and one column.
A positive-size draw is refused before simulation when, for any coordinate,
the absolute location times binary64 machine epsilon reaches or exceeds
the square root of the diagonal entry of Omega. Simulate centered data
and keep the offset separately in this case. This screen cannot detect
all rounding effects. The implementation also requires positive definiteness
of the matrix obtained by subtracting
\eqn{2^{-104}\mu_j^2+d\,2^{-84}\Omega_{jj}} from each diagonal
element of \eqn{\Omega}. This exact rational screen targets collapse
of contrasts. It is a heuristic resolution threshold. Passing it does
not guarantee small rounding error in every projection.
Converted and projected inputs add \code{model} and \code{conversion}
attributes.
With scoring requested, the list contains \code{x}, \code{model},
\code{conversion}, \code{score_status}, \code{reason}, \code{log_density}
and \code{abs_error}. Failed scoring keeps the sample and returns
\code{"unavailable"} with NULL scores and bounds. Retain the returned
observations and inspect \code{score_status} and \code{reason} before
using optional scoring results. A sampling failure can advance the
random stream. Do not discard failures and resample.

\strong{Compatibility with saved pilot fits.} For an earlier
\code{PN_fit}, \code{coef} returns the stored \code{PN_model} when
available. The current \code{\link{fitPN}} returns a plain list and
\code{\link{fitJointPN}} returns a \code{PN_joint_fit}. These use
their own result fields as described on their help pages.
For a saved pilot, check \code{replayable} before using \code{coef}.
Status \code{"point"}
indicates a reusable model. With \code{"model_unavailable"}, the
candidate and reason are stored in \code{point} and \code{replay_issue},
\code{model} is \code{NULL} and \code{coef} raises an error. This flag
concerns reuse for distribution operations. It does not verify a
likelihood bound. Inspect \code{assumed}, \code{family}, \code{route},
\code{expansion} and \code{score_status} for the fitting decisions.
\code{summary} returns a \code{PN_summary} with the fitted statistical
view and its availability.
Summary status is \code{"complete"}, \code{"partial"},
\code{"unavailable"} or \code{"unresolved"}. For non-Gaussian laws
dispersion requires \eqn{\nu>2\eta}. The full summary requires
\eqn{\nu>4\eta}. A dispersion matrix whose displayed geometry fails
the same exact relative check is withheld. The Gaussian reports infinite
tail exponent, zero kurtosis and no relative tail intensity.
Missing summaries never redefine the fitted model. The embedded rule is
experimental. Its \code{engine} records the pilot method. A model that
fails the sampling resolution screen is unavailable for joint reuse.
See \code{\link{pn_model}} for the separate model compatibility tag.
Keep the complete serialized object. Redundant fields can detect
accidental changes but cannot authenticate a record. Print methods
invisibly return their inputs.
}
\seealso{\code{\link{nllPN}}, \code{\link{regionPN}}, \code{\link{pn_model}},
  \code{\link{fitPN}}, \code{\link{fitJointPN}}, \code{\link{verifyCompletePN}}}
\examples{
prabhakar_cm(1000, 1, 1, 1, log = TRUE)
student <- list(mu = c(0, 0), C_eta = 1.5 * diag(2), nu = 6,
                eta = 1, kappa_eta = 3, D_eta = 1)
z <- dPN(c(1, 1), student, log = TRUE, diagnostics = TRUE)
law <- attr(z, "model")
set.seed(422)
x <- rPN(96, law)
log_values <- dPN(x, law, log = TRUE)
stopifnot(length(log_values) == nrow(x), all(is.finite(log_values)))
beta <- list(mu = 0, Omega = 1, family = "beta", shape = c(a = 1, delta = 2))
stopifnot(identical(dim(rPN(0, beta)), c(0L, 1L)))
}
