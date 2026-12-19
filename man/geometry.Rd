\name{geometry}
\alias{projectPN}
\alias{radiusPN}
\title{Affine Projections and Observed Standardized Radii}
\description{
Project a Prabhakar-normal model onto a contrast, an ordered marginal
or a full-row-rank affine image. Compute the standardized distance of
each observation from the location under a model's native scatter.
}
\usage{
projectPN(model, A = NULL, ..., b = NULL, subset = NULL,
          diagnostics = FALSE)

radiusPN(x, model, ..., squared = FALSE, log = FALSE, tol = "1e-12",
         precision = "auto", diagnostics = FALSE, control = NULL)
}
\arguments{
\item{model}{An intact \code{PN_model} or a specification accepted by
\code{\link{pn_model}}. The dimension
\eqn{d} must lie between 1 and 64.}
\item{A}{A finite numeric vector of length \eqn{d} for one contrast,
or a finite numeric matrix with \eqn{d} columns and \eqn{k} independent
rows, \eqn{1\le k\le d}. Use exactly one non-null \code{A} or \code{subset}.
When supplied, column names or contrast names must agree with the
model's coordinate order if the model has labels.}
\item{...}{Reserved. Use full option names and supply each input once.}
\item{b}{An optional finite numeric shift of length \eqn{k}. The
default is zero. Names specify output coordinates and must agree with
any names from rows of \code{A} or selected coordinates. No recycling.}
\item{subset}{An ordered vector of distinct positive integer indices
or exact coordinate names. The corresponding rows of the identity
matrix supply the linear map. The names attribute of this vector
is ignored. A shift is allowed.}
\item{diagnostics}{Logical scalar. Return the projected model and
error measures, or per-observation numerical details.}
\item{x}{A finite numeric vector or matrix, a numeric data frame, or
an exact decimal or rational character vector or matrix. Use one
observation per row. A vector in dimension one is a batch, with names
identifying rows. Otherwise it is one point, with names identifying
coordinates. If present, both model and observation coordinate labels
must agree in order. Text is limited to 392 bytes per scalar, 180
significant decimal digits or 180 characters per rational component,
and absolute decimal exponent at most 4096.}
\item{squared}{Logical scalar. If true evaluate the squared radius.}
\item{log}{Logical scalar. If true evaluate the natural logarithm of
the selected distance or squared distance.}
\item{tol}{Positive absolute tolerance on the returned scale, as one
number or exact finite decimal or rational string.}
\item{precision}{One of \code{"double"}, \code{"mpfr"} and \code{"auto"}.
Automatic mode tries binary64 and may promote the output to MPFR.}
\item{control}{\code{NULL} or a named list of working precision
and time limits. See \code{control} in \code{\link{momentPN}} for
the allowed settings, defaults and ranges.}
}
\details{
For the represented mean-one precision \eqn{T}, the conditional law
of \eqn{X} is normal with location \eqn{\mu} and covariance
\eqn{\Omega/T}. Thus \eqn{AX+b} has the same precision law with
location \eqn{v=A\mu+b} and scatter \eqn{C=A\Omega A^T}. All five
families retain their active shape, including exact input text. No
finite unconditional mean or covariance is required.

The map uses exact arithmetic on the stored numbers. Positive
definiteness of the unrounded product tests row rank. The model uses
binary64 entries rounded to nearest with ties to even. Write
\eqn{e=\hat v-v} and \eqn{E=\hat C-C} for these rounding errors.
The exact rational checks require both
\eqn{e^T C^{-1}e} and \eqn{\mathrm{tr}((C^{-1}E)^2)} to be at most
\eqn{10^{-20}}. The latter is the squared Frobenius norm of the
whitened scatter error. Rank failure is invalid input. Unrepresentable
output or excessive distortion causes \code{REPRESENTATION_LIMIT}.
Each receipt concerns one map of the supplied represented law.
Later probabilities and densities refer to the stored output model.
Projection errors are separate from numerical evaluation errors,
statistical inversion errors and estimation uncertainty.

For observed \eqn{x}, put
\deqn{Q=(x-\mu)^T\Omega^{-1}(x-\mu),\qquad R=\sqrt{Q}.}
Exact rational triangular solves compute \eqn{Q} before rounding.
The four requested scales are \eqn{R}, \eqn{Q}, \eqn{\log R} and
\eqn{\log Q}. At the location the logarithms are \code{-Inf}.
At most one million rows and four million scalar coordinates are
allowed per call. The existing 32 MiB MPFR transfer budget applies.
The positive linear result has an additional relative error check
against \eqn{2^{-40}} times its stored value. No positive linear
result is released as zero. No random numbers are used.
}
\value{
\code{projectPN} returns a reusable \code{PN_model} with a
\code{conversion} receipt containing status \code{"projected"}, scope,
source engine and source status, and the following three measures.
With diagnostics, a list contains \code{model}, logical \code{exact}
(both errors zero), and scalar rational strings \code{location_error2}
and \code{scatter_error2} for the two squared measures above.

\code{radiusPN} returns a double or \code{mpfr} vector in row order,
with explicit observation labels when available. Diagnostics return a
\code{prabhakar_evaluation} data frame. Fields are integer \code{index}
within the batch, logical \code{squared} and \code{log}, double or MPFR
\code{value} and \code{abs_error}, character \code{status} and
\code{reason}, integer \code{precision_bits}, and optional character
\code{label}. Certified rows have missing reason. Exact center rows
have zero error and zero working bits. Unresolved rows have a reason
and missing value and error. Without diagnostics, any unresolved row
raises \code{UNRESOLVED}. Invalid inputs and hard resource failures
are errors in either mode. Diagnostics and plain results from
non-native conversion receipts include model and conversion attributes.
\code{log_zero_indices} marks log results stored as zero.
}
\examples{
m <- pn_model(list(mu = c(U = 1, V = -1), Omega = diag(c(4, 1)),
                   family = "student", shape = c(a = 3)))
contrast <- projectPN(m, c(U = 1, V = -1), b = c(delta = -2))
dPN(0, contrast)
projectPN(m, subset = c("V", "U"))
x <- rbind(center = c(U = 1, V = -1), point = c(U = 7, V = 3))
radiusPN(x, m, diagnostics = TRUE)
radiusPN(x, m, squared = TRUE)
}
\seealso{\code{\link{pn_model}}, \code{\link{dPN}}, \code{\link{pPNrad}}}
