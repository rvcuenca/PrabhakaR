\name{momentPN}
\alias{momentPN}
\title{Certified Power Moments of Precision and Standardized Radius}
\description{
Evaluate a vector of real-power moments, or their natural logarithms,
for the represented model. Test existence before evaluating gamma ratios.
}
\usage{
momentPN(order, model, ..., target, log = FALSE, tol = "1e-12",
         precision = "double", diagnostics = FALSE, control = NULL)
}
\arguments{
\item{order}{Vector of up to one million real exponents. Use finite
numbers, or a character vector of exact decimal and rational strings.
Zero length is allowed. Numeric entries mean their stored binary values.
An order is the exponent itself, including its sign.}
\item{model}{A native or statistical specification as in \code{\link{pn_model}},
or an intact \code{PN_model}.}
\item{...}{Reserved. Use full argument names for all options.}
\item{target}{Required, exactly one of \code{"S"}, \code{"T"}, \code{"R"} or
\code{"R2"}. The last target is the square of the standardized radius.}
\item{log}{Logical scalar. Return natural logarithms of the moments.}
\item{tol}{Positive scalar absolute error tolerance, as a number or exact
text, applied on the requested scale.}
\item{precision}{\code{"double"} for binary64, \code{"mpfr"} for MPFR or
\code{"auto"} to promote the batch if a high-precision result is needed.}
\item{diagnostics}{Logical scalar. Request per-order bounds and status.}
\item{control}{NULL or a named list of numerical limits. The positive
integer bit limits \code{precision_start}, \code{precision_step} and
\code{precision_max} default to 128, 128 and 2048. The start is at least
64 and at most the maximum. Each limit is at most 100000. The soft native
batch time budget \code{max_seconds} defaults to 35 and is positive
and at most 3600. A single operation can overrun the budget.
These controls also apply to \code{dPNrad}, \code{pPNrad},
\code{radiusPN}, \code{posteriorPN} and
\code{nllPN}. The kernel \code{\link{prabhakar_cm}} has its own defaults.}
}
\details{
Let \eqn{F(s)=E[S^s]} for the canonical raw precision, \eqn{m=F(1)}
and \eqn{T=S/m}. The mean-one precision moment is
\eqn{M(s)=F(s)m^{-s}}. A raw precision requires a scale convention.
The Gaussian has \eqn{S=T=1}. All non-Gaussian families use
\deqn{F(s)=\frac{\Gamma(a+s)}{\Gamma(a)}H(s),\qquad s>-a.}
Here \eqn{H(s)} is one for Student, \eqn{1+cs} for linked with
\eqn{c=1/k}, and \eqn{\Gamma(b)/\Gamma(b+\alpha s)} for ordinary
and beta, where \eqn{b=\alpha a+\delta} and beta has \eqn{\alpha=1}.

For the standardized radius, \eqn{R^2=(X-\mu)' \Omega^{-1}(X-\mu)}
has the distribution of an independent chi-square with \eqn{d} degrees
of freedom divided by \eqn{T}. Its moment of order \eqn{v} is
\deqn{2^v\frac{\Gamma(d/2+v)}{\Gamma(d/2)} M(-v).}
Use \eqn{v=s/2} for \code{"R"} and \eqn{v=s} for \code{"R2"}.
For non-Gaussian laws the intervals of finite powers are
\eqn{(-d,2a)} for R and \eqn{(-d/2,a)} for R2. The Gaussian has
no upper radial limit and all real precision moments exist.
Every finite endpoint is excluded.

The implementation compares rational orders and boundaries exactly,
then uses rational recurrences or Arb enclosures of log gamma ratios.
Certification includes rounding to the stored output. A successful value
\eqn{y} with bound \eqn{e} satisfies
\eqn{|y-y_{\rm true}|\le e\le {\tt tol}}. Positive linear results also
require \eqn{e\le 2^{-40}y}. Fixed absolute accuracy can be impossible
in binary64. Use log output, MPFR, or a larger precision budget.
Numerical bounds cover the represented native law only. They exclude
uncertainty in model estimation and statistical inversion.

Text inputs have a 392-byte limit, up to 180 significant mantissa digits
or 180 characters per signed rational component, and decimal exponent
magnitude at most 4096. Expanded internal shapes have a separate budget.
The MPFR bridge limits the dyadic representation to exponents between
-200000 and 200000 and the exact transfer text to 32 MiB per batch.
Split oversized batches. For a nonconstant mean-one precision, a
certified log moment at an existing order other than 0 or 1 has a
strict sign. It is negative between these orders and positive outside.
Insufficient precision to resolve that sign gives an unresolved result. Repeated equal orders may share a result
within a call. No random numbers are used.
}
\value{
By default a vector of class \code{numeric} or \code{mpfr}, in input order
with names retained. Divergence returns positive infinity on either
scale. An unresolved finite entry raises an \code{UNRESOLVED} condition
unless diagnostics are requested. Malformed arguments are errors.

With diagnostics the result is a \code{prabhakar_evaluation} data frame.
Columns are \code{order} (supplied type), \code{target} (character),
\code{log} (logical), \code{value} and \code{abs_error} (double or MPFR),
\code{exists} (logical), \code{status} and \code{reason} (character),
and \code{precision_bits} (integer working precision, zero if no evaluation).
A character \code{label} column preserves supplied order names.
The status is \code{certified}, \code{divergent} or \code{unresolved}.
A divergent entry has no error bound. An unresolved entry exists but
has no value or bound. Missing MPFR entries display as NaN.
The \code{model} and \code{conversion} attributes are included for
diagnostics and for converted or projected inputs. Log results equal to
zero are indexed by \code{log_zero_indices}, including exact identities.
Mixed numeric and text order columns in diagnostic row binding use exact
rational text or refuse when the encoding would exceed public limits.
Combining intact moment tables with matching columns uses this same
dispatch on subsequent row bindings, while clearing the batch model
and conversion. Edited results are ordinary user data. Retain the
original result for provenance.
}
\seealso{\code{\link{pn_model}}, \code{\link{dPN}},
\code{\link{posteriorPN}} for conditional precision moments.}
\examples{
m <- pn_model(list(mu=c(0,0), Omega=diag(2), family="student", shape=c(a=3)))
momentPN(c("-1/3","0","1"), m, target="T")
momentPN(c(-1,0,1,3), m, target="R2", diagnostics=TRUE)
momentPN(1/2, m, target="S", precision="mpfr", tol="1e-40")
}
