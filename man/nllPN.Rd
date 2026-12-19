\name{nllPN}
\alias{nllPN}
\title{Total Negative Log-Likelihood and Its Intrinsic Derivatives}
\description{
Evaluate the total negative log-likelihood of independent observations
under one specified model. Optionally evaluate its gradient, Hessian
or Hessian-vector products. Bound each absolute error, including
accumulation and final rounding.
}
\usage{
nllPN(x, model, ..., order = 0L, tol = "1e-12", precision = "auto",
      diagnostics = FALSE, control = NULL, directions = NULL,
      accelerated = FALSE, fast_derivatives = FALSE)
}
\arguments{
\item{x}{One or more finite observations, one per row, as in
\code{\link{radiusPN}}. Supply a numeric matrix, a data frame with plain
numeric columns or a matrix of exact decimal or rational strings.
A numeric or exact character vector supplies a batch in dimension one
or a single observation of length \eqn{d} otherwise. Coordinate labels,
when supplied, must agree with the model in content and order.}
\item{model}{A complete specification or an intact \code{PN_model} as in
\code{\link{pn_model}}. For a single-family fit, use \code{fit$model}
when available. For a joint fit, see \code{\link{fitJointPN}} for the
separate evaluation of a rounded model.}
\item{...}{Reserved. Use full names for the options.}
\item{order}{Use 0 for the total, 1 to add its gradient or 2 to add
second derivatives. Orders 1 and 2 use the active family coordinates below.}
\item{tol}{Positive absolute tolerance per requested component, numeric or exact
decimal or rational text. Stored numbers denote their exact binary values.}
\item{precision}{\code{"double"} for binary64, \code{"mpfr"} for MPFR
or \code{"auto"} for binary64 with an MPFR retry on a precision or
representation limit.}
\item{diagnostics}{Logical. Report status and numerical details, including
the methods used and gradient signs for derivative requests.}
\item{control}{\code{NULL} or a named list of working precision
and time limits. See \code{control} in \code{\link{momentPN}} for
the allowed settings, defaults and ranges.}
\item{accelerated}{Use the accelerated order-zero point calculation for
ordinary models. Other families keep the standard calculation. This
option requires order zero when enabled. The default preserves the
previous numerical path. The fitting routines request acceleration
for scalar trial evaluations. Both paths check the same tolerance but
can return different enclosing intervals and rounded values.}
\item{fast_derivatives}{Logical. Use shared derivative series for eligible
ordinary point gradients, Hessians and Hessian-vector products at orders 1
and 2, and try the positive series for eligible beta rows. This option
cannot be used at order zero. The default preserves the former method.}
\item{directions}{At order 2, leave this \code{NULL} for a dense Hessian
or provide a named vector or a matrix with one direction per column to
compute products directly. The names (matrix row names) must equal the
ordered \code{coordinate_names} of the order-1 result. Supply plain
numbers or exact strings. Optional column names must be unique and
nonblank. Up to 64 directions and 67108864 total numerator and denominator
bits are allowed.}
}
\details{
For \eqn{T=S/E[S]}, \eqn{h=d/2} and
\eqn{u_i=(x_i-\mu)^T\Omega^{-1}(x_i-\mu)/2}{u_i = (x_i - mu)^T Omega^(-1) (x_i - mu) / 2}, define
\eqn{L_h(u)=E[T^h\exp(-uT)]}{L_h(u) = E[T^h exp(-u T)]}. The result is
\deqn{
-\sum_{i=1}^n \log f(x_i)
= n[h\log(2\pi)+\frac{1}{2}\log|\Omega|]
  -\sum_{i=1}^n\log L_h(u_i).
}{-sum_i log f(x_i) = n [h log(2 pi) + log|Omega| / 2] - sum_i log L_h(u_i).}
Each observation has its own independent mixing precision. A density
can exceed one, so the total can be negative. In contrast,
\code{dPN(x, model, log = TRUE, method = "row_nll")} returns each
observation's log density without negating it.

The joint calculation accumulates contributions in ball arithmetic.
With acceleration, ordinary point models at order zero may first use an enclosed scalar
moment polynomial or a shifted-contour tail. The polynomial uses
the next moment to bound the integrated Taylor remainder. Internal
coefficient calculations can use up to 384 guard bits within
\code{precision_max}. The reported \code{precision_bits} refers to
accumulation and output. After a miss, eligible intermediate radii may
share a symmetric Mellin contour with separate discretization and
truncation bounds. See \file{scalar-series.md} in the installed
package for details.
For eligible ordinary point calls with either acceleration option, a
stringent tolerance can trigger a trial on a higher allowed precision
tier. A failed trial returns to the requested schedule unless binary64
storage has been excluded or the budget has expired. All returned
components must satisfy the original tolerance. For accelerated derivatives,
up to 256 extra bits can be used within \code{precision_max}. The two
series method labels are \code{derivative_series} and
\code{guarded_derivative_series}. See \file{derivative-series.md}
for the bounds, restrictions and retry policy. For an accelerated
ordinary derivative at a radius argument above 16, a failed MPFR
calculation at a stringent tolerance can also retry with up to 8192
contour nodes, reported as \code{recovered_derivative_mellin}.
This does not relax the requested tolerance or precision cap.

With \code{fast_derivatives = TRUE}, beta derivatives can first try
\code{beta_kummer_series} at 96 to 512 bits for arguments
\eqn{48 \le q(a+\delta)/a \le 512}, where \eqn{q} is half the squared
Mahalanobis distance. If both \eqn{q \le 1} and \eqn{2q/a \le 1} are
verified, keep the regular route. This positive series uses at most 1024 terms per
shifted moment and falls back on failure.
For \eqn{512 < q(a+\delta)/a \le 3072}, \eqn{a \le 16} and
\eqn{a+\delta \le 64}, the same acceleration option and precision
range permit \code{beta_early_residues}. This shifted contour uses at most
192 residues, within the term budget. An unsuccessful attempt returns
to the regular evaluation schedule. See \file{derivative-series.md}.
For beta and ordinary models a failed radial calculation can invoke a
separate tail enclosure. At positive orders the shifted contour
computes the derivatives as well as the scalar. If this fails on a
beta model, a positive series from Kummer's transformation can use
up to 24576 terms per shifted moment. This route reports the maximum
term count across the three shifts. The reported bound applies to the represented
model, including the final conversion to the requested storage format.
It excludes estimation, statistical inversion, projection and any
later arithmetic. The function neither estimates parameters nor
certifies likelihood optimality.

At positive orders the coordinates are intrinsic to the represented
family. With \eqn{\rho=1/a} for non-Gaussian models, the ordered shape
coordinates are as follows.
\describe{
\item{Gaussian}{None.}
\item{Student}{\code{rho}.}
\item{Linked}{\code{rho}, \code{v} with \eqn{v=1/k=c}.}
\item{Beta}{\code{rho}, \code{u} with \eqn{u=1/(a+\delta)}.}
\item{Ordinary}{\code{rho}, \code{u}, \code{v} with
\eqn{b=\alpha a+\delta}, \eqn{u=\alpha^2/b} and
\eqn{v=\alpha(1-\alpha)/b}.}
}
The shape coordinate \eqn{u} is distinct from the row argument \eqn{u_i}.
Next come the location entries \code{mu_1}, ..., \code{mu_d}, then the
lower triangular Cholesky factor \eqn{L} of \eqn{\Omega=LL^T} in row
order. Off-diagonals are \code{L_i_j} and the diagonal coordinates are
\code{eta_i} equal to \eqn{\log L_{ii}}. For example, dimension two ends
with \code{eta_1}, \code{L_2_1}, \code{eta_2}. The derivative holds the
remaining chart coordinates fixed. It excludes directions into other
families and derivatives of a statistical conversion or projection.
The log-likelihood score equals the negative of this gradient.

A call admits at most one million rows and four million coordinates.
Text inputs have the limits given in \code{\link{momentPN}}. The sum of
numerator and denominator bit lengths of exact text observations is
limited to 536870912 bits. Extreme inputs can exhaust numerical,
serialization or runtime budgets. Derivatives have a 262144-component
output ceiling, a 512 MiB work estimate for retained rows and output
balls, and a 32 MiB estimate for MPFR text. These are admission checks.
Total process memory also includes temporary arrays and R objects.
Use directions when a dense result would be too large. No random
numbers are drawn.
}
\value{
At order 0, a single double or MPFR number. With diagnostics, the result is a
one-row \code{prabhakar_evaluation} data frame. Its columns give the
sample size \code{n}, dimension \code{d}, derivative \code{order},
\code{value}, \code{abs_error}, \code{status}, \code{reason},
working \code{precision_bits} (zero if unavailable), and the number
\code{recovered} of observations evaluated by an alternate method
on the successful pass. The \code{fallback} attribute, when present,
identifies these observations by their original row positions and
lists the methods used. The \code{model} and \code{conversion}
attributes accompany diagnostics and converted or projected models.

For status \code{certified}, the stored bound satisfies
\eqn{|\mathrm{value}+\sum_i\log f(x_i)|\leq\mathrm{abs\_error}\leq\mathrm{tol}}{|value + sum_i log f(x_i)| <= abs_error <= tol}.
An unresolved total has status \code{unresolved} and missing value
and bound, or raises \code{UNRESOLVED} without diagnostics. Invalid
inputs and hard resource violations raise errors.

Orders 1 and 2 return a list with \code{status}, \code{reason}, \code{n},
\code{d}, \code{order}, \code{family}, \code{coordinate_names},
\code{shape_chart}, \code{directions}, \code{precision_bits} and
\code{storage}. The matching lists \code{value} and \code{abs_error}
each contain \code{nll}, \code{gradient} and, for order 2, a symmetric
\code{hessian} matrix or an \code{hvp} matrix with one product per column.
For each entry a certified result bounds the absolute discrepancy
from the mathematical component by its reported error, at most
\code{tol}. One storage format is used throughout. For portable indexing
of MPFR vectors use integer positions obtained with \code{match}.
If the joint request cannot be resolved, diagnostics return status
\code{unresolved} and both lists are \code{NULL}. Without diagnostics,
an unresolved request raises \code{UNRESOLVED}.

At positive orders diagnostics give the exact \code{unified} shape
triple as text. Successful calls add the per-row \code{method} and
\code{terms}, the indices \code{recovered}, and \code{gradient_sign}
(-1 or 1 for a strictly signed interval, 0 for an exact zero and
\code{NA} otherwise). The intrinsic \code{stationarity} field is
\code{excluded} if any gradient interval excludes zero,
\code{exact_zero} if every entry is exactly zero, and
\code{inconclusive} otherwise.

For accelerated ordinary derivatives, \code{recovered_derivative_series}
reports a guarded series on a smaller set of rows after a common table
failed. \code{recovered_unrotated_residues} reports a pointwise contour
shift with an unrotated gamma bound. Both are applied before aggregation
and retain the shared time budget. Counts report the accepted row method
and exclude failed attempts. Different methods can change the last bits
of stored values, interval widths and decisions near a tie.

For a dense Hessian, \code{curvature} gives the numbers of certified
positive and negative pivots and the remaining dimension. The
\code{classification} is \code{positive_definite}, \code{negative_definite},
\code{indefinite}, \code{inconclusive} or \code{size_limit} (over 128
coordinates). Symmetric elimination uses the internal ball enclosures
before serialization and stops at the first uncertain pivot. A
singular matrix may be inconclusive. Curvature is chart-dependent
away from stationarity. These diagnostics give no maximum likelihood
existence, global optimality or sampling uncertainty guarantee.
}
\seealso{\code{\link{dPN}}, \code{\link{pn_model}}, \code{\link{posteriorPN}}}
\examples{
m <- pn_model(list(mu = 0, Omega = 1, family = "student", shape = c(a = 3)))
x <- c(-1, 0, 0.5, 1, 1.5)
nllPN(x, m)
nllPN(x, m, diagnostics = TRUE)
nllPN(c("-1/3", "2/3"), m, tol = "1e-35", diagnostics = TRUE)
z <- nllPN(x, m, order = 2L, diagnostics = TRUE)
z$value$gradient
z$abs_error$hessian
z$stationarity
z$curvature
v <- c(rho = 0, mu_1 = 1, eta_1 = 0)
nllPN(x, m, order = 2L, directions = v)$value$hvp
}
