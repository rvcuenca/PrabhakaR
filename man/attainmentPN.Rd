\name{attainmentPN}
\alias{attainmentPN}
\alias{verifyAttainmentPN}
\alias{print.PN_attainment}
\title{Certify Global Maximum Likelihood Attainment at the Critical Guard}
\description{
Apply sufficient tests to the full guarded Prabhakar-normal likelihood.
Return a decision with replay information, or report why no decision
was obtained. No optimization is performed.
}
\usage{
attainmentPN(x, ..., max_flats = 10000L, max_work = 10000000L,
             max_windows = 10000L)

verifyAttainmentPN(x, certificate, ...)

\method{print}{PN_attainment}(x, ...)
}
\arguments{
\item{x}{Observations as in \code{\link{criticalGuardPN}}. Supply a
plain numeric vector, a numeric matrix or a data frame of plain numeric
columns with 1 to 1000 finite observations and 1 to 8 variables.
For printing, supply the returned object.}
\item{certificate}{A result of \code{attainmentPN} to recompute and
compare with the original data in the original order.}
\item{...}{Use full argument names for options. Extra arguments are
ignored only by the print method.}
\item{max_flats, max_work}{Enumeration limits for \code{\link{criticalGuardPN}}.}
\item{max_windows}{Whole number from 0 to 1000000. Admit the per-site
projection and determinant tests only when the number of heaviest
sites times the number of observations outside one such site is at
most this limit. Other tests can return a decision with zero budget.}
}
\details{
The question is whether a finite fit maximizes the likelihood over
free location, positive definite scatter and all five reduced families
(Gaussian, Student, linked, beta and ordinary), with \eqn{a \ge A_X}
where applicable. Here \eqn{A_X} is the exact sample guard. It can
differ from the lower endpoint used by \code{\link{fitJointPN}}.
Neither the fitting domain nor any checkpoint is changed.

The tests use the stored binary coordinates as exact numbers and retain
all repetitions. They check critical flats, multiplicities, symmetry,
empirical Gaussian radii, affine decompositions and comparisons with
limiting likelihoods as scatter degenerates. The point-only escape
comparisons require ruling out all larger critical flats.
The order of observations can affect the success of sufficient tests.
See \code{system.file("attainment.md", package = "PrabhakaR")} for
the mathematical hypotheses, inequalities and resource limits.

An existence certificate makes no claim about optimality of a
supplied fit, uniqueness or recovery of all maximizers. Increasing a
budget helps only when that budget prevented a test. These tests do
not decide every sample. No decision depends on a floating-point
likelihood tolerance.
}
\value{
\code{attainmentPN} returns a list of class \code{PN_attainment}.
\describe{
\item{\code{status}}{\code{"attained"} proves existence.
\code{"nonattained"} proves a finite supremum without a maximizer.
\code{"unbounded"} signals affine rank deficiency and Gaussian collapse
for every finite guard. \code{"unresolved"} leaves the question open.}
\item{\code{reason}, \code{evidence}}{Name of the successful rule and
its supporting data, or a stopping reason and optional details.
Row references are one-based. Reasons for an inconclusive result include
\code{flat_limit}, \code{work_limit}, \code{window_limit},
\code{product_limit}, \code{singular_window} and \code{no_certificate}.}
\item{\code{domain}, \code{guard}, \code{geometry}}{The domain label
\code{"critical_guard"}, exact rational guard string (missing if
unavailable) and the complete \code{PN_guard} diagnostic.}
\item{\code{windows}, \code{max_windows}}{Determinant windows charged
in full batches per attempted site, and the specified limit.}
\item{\code{data}, \code{schema}}{A copy of the numeric observation
matrix with labels, and the result format version.}
}
\code{verifyAttainmentPN} returns a logical scalar. It returns true
only for a conclusive result that exactly matches a fresh computation
on the normalized input, including labels, with the recorded limits.
Replay uses the installed rules and can change across versions. A false
result does not establish the opposite conclusion. Invalid observations
raise an error. The print method returns its input invisibly.
}
\seealso{\code{\link{criticalGuardPN}}, \code{\link{verifyCompletePN}}}
\examples{
x <- c(0, 0, 10, 11, 12)
a <- attainmentPN(x)
a
stopifnot(a$status == "attained", verifyAttainmentPN(x, a))

y <- c(0, 0, 0, 1)
b <- attainmentPN(y)
stopifnot(b$guard == "3/2", b$status == "nonattained",
          verifyAttainmentPN(y, b))
attainmentPN(rep(2, 4))
attainmentPN(c(-4, -1, rep(0, 4), 1, 4))
}
