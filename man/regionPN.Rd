\name{regionPN}
\alias{regionPN}
\title{Joint Attainability of Fractional Shape Coordinates}
\description{
Check a single fractional shape tuple or an existing model. Compute
the linked and beta limits of fractional kurtosis at a fixed relative
tail intensity. This is a parameter-space calculation. It supplies no
sampling probabilities or confidence levels.
}
\usage{
regionPN(nu, eta, kappa_eta, D_eta, ..., model = NULL, display = FALSE)
}
\arguments{
\item{nu}{Positive tail exponent. Use \code{Inf} for the Gaussian limit.
Omit when supplying \code{model}.}
\item{eta}{Positive finite fractional order. Require \eqn{\nu>4\eta}
for finite \eqn{\nu}. This argument is required in both modes.}
\item{kappa_eta}{Finite nonnegative fractional excess kurtosis.
Omit when supplying \code{model}.}
\item{D_eta}{Relative tail intensity in \eqn{(0,1]} or \code{NA} for
a Gaussian. Omit when supplying \code{model}.}
\item{...}{Reserved. Use argument names in full.}
\item{model}{Optional complete model specification or intact \code{PN_model}.
Use only \code{model} and \code{eta} for this mode. The function validates
the model and uses its represented active shape.}
\item{display}{Logical, for scalar coordinate queries only. By default,
when \eqn{0<D_\eta<1}, classify the supplied binary64 point. Use
\code{display = TRUE} for the conservative comparison of rounded
summaries. Omit this argument with \code{model}.}
}
\details{
Supply plain numeric scalar coordinates. At fixed \eqn{a=\nu/2} and
\eqn{e=\eta}, let
\deqn{A=\log\Gamma(a-2e)+\log\Gamma(a)-2\log\Gamma(a-e).}
For \eqn{k>a} the linked and beta functions are
\eqn{h_L(t)=\log((k-t)/k)} and
\eqn{h_B(t)=\log\Gamma(k)-\log\Gamma(k-t)}, respectively.
For each endpoint, solve
\deqn{I=(a/e)h(e)-h(a)=-\log D_\eta,\qquad J=2h(e)-h(2e).}
The corresponding profile is \eqn{3(\exp(A-J)-1)}. The beta profile
is the lower endpoint, the linked profile the upper endpoint.
Numerical root candidates are refined in ball arithmetic. The log-ratio
error due to a residual in \eqn{I} is at most its magnitude times
\eqn{e/(a-e)}. The comparison also accounts for rounding of the profile.

For \eqn{0<D_\eta<1}, the default comparison refines signed margins
in ball arithmetic if a binary64 comparison is ambiguous. A midpoint
formed from rounded endpoints can fall outside the mathematical interval.
In particular, a displayed model summary may give a different answer
from its original model. To check a represented model, use \code{model}.
With \code{display = TRUE}, a point close to an endpoint can remain
unresolved, as can a positive endpoint too small for an accurate
binary64 display. This guard does not propagate an input error model.
No automatic projection is applied. At \eqn{e=1} and integer \eqn{3\le a\le256},
an exact rational identity can identify a linked or beta endpoint.
Use an original active model to identify other boundary shapes. At
\eqn{D_\eta=1}, both profiles equal the Student value. Matching uses
the uniquely rounded binary64 Student kurtosis, consistent with
\code{\link{pn_model}}. A nearby distinct value within relative
\eqn{10^{-12}} receives an unresolved result. Gaussian input requires
\code{nu = Inf}, \code{kappa_eta = 0} and \code{D_eta = NA}.
Its two finite-tail profiles and margins are undefined.

A successful classification does not imply that the numerical inverse
in \code{pn_model} can construct a model. It accepts only Student and
sufficiently separated ordinary statistical inputs. Classification
from a supplied model concerns the represented native shape. Reentering
its rounded display can change the classification.
}
\value{
A list with \code{classification} (\code{"interior"}, \code{"boundary"},
\code{"exterior"} or \code{"unresolved"}), \code{boundary} (a family
name or missing), the four coordinates, \code{nu_exact}, \code{source}, \code{profiles},
\code{margins}, \code{conditioning} and \code{reason}. The two signed
vertical margins are the linked profile minus the target kurtosis and
the target kurtosis minus the beta profile. Both are positive inside.
These are numerical displays in kurtosis units. They are not Euclidean
distances in the joint parameter space.

For separated finite profiles the conditioning diagnostics include
the width, comparison guard, profile error bounds, ratio of width to guard,
working bits, log gap ratios, log-intensity residuals and a log-slope bound.
The latter concerns the derivative of \eqn{\log(1+\kappa_\eta/3)}
with respect to \eqn{\log D_\eta}. It is rounded upward and checked
against the exact rational ceiling. For model inputs the displayed tail
index can round to the moment threshold. The domain test uses the exact
tail index recorded as rational text in \code{nu_exact}. The flag \code{collapsed} indicates
overlapping binary64 endpoint ranges or the Student limit. A point can
be classified even when its endpoint displays overlap. When refinement
is needed, \code{conditioning$scaled} gives separate binary enclosures for
the two endpoints (\code{linked}, \code{beta}), their signed margins
(\code{margin_linked}, \code{margin_beta}) and \code{width}.
Each row represents \eqn{(v\pm r)2^j}, where \eqn{v}, \eqn{r} and
\eqn{j} are \code{value}, \code{abs_error} and \code{exponent}.
The margins and width are then computed before rounding. They can
differ from differences of the returned displays. A positive endpoint
or active kurtosis may display as zero on underflow. Use the scaled
rows for endpoint and margin signs and magnitudes, keeping the exponent
separate to avoid underflow. A rounded zero entered as a scalar is
treated as exactly zero.

For default scalar queries with \eqn{0<D_\eta<1}, an endpoint above
the largest finite binary64 number can be reported in scaled form
alone. In this case \code{conditioning$profile_overflow} flags the
affected endpoints. Their ordinary profiles and errors are \code{NA},
as are the binary64 guard, width-to-guard ratio, collapse flag and any
overflowing margin or width. Classification then relies exclusively
on the scaled intervals. This extension requires the upper bound on
each log ratio \eqn{\log(1+\kappa_\eta/3)} to be below \eqn{2^{30}}.
Values beyond that range, overflow in other modes, loss of the active
intensity on display or interval comparisons still ambiguous at
4096 working bits can leave the result unresolved.
Numerically unresolved profiles can have missing values, with an
explanation in \code{reason}. Invalid argument combinations raise
\code{PN_error}. Model queries attach the validated model.
}
\seealso{\code{\link{pn_model}}, \code{\link{nllPN}}}
\examples{
regionPN(6, 1, 2, 0.5)
regionPN(6, 1, 3/2, 3/8)
m <- pn_model(list(mu = 0, Omega = 1, family = "linked",
                   shape = c(a = 3, k = 4)))
regionPN(model = m, eta = 1)
}
