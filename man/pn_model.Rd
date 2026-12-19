\name{pn_model}
\alias{pn_model}
\alias{PN_model}
\alias{summary.PN_model}
\title{Construct and Summarize a Prabhakar-Normal Model}
\description{
Validate a model independently of simulation, density evaluation or
estimation. Summarize its moment domains, location, scatter, fractional
coordinates and conversion status without drawing random numbers.
}
\usage{
pn_model(spec, ...)

\method{summary}{PN_model}(object, ..., eta = NULL)
}
\arguments{
\item{spec}{A named list in one of the two forms below, or an intact
\code{PN_model} for validation and reuse.}
\item{object}{A \code{PN_model}.}
\item{...}{Reserved. Use the documented argument names in full.}
\item{eta}{Positive finite numeric scalar for the fractional display.
The default uses \eqn{\nu/(\nu+16)} with \eqn{\nu=2a} for non-Gaussian
models and one for the Gaussian. This choice is independent of any
order used for input conversion.}
}
\details{
Active input has fields \code{mu}, \code{Omega}, \code{family} and,
except for the Gaussian, \code{shape}. Give a finite numeric location
of length 1 through 64 and matching symmetric positive definite scatter.
For one dimension a scalar scatter is also allowed. Supplied coordinate
labels must agree in content and order. Shape values may be numeric
or exact decimal or rational strings. Numeric values denote the actual
stored numbers. Supported families and active coordinates are
\code{gaussian}, \code{student} (\code{a}), \code{linked} (\code{a}
and \code{c} or \code{k}), \code{beta} (\code{a}, \code{delta}) and
\code{ordinary} (\code{a}, \code{alpha} and \code{delta} or \code{b}).

Statistical input has fields \code{mu}, \code{C_eta}, \code{nu},
\code{kappa_eta}, \code{D_eta} and optionally \code{eta}. It supports
Student and numerically resolved ordinary interior models. The inverse
is numerical. All moment statements concern the stored native law.
See \link{PrabhakaR} for constraints and definitions of the fractional
coordinates. Construction does not apply the separate resolution checks
for positive-size simulation.

Let \eqn{S} denote precision under the package's family convention,
\eqn{T=S/E[S]} and \eqn{X\mid T\sim N_d(\mu,\Omega/T)}{X | T ~ N_d(mu, Omega/T)}.
The radius \eqn{R} satisfies
\eqn{R^2=(X-\mu)^\top\Omega^{-1}(X-\mu)}{R^2 = (X - mu)' Omega^(-1) (X - mu)}.
For non-Gaussian models the finite power moments have exactly the following
orders \eqn{s}. The condition is \eqn{s>-a} for \eqn{S} or \eqn{T},
\eqn{-d<s<2a} for \eqn{R},
and \eqn{-d/2<s<a} for \eqn{R^2}. For the Gaussian, every real
order is allowed for \eqn{S=T=1}. The radial lower limits remain and
the radial upper limits are infinite. Every finite endpoint is excluded.

The location is always the center of symmetry. For non-Gaussian laws,
it is the mean exactly when \eqn{a>1/2}. The covariance exists exactly
when \eqn{a>1}. Both exist for the Gaussian. When finite, the covariance
equals \eqn{E[T^{-1}]\Omega}{E[T^(-1)] * Omega}.
}
\value{
\code{pn_model} returns a schema-1 \code{PN_model} containing the engine
tag, dimension, variable labels, family, location \code{mu}, mean-one
precision scatter \code{Omega}, original active shape, conversion receipt
and redundant fields for detecting accidental edits. New models use
\code{PrabhakaR-0.2.0.9031} as a compatibility tag. Check the running
release with \code{packageVersion("PrabhakaR")}. The two identifiers
serve different purposes. Intact schema-1 records with tags from
0.2.0.9000 through 0.2.0.9031 retain their original tag
and receipt. Keep the original record for reuse. Rounded statistical
summaries may describe a different law.

\strong{Obtaining a model from a fit.}
For \code{\link{fitPN}}, inspect the returned list and use
\code{fit$model} only if available.
For a \code{PN_joint_fit} from \code{\link{fitJointPN}}, the exact
\code{fit$point} is a witness with rational geometry. Request
\code{reprice = TRUE} to attempt a separate \code{PN_model} at rounded
geometry. Check \code{fit$rounded$status} before using its evaluation
and \code{isTRUE(fit$rounded$target_proved)} before attributing
the requested gap bound to that rounded model.

\code{summary} returns a list with model identifiers, parameters and
\code{conversion}, plus the following entries.
\describe{
\item{\code{moment_domains}}{A data frame indexed by \code{S}, \code{T},
\code{R} and \code{R2}. Columns \code{lower} and \code{upper} give
exact integers or fractions as strings, or \code{"-Inf"} and \code{"Inf"}.
Both endpoint inclusion flags are false.}
\item{\code{mean_exists}, \code{mean}}{Existence flag and the mean if
finite, otherwise \code{NULL}.}
\item{\code{covariance_exists}, \code{covariance_formula}}{Existence
flag and the formula as text if finite, otherwise \code{NULL}.}
\item{\code{adaptive}, \code{statistical}}{Whether the order was selected
automatically, and the checked numerical display. Status is
\code{"complete"}, \code{"partial"} when only fractional dispersion
exists, \code{"unavailable"} when dispersion does not exist, or
\code{"unresolved"} for a numerical limitation. A reason accompanies an
incomplete display. The same resolution and geometry checks apply as for
fitted models. A display failure leaves the exact domain statements intact.}
}
}
\seealso{\code{\link{PrabhakaR}}, \code{\link{momentPN}},
\code{\link{regionPN}}, \code{\link{projectPN}}, \code{\link{fitPN}},
\code{\link{fitJointPN}}}
\examples{
spec <- list(mu = c(u = 0, v = 1), Omega = diag(2),
             family = "student", shape = c(a = "3/4"))
model <- pn_model(spec)
view <- summary(model, eta = 0.5)
view$moment_domains
stopifnot(view$mean_exists, !view$covariance_exists,
          view$statistical$status == "partial",
          identical(pn_model(model), model))

converted <- pn_model(list(mu = 0, C_eta = 1.5, nu = 6, eta = 1,
                           kappa_eta = 3, D_eta = 1))
summary(converted, eta = 1)$statistical$C_eta
}
