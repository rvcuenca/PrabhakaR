\name{fitJointPN}
\alias{fitJointPN}
\alias{print.PN_joint_fit}
\alias{summary.PN_joint_fit}
\title{Fit and Inspect a Restricted Five-Family Joint Likelihood}
\description{
Search a restricted parameter domain for a finite number of events.
Replay the checkpoint by default. Report the exact feasible point,
its numerical display and an optional evaluation of a rounded model
separately.
}
\usage{
fitJointPN(x, ..., epsilon = NULL, steps = 16L, checkpoint = NULL,
           accelerate = FALSE, fast_seconds = 60, replay_seconds = 3600,
           reprice = FALSE, verify = TRUE, seed = NULL, adaptive = TRUE,
           stationary = TRUE, inspect = FALSE)

\method{print}{PN_joint_fit}(x, ...)
\method{summary}{PN_joint_fit}(object, ...)
}
\arguments{
\item{x}{Finite observations, one per row, as a numeric matrix or data
frame with plain numeric columns. A vector is a univariate sample.
Use 1 to 1000 rows and 1 to 8 variables. Ties count as observations.
For printing, supply an intact joint fit.}
\item{...}{Unused. Supply each option once by its full name.}
\item{epsilon}{Positive exact decimal or fraction text, e.g.,
\code{"0.01"} or \code{"1/100"}. No sign, whitespace or exponent.
\code{NULL} gives \code{"1/100"} on a new run and inherits the stored
target on continuation or inspection. A new target on continuation
changes the requested total NLL gap. On inspection the supplied
target must match.}
\item{steps}{Nonnegative integer event budget for this batch. One
event processes a cell or refines a Gaussian enclosure. Preprocessing
and additional subdivisions can take time beyond the event count.
Zero still records a batch and permits initialization or restaging.
Use \code{inspect = TRUE} to avoid appending a batch.}
\item{checkpoint}{Trusted raw completion record, typically
\code{fit$checkpoint}. Preserve values, dimension, order and labels.}
\item{accelerate}{Try an optional preliminary search on a fresh run.}
\item{fast_seconds}{Positive cooperative preliminary search budget.}
\item{replay_seconds}{Positive budget for legacy seed replay, separately
in initialization and verification. Neither time option bounds total cost.}
\item{reprice}{After verification, try a separate numerical model
with rounded location and scatter and unchanged active shape.}
\item{verify}{Replay the completion history. With \code{FALSE} only
the raw checkpoint and unverified bookkeeping are available. Save the
checkpoint privately and inspect later.}
\item{seed}{Optional complete schema-3 tree from a trusted earlier
search. Supply it only for a fresh search with strictly dispersed
observations. This argument does not set the random-number seed.
Leave it at \code{NULL} for a new analysis.}
\item{adaptive}{Logical. Allow additional bounded subdivision of an
ordinary-family tree when a suitable seed or preliminary search is
available. Omit on continuation to retain the recorded choice.}
\item{stationary}{Logical. Use stationary-weight bounds by default.
On a new run, \code{FALSE} selects the earlier 9037 algorithm.
Omit on continuation to preserve the saved method.}
\item{inspect}{With \code{TRUE}, replay a supplied checkpoint without
appending a batch. Omit all search options, including \code{steps}.
Inspection and repricing require \code{verify = TRUE}.}
\item{object}{An intact \code{PN_joint_fit}.}
}
\details{
The \code{epsilon} target applies to the gap in total negative
log-likelihood (NLL) across the restricted domain. The \code{tol}
argument of \code{\link{nllPN}} limits numerical error at a specified model.
Neither argument controls the error in the estimated parameters.

Location is free and scatter is positive definite under the mean-one
precision convention. Include Gaussian and the following four reduced
families with \eqn{1/2 \le a \le 32}. Student has \eqn{2a} degrees of
freedom. Linked has \eqn{1/128 \le ac \le 127/128}. Beta and ordinary
have \eqn{1/32 \le \delta \le 32}. Beta has \eqn{\alpha=1}, while
ordinary has \eqn{1/8 \le \alpha \le 31/32}.

For total negative log-likelihood \eqn{J} on this domain, a finite
verified bracket and feasible point satisfy
\deqn{L \le \inf J \le J(\hat\theta) \le U.}
Value certification tests \eqn{U-L \le \epsilon} in rational arithmetic.
A bound on objective loss gives no parameter error, uniqueness or
sampling guarantee. The unrestricted unified likelihood with free
location, scatter and arbitrarily small tail shape is unbounded.

Strict dispersion implies attainment. Critical dispersion gives a
finite infimum with attainment undecided unless separately proved.
Excess concentration gives unbounded likelihood. Exact Gaussian
optimality can be known while a very tight numerical gap remains open.

\strong{Continuing a search.} To preserve the current method and
target, supply the original data and the raw checkpoint, and omit
\code{epsilon}, \code{adaptive} and \code{stationary}. Tightening
the target can require revisiting previously excluded cells.
Setting \code{stationary = TRUE} can upgrade a 9037 checkpoint for
subsequent batches. For a 9036 record, set \code{adaptive = TRUE}
to upgrade, adding \code{stationary = FALSE} to retain the earlier
ordinary method. Upgrades cannot be reversed within the same history.
See the installed notes \file{completion.md}, \file{adaptive37.md}
and \file{stationary38.md} for algorithm details.

\strong{Checking a result.} Replay uses the same implementation and
can reproduce open or unbounded results. Use only trusted records.
Checksums detect accidental edits. Checkpoints contain the observations.
A saved session can require substantial memory, time and disk space.
Use \code{\link{verifyCompletePN}} to check a raw checkpoint against
the observations and the intended target without extending the search.
}
\value{
A \code{PN_joint_fit} list. The \code{summary} method returns a one-row
data frame. The \code{print} method returns its input invisibly.
\code{claim} reports the supported conclusion. The print and summary
methods check report integrity without rerunning the search.
\code{checkpoint} is the unchanged completion result. Preserve it for
replay. \code{domain} identifies the restricted problem.
\code{package_version} identifies the release producing this report.
For verified results \code{engine} identifies the checkpoint algorithm,
\code{adaptive} its allocation setting and \code{stationary} use of
the stationary-weight cover. These fields are missing when unverified.
The engine tag on a rounded \code{\link{PN_model}} describes the model
format separately.
\code{action}, \code{previous_target}, \code{target} and
\code{target_changed} record the request. \code{elapsed_seconds}
reports separate wall times for completion, replay, inspection and
repricing, excluding input checks and final packaging.

\code{replay} is true on successful replay, false on failure and
missing when deferred. For \code{status = "unverified"}, ignore
embedded solver flags and use no numerical claim. The raw checkpoint
remains available. Otherwise \code{status} is \code{"unbounded"},
\code{"open_gap"} or \code{"value_certified"}. Inspect \code{geometry},
\code{attainment}, \code{global_value_certified} and
\code{global_optimality_certified} separately.

For a verified finite result, \code{lower}, \code{upper} and \code{gap}
are exact fraction strings. \code{point} contains the feasible witness.
\code{display} contains approximations, with \code{display_warning}
when a conversion problem is detected. \code{rounded} is optional.
A successful \code{"point_evaluated"} result includes the rounded
model, its \code{\link{nllPN}} evaluation and an independent comparison
of its new upper bound with the original lower bound. Only a true
\code{rounded$target_proved} establishes the requested bound for this
model. The other possible rounded statuses are \code{"conversion_failed"},
\code{"evaluation_failed"} and \code{"unresolved"}. These leave the
exact point intact. If repricing was omitted or there is no verified
point, \code{rounded} is \code{NULL}.
}
\seealso{\code{\link{fitPN}} for fitting one family,
\code{\link{verifyCompletePN}} for checkpoint replay.}
\examples{
X <- rbind(diag(2), -diag(2))
fit <- fitJointPN(X, steps = 0L, reprice = TRUE)
summary(fit)
fit$point
stopifnot(verifyCompletePN(X, fit$checkpoint, epsilon = "1/100"))
stopifnot(fit$replay, fit$rounded$target_proved)
x <- c(0, 0, 1, 20)
a <- fitJointPN(x, epsilon = "1/1000", steps = 0L, verify = FALSE)
b <- fitJointPN(x, checkpoint = a$checkpoint, inspect = TRUE,
                epsilon = "1/1000")
c1 <- fitJointPN(x, checkpoint = b$checkpoint, steps = 1L)
stopifnot(c1$target == "1/1000", c1$replay)
}
