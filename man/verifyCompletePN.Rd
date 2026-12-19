\name{verifyCompletePN}
\alias{verifyCompletePN}
\title{Replay a Restricted Joint Likelihood Checkpoint}
\description{
Reproduce the recorded calculation for a checkpoint from
\code{\link{fitJointPN}} using the original observations. Optionally
require that the stored total negative log-likelihood (NLL) tolerance
matches an independently specified target.
}
\usage{
verifyCompletePN(x, certificate, ..., seconds = 3600, epsilon = NULL)
}
\arguments{
\item{x}{Original finite numeric observations, one per row, in a
matrix or a data frame with plain numeric columns. A vector denotes a
univariate sample. Use 1 to 1000 rows and 1 to 8 variables. Preserve
values, dimensions, order and labels.}
\item{certificate}{The intact raw checkpoint, typically
\code{fit$checkpoint}. Supply only trusted records.}
\item{...}{Unused. Name each option in full.}
\item{seconds}{Positive finite cooperative time budget in seconds for
replaying a legacy seed. Total replay time can exceed this budget.}
\item{epsilon}{Optional positive total NLL tolerance. Use an unsigned
decimal or fraction string such as \code{"0.01"} or \code{"1/100"}.
A finite numeric scalar denotes its exact stored binary value, which
can differ from the decimal value. With \code{NULL}, replay checks
the recorded target without requiring a separate expected value.}
}
\details{
Replay checks the stored history using the corresponding algorithm
and compares the resulting checkpoint with the supplied record.
It neither extends the search nor changes the target. The same
implementation performs the original calculation and the replay.
Changes in the numerical environment can affect reproducibility.
Checksums help detect accidental edits but cannot authenticate
a record. Keep checkpoints private because they contain observations.

To recover a checked report from a saved checkpoint, use
\code{fitJointPN(x, checkpoint = certificate, inspect = TRUE)}.
For finite cases, inspect \code{global_value_certified} to determine
whether the objective gap meets the target. The separate
\code{global_optimality_certified} flag concerns exact optimality.
A rounded model requires its own evaluation and a separate check
of \code{rounded$target_proved}.
}
\value{
One logical value. A successful replay returns \code{TRUE}, including
for a reproducible open gap or unbounded likelihood. A target mismatch,
inconsistent record or failed replay returns \code{FALSE}. Invalid
tolerance or time arguments raise an error.
}
\seealso{\code{\link{fitJointPN}}}
\examples{
x <- c(-1, 0, 1, 20)
goal <- "1/100"
fit <- fitJointPN(x, epsilon = goal, steps = 1L)
stopifnot(verifyCompletePN(x, fit$checkpoint, epsilon = goal),
          !verifyCompletePN(x, fit$checkpoint, epsilon = "1/200"))
checked <- fitJointPN(x, checkpoint = fit$checkpoint, inspect = TRUE)
stopifnot(checked$replay, identical(checked$checkpoint, fit$checkpoint))
checked$status
}
