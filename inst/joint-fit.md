# Joint fitting, verification and private restart

## Routine verified search

A joint fit searches the Gaussian, Student, linked, beta and ordinary
families with restricted shapes, free location and positive definite
scatter. The implementation accepts 1 to 1,000 rows and 1 to 8 variables.
See `help("fitJointPN")` for the closed shape ranges. The unrestricted
unified likelihood can be unbounded; joint-fit bounds pertain only
to the restricted problem.

The following example starts a verified search and continues one
batch if the requested objective gap remains open.

```r
library(PrabhakaR)
x <- c(-1, 0, 1, 20)
goal <- "1/100"
fit <- fitJointPN(x, epsilon = goal, steps = 1L, reprice = TRUE)
stopifnot(isTRUE(fit$replay), fit$status != "unverified",
          verifyCompletePN(x, fit$checkpoint, epsilon = goal))
if (identical(fit$status, "open_gap")) {
    fit <- fitJointPN(x, checkpoint = fit$checkpoint, steps = 2L)
}
stopifnot(isTRUE(fit$replay), fit$status != "unverified", fit$target == goal)
summary(fit)
```

| Quantity | Meaning |
| --- | --- |
| `tol` | Absolute numerical error requested for an evaluation such as `nllPN()`. Inspect the diagnostic status or error bound. |
| `epsilon` | Target gap in total negative log-likelihood. Use positive exact decimal or fraction text in `fitJointPN()`. On continuation, omitting the target preserves the stored fraction. |
| `steps` | Event budget for a batch. Even zero can run initialization. For replay without extending the search, use `inspect = TRUE` with a checkpoint. Time options do not cap the full search. |
| `replay` | Reproduction of the recorded history. An open or unbounded result can replay successfully. Use only trusted records. |
| `global_value_certified` | A finite candidate meets the requested objective gap. A separately evaluated rounded model needs its own `rounded$target_proved` result. |
| `global_optimality_certified` | A separate proof of exact optimality. An exact Gaussian solution can still have an open numerical enclosure. |

An unverified report supports no numerical claim. An unbounded likelihood
has no finite maximizer. For critical data, attainment may remain
undecided. A small objective gap provides no bound on parameter error.
A `PN_joint_fit` retains a checkpoint and can include an exact feasible
point and a separately evaluated rounded model; preserve the exact point.
Use `help("fitJointPN")` and `help("pn_model")` for the result fields
and the separate `PN_model` representation.

## Save and resume in a fresh session

Use a fresh R session and an existing private working directory. Checkpoints
contain the input observations. Store them with the same care as the data.
Do not load untrusted RDS files. Preserve the exact data, labels and order.

The first block deliberately defers replay until after the checkpoint has
been saved. For routine fits leave verification enabled.

```r
library(PrabhakaR)
X <- c(0, 0, 1, 20)
intended <- "1/1000"
a <- fitJointPN(X, epsilon = intended, steps = 16L, verify = FALSE)
stopifnot(a$status == "unverified")
path <- tempfile("private-pn-", tmpdir = getwd(), fileext = ".rds")
saveRDS(list(X = X, z = a$checkpoint, session = sessionInfo()), path,
        version = 3L)
print(path)
```

Keep the intended target in the experiment protocol. In a new session set
`path` to the saved filename and supply the original target independently.

```r
library(PrabhakaR)
intended <- "1/1000"
b <- readRDS(path)
fit <- fitJointPN(b$X, checkpoint = b$z, inspect = TRUE,
                  epsilon = intended, reprice = TRUE)
stopifnot(isTRUE(fit$replay), fit$status != "unverified")
print(fit)
if (fit$status == "open_gap") {
    fit <- fitJointPN(b$X, checkpoint = fit$checkpoint, steps = 16L)
    stopifnot(isTRUE(fit$replay), fit$status != "unverified",
              fit$target == intended)
}
summary(fit)
```

Save each new batch under a new filename. A replay failure can reflect
insufficient seed replay time or a changed numerical environment. Diagnose
the reason before making a claim. Increasing the preliminary time budget
cannot cap completion cost. A finite search may leave the requested gap open.

The exact point is available under `fit$point`. Its scatter corresponds to
mean-one precision. The numeric display is approximate. Use an explicitly
repriced model only after checking its own status and gap bound. An unbounded
likelihood has no finite point. Critical geometry by itself leaves attainment
undecided. Consult `help("fitJointPN")` for the bounded shape domain.

## Checkpoint and search-method compatibility

Saved schema-3 search trees use compatibility tags ending in 9029
through 9031. Completion records carry a separate engine identifier:
the current adaptive engine is `adaptive-9037-v1`, and the
`stationary38` marker records the later stationary-weight method.
These identifiers describe the recorded computation, not the loaded
package version. Never edit compatibility tags, engine identifiers,
method markers or checksums to force a checkpoint to match the package.
To resume an existing search in its recorded mode, omit the
`adaptive` and `stationary` switches. See [the completion notes](completion.md)
for supported upgrades and the [migration guide](migration.md)
for version-specific reproducibility.
