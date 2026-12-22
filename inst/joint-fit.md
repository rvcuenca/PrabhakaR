# Private restart and reporting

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
