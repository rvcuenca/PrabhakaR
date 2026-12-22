# PrabhakaR 0.2.1

This package evaluates the completely monotone Prabhakar
function, constructs and simulates multivariate Prabhakar-normal models,
and fits a restricted family with explicit likelihood bounds. This release
is licensed under the GNU General Public License, version 3 (GPL-3).
The license covers the incorporated PrabhakarCM, PNcontract and PNrecover
code and calibration data. Separately installed dependencies retain their
own licenses. In R, run `RShowDoc("GPL-3")` to read the license.

## Comparison with MittagLeffleR

Both packages evaluate the three-parameter Mittag-Leffler (Prabhakar)
function. PrabhakaR specializes in the completely monotone negative-axis
domain, provides requested absolute error tolerances and diagnostic
bounds, and also supports direct log-scale evaluation and multivariate
Prabhakar-normal models. MittagLeffleR supports other arguments and
classical Mittag-Leffler distribution workflows.

A reproducible same-domain comparison using a separate reference driver
(with some shared FLINT primitives) is available in
[the benchmark report](inst/benchmarks/BENCHMARK.md). It documents the
accuracy and execution-time trade-offs, including unresolved calculations,
underflow, unmatched cases and the limits of the timing comparison.
It does not establish uniform performance superiority.

## Install the source

Use R 4.3 or later with Rcpp, gmp, flint 0.1.5 or later and Rmpfr 1.1-3
or later. Compilation requires C++17 and development files for FLINT 3.1
or later, MPFR and GMP. Windows needs the Rtools release for the installed
R version. For nonstandard library locations set PRABHAKAR_CPPFLAGS and
PRABHAKAR_LIBS. Compiling with fast-math can invalidate numerical guarantees.

Run from the directory containing the source archive in a fresh session.

```r
lib <- file.path(getwd(), "PrabhakaR-021-library")
dir.create(lib, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))
install.packages("PrabhakaR_0.2.1.tar.gz", lib = lib,
                 repos = NULL, type = "source")
library(PrabhakaR, lib.loc = lib)
stopifnot(as.character(getNamespaceVersion("PrabhakaR")) == "0.2.1")
```

To reuse the installation in a later session, restore the library path
with the first three lines before loading the package. Open
`vignette("workflow", package = "PrabhakaR")` for a worked analysis.
The installed `workflow.R` includes additional examples and assertions.

## Start with a model

The entries of `mu` and the axes of `Omega` must use the same coordinate
order. A row is one observation. In this parameterization, conditional
covariance is `Omega / T` for a positive mixing precision with mean one.
Marginal covariance is `E[1/T] * Omega` when finite.

```r
m <- pn_model(list(family = "student", shape = c(a = 3), mu = 0, Omega = 1))
x <- c(-1, 0, 1, 20)
ld <- dPN(x, m, log = TRUE, diagnostics = TRUE)
total <- nllPN(x, m, diagnostics = TRUE)
stopifnot(total$status == "certified",
          abs(total$value + sum(ld$value)) <= total$abs_error +
              sum(ld$abs_error) + 1e-13)
```

## Choose an operation

These are the 15 public functions. For a guide to earlier calls, read
`system.file("migration.md", package = "PrabhakaR")`. Use 9041 in a
separate library to reproduce scripts that still require the former exports.

| Question | Functions |
| --- | --- |
| What is the kernel value, represented law or moment domain? | `prabhakar_cm()`, `pn_model()`, `momentPN()`, `regionPN()` |
| How do I evaluate, simulate or project a distribution? | `dPN()`, `rPN()`, `projectPN()` |
| How far is an observation from the center, and what is the radial law? | `radiusPN()`, `dPNrad()`, `pPNrad()` |
| What are the conditional precision moments and total likelihood? | `posteriorPN()`, `nllPN()` |
| How do I fit one family or the restricted union, then verify a result? | `fitPN()`, `fitJointPN()`, `verifyCompletePN()` |

Use `fitPN()` for a single family and inspect its returned list.
A `PN_joint_fit` retains a checkpoint and can include an exact feasible
point and a separately evaluated rounded model. The original model object
is a `PN_model`.

## Fit, verify and continue

```r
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

The joint fit accepts 1 to 1,000 rows and 1 to 8 variables. The five
families are Gaussian, Student, linked, beta and ordinary. See
`help("fitJointPN")` for the closed shape ranges. Location and positive
definite scatter remain free. The unrestricted unified likelihood can be
unbounded. Joint results apply only to this restricted problem.

| Quantity | Meaning |
| --- | --- |
| `tol` | Absolute numerical error requested for the indicated quantity and scale. Inspect the diagnostic status or error bound. |
| `epsilon` | Target gap in total negative log-likelihood. Use positive decimal or fraction text in `fitJointPN()`. On continuation, omitting the target preserves the stored fraction. |
| `steps` | Budget for a batch. Even zero can run initialization. For replay without a batch, use `inspect = TRUE` with a checkpoint. Time options do not cap the full search. |
| `replay` | Reproduction of the recorded history. An open result can replay successfully. Use only trusted records. |
| `global_value_certified` | A finite candidate meets the requested objective gap. A rounded model needs its own `rounded$target_proved` result. |
| `global_optimality_certified` | A separate proof of exact optimality. An exact Gaussian solution can still have an open numerical enclosure. |

An unverified report supports no numerical claim. Unbounded likelihood has
no finite maximizer. For critical data, attainment may remain undecided.
A small objective gap provides no bound on parameter error. Preserve the
exact point and keep checkpoints private because they contain observations.
See `system.file("joint-fit.md", package = "PrabhakaR")` for deferred replay.

## Version and failure conventions

Use `getNamespaceVersion("PrabhakaR")` for the loaded package. New schema-1
models use the compatibility tag `PrabhakaR-0.2.0.9031`. Existing valid
model tags ending in 9000 through 9031 remain readable. Schema-3 search
trees use tags ending in 9029 through 9031. Completion records have a
separate engine identifier, currently `adaptive-9037-v1`, and a
`stationary38` marker for the later method. Never rewrite tags to match
a package version. Omit method switches when resuming an existing search.

An infinite moment outside its existence domain is divergent. An unresolved
calculation lacks the required numerical enclosure. A valid zero has a
different meaning from a positive value rounded to zero. Use diagnostic
columns and attributes before transforming results. A failed optional
score can leave a valid simulated sample. Retain the observations and
inspect the failure reason. A failed simulation may consume random numbers.

For the mathematical notes under `inst`, versioned filenames identify the
implementation discussed. Read `completion.md` for the active joint workflow
and the dated notes when replaying earlier calculations. See NEWS.md for
the change history.
