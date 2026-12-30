# PrabhakaR

## Certified Numerical Evaluation of the Prabhakar Function and Prabhakar-Normal Models

PrabhakaR evaluates the three-parameter Mittag-Leffler (Prabhakar)
function at nonpositive real arguments in the completely monotone
parameter regime. It also supports simulation, projection and
likelihood-based estimation for multivariate Prabhakar-normal models.

With `diagnostics = TRUE`, `prabhakar_cm()` and `dPN()` report
**certified absolute error bounds** for successful evaluations.
Each bound applies to the stored value on the requested scale, including
direct log evaluations. For a model, the bound concerns the represented
parameters. It does not quantify parameter uncertainty or error in a
conversion from a different parameterization. If the evaluator cannot
meet the requested tolerance within its resource limits, it reports a
failure.

## Key capabilities

- Evaluate the Prabhakar function on its completely monotone domain,
  with ordinary-scale or logarithmic results and optional error diagnostics.
- Construct, evaluate, simulate and project multivariate Prabhakar-normal
  distributions.
- Compute moments, radial densities and probabilities, conditional precision
  moments, and fractional shape diagnostics.
- Evaluate total negative log-likelihoods and derivatives, fit individual
  families, or search a restricted five-family model domain with
  resumable likelihood bounds.

## Numerical performance

The benchmarks below compare **PrabhakaR 0.2.1** and **MittagLeffleR 0.4.1**
on their shared domain. They measure special-function evaluation only.
The results apply to those versions and exclude statistical modeling
routines.

The related [MittagLeffleR](https://cran.r-project.org/package=MittagLeffleR)
package implements the optimal parabolic contour method of
[Garrappa (2015)](https://doi.org/10.1137/140971191). Its documented
[`mlf()` interface](https://search.r-project.org/CRAN/refmans/MittagLeffleR/html/mlf.html)
returns function values without per-value error enclosures and supports
a broader range of arguments. MittagLeffleR also provides classical
Mittag-Leffler distribution functions. Prabhakar-normal models form a
distinct statistical family.
The comparison concerns the error bounds returned to the user. It does
not assess the error analyses underlying other numerical methods.

### Accuracy

The comparison used 154 inputs across 16 parameter sets and
high-accuracy reference intervals. The reference calculations share
some FLINT/Arb primitives with PrabhakaR. The counts below use upper
bounds on observed numerical error for this grid.

| Numerical criterion | PrabhakaR | MittagLeffleR |
| --- | ---: | ---: |
| Upper ordinary absolute error at most 1e-12 | 154/154 | 151/154 |
| Positive finite ordinary results with absolute error at most 1e-12 and relative error at most 1e-8 | 145/154 | 141/154 |
| Upper absolute log error at most 1e-12 | 153/154 | 138/154 |
| Maximum upper ordinary absolute error among finite results | 4.92e-13 | 1.77e-7 |
| Returned ordinary error bounds enclosing the reference interval | 154/154 | Not returned |
| Returned log error bounds enclosing the reference interval | 153/153 returned | Not returned |

![Accuracy thresholds across 154 common-domain cases](inst/benchmarks/figures/accuracy.png)

**Figure 1.** Accuracy criteria across the entire benchmark grid.
Log results compare PrabhakaR's direct logarithmic evaluator with
the logarithm of MittagLeffleR's ordinary-scale output.

### Execution time

| Matched timing measure | Scalar calls | Fixed-shape vectors |
| --- | ---: | ---: |
| Complete matched pairs | 133 | 12 |
| PrabhakaR faster | 117 | 12 |
| MittagLeffleR faster | 16 | 0 |
| Ratio of sums of paired median times (MittagLeffleR/PrabhakaR) | 5.00 | 7.74 |
| Median paired time ratio | 6.79 | 6.80 |

![Paired execution-time ratios for matched scalar and vector inputs](inst/benchmarks/figures/timing.png)

**Figure 2.** Distribution of execution-time ratios, including cases
favoring MittagLeffleR. Timings measure ordinary value-only calls on one
Linux host (not diagnostic, higher-precision or statistical model
operations), restricted to complete pairs with positive finite outputs
meeting both common error thresholds. Of 136 eligible scalar pairs, 133 completed timing; 12 of
16 shape vectors qualified and completed. The ratios are descriptive,
not a universal speed guarantee or a comparison at identical internal
tolerances.

Absolute tolerance does not guarantee relative accuracy. In this grid,
four positive PrabhakaR targets rounded to zero despite meeting the
absolute tolerance, and one direct log evaluation reached a resource limit.
MittagLeffleR returned one negative ordinary value. Higher precision and stricter tolerances can increase
computation. See the [benchmark guide](inst/benchmarks/BENCHMARK.md)
for all findings, reference calculations, limitations and reproducible data.

## Installation

Choose a tag from the [published releases](https://github.com/rvcuenca/PrabhakaR/releases).
The example below installs version 0.2.3 once the `v0.2.3` tag is available.

```r
install.packages("remotes")
remotes::install_github("rvcuenca/PrabhakaR", ref = "v0.2.3", upgrade = "never")
library(PrabhakaR)
```

To install the current `main` branch, omit `ref = "v0.2.3"`.

PrabhakaR requires R 4.3 or later, a C++17 toolchain, and compatible
FLINT (3.1 or later), MPFR and GMP development libraries when building
from source. Windows users need the matching Rtools and compatible
development libraries. See the [installation guide](inst/installation.md)
for requirements, source-archive installation and configuration.

## Quick start

### Evaluate the Prabhakar function

The evaluator accepts nonnegative `x`, representing the argument `-x`
of the three-parameter Mittag-Leffler function. Use positive
`alpha`, `beta` and `gamma` with `alpha <= 1` and
`beta >= alpha * gamma`.

```r
prabhakar_cm(c(0, 1, 5), alpha = 0.5, beta = 1, gamma = 1,
             tol = "1e-12", diagnostics = TRUE)
```

Each successfully certified diagnostic value includes an absolute error
bound satisfying the requested tolerance on the evaluated scale, including
rounding to the stored result. Use `log = TRUE` for direct logarithmic
evaluation (where tolerance applies to the log scale) or
`precision = "mpfr"` for multiple-precision output.
A request may fail if the numerical tolerance cannot be attained.

### Construct and use a statistical model

```r
model <- pn_model(list(
  family = "student", shape = c(a = 3),
  mu = 0, Omega = 1
))

x <- c(-1, 0, 1, 20)
dPN(x, model, log = TRUE, diagnostics = TRUE)

set.seed(42)
simulated <- rPN(100L, model)
head(simulated)

nllPN(x, model, diagnostics = TRUE)
```

For multivariate data, use one row per observation and align the
coordinate labels of `mu`, `Omega` and the data.
`Omega` is the model's scatter matrix, not necessarily the marginal
covariance matrix. See `help("pn_model")` for the parameterization.

## Visualizing Prabhakar-normal densities

### Univariate density and tails

Compare the five supported families at zero location and unit scatter.
The ordinary-scale panel shows the central densities; the direct
log-density panel makes differences in the tails easier to see.
The non-Gaussian examples all have shape `a = 2`. The scatter is held
fixed, not the marginal variance.

```r
library(PrabhakaR)

specs <- list(
  Gaussian = list(family = "gaussian"),
  Student = list(family = "student", shape = c(a = 2)),
  Linked = list(family = "linked", shape = c(a = 2, c = 0.25)),
  Beta = list(family = "beta", shape = c(a = 2, delta = 0.5)),
  Ordinary = list(family = "ordinary",
                  shape = c(a = 2, alpha = 0.5, delta = 0.5))
)

models <- lapply(specs, function(s) {
  pn_model(c(s, list(mu = 0, Omega = 1)))
})

x <- seq(-8, 8, length.out = 401)
density <- vapply(models, function(m) dPN(x, m), numeric(length(x)))
log_density <- vapply(models, function(m) dPN(x, m, log = TRUE),
                      numeric(length(x)))

cols <- c("#222222", "#0072B2", "#D55E00", "#009E73", "#CC79A7")
op <- par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.7, 0.8))
matplot(x, density, type = "l", lty = 1:5, col = cols, lwd = 2,
        xlim = c(-4, 4), xlab = "x", ylab = "Density", main = "Ordinary scale")
legend("topright", legend = names(models), col = cols, lty = 1:5,
       lwd = 2, bty = "n", cex = 0.85)
matplot(x, log_density, type = "l", lty = 1:5, col = cols, lwd = 2,
        xlab = "x", ylab = "Log density", main = "Logarithmic scale")
par(op)
```

![Univariate Prabhakar-normal density curves on ordinary and logarithmic scales](inst/figures/pn-density-univariate.png)

**Figure 3.** Selected Prabhakar-normal densities at common location and
scatter. The Gaussian has much lighter tails than the four non-Gaussian
examples. The linear panel focuses on the central range.

### Bivariate density

Evaluate a bivariate ordinary Prabhakar-normal density on a grid. The
positive off-diagonal scatter entry produces elliptical density contours
tilted along the positive diagonal.

```r
library(PrabhakaR)

model2 <- pn_model(list(
  family = "ordinary",
  shape = c(a = 2, alpha = 0.5, delta = 0.5),
  mu = c(0, 0),
  Omega = matrix(c(1, 0.6, 0.6, 1), nrow = 2)
))

g <- seq(-4, 4, length.out = 81)
xy <- as.matrix(expand.grid(x1 = g, x2 = g))
z <- matrix(dPN(xy, model2), nrow = length(g))

filled.contour(g, g, z, asp = 1,
               color.palette = function(n) hcl.colors(n, "YlGnBu"),
               xlab = expression(x[1]), ylab = expression(x[2]),
               main = "Bivariate Prabhakar-normal density",
               key.title = title(main = "Density", cex.main = 0.9))
```

![Filled contours of a bivariate ordinary Prabhakar-normal density](inst/figures/pn-density-bivariate.png)

**Figure 4.** Bivariate density with zero location, unit diagonal scatter
entries and off-diagonal scatter 0.6. The color key displays density,
not probability.

### Three-dimensional density surface

Using the same grid `g` and density matrix `z` from the preceding
bivariate example, display the density as a three-dimensional surface.
The facet colors follow density height.

```r
# Reuse g and z from the preceding bivariate density example.
facet_height <- (z[-1, -1] + z[-1, -ncol(z)] +
                 z[-nrow(z), -1] + z[-nrow(z), -ncol(z)]) / 4
palette <- hcl.colors(64, "YlGnBu")
facet_col <- palette[1L + floor(63 * facet_height / max(z))]

p <- persp(g, g, z, theta = -35, phi = 30, expand = 0.7,
           zlim = c(0, 1.05 * max(z)), col = facet_col,
           border = NA, shade = 0.12, ticktype = "detailed",
           nticks = 5, cex.axis = 0.85, xlab = "", ylab = "", zlab = "",
           main = "Bivariate Prabhakar-normal density")
text(trans3d(0, -5.6, 0, p), expression(x[1]), xpd = NA)
text(trans3d(-5.6, 0, 0, p), expression(x[2]), xpd = NA)
text(trans3d(-5.5, 4.8, max(z) / 2, p), "Density", pos = 2, xpd = NA)
```

![Three-dimensional surface of the bivariate ordinary Prabhakar-normal density](inst/figures/pn-density-surface.png)

**Figure 5.** Three-dimensional view of the same bivariate density as
Figure 4. Surface height represents the joint probability density at
each coordinate pair.

### Effect of the shape parameters

For the ordinary Prabhakar-normal family, vary one active shape parameter
at a time around the reference model `a = 2, alpha = 0.5, delta = 0.5`.
Here `delta = b - alpha * a > 0` and `0 < alpha < 1`. The other
two active shape coordinates remain fixed in each comparison. Location
and scatter also remain fixed; marginal variances need not be equal
(and do not exist in the `a = 0.75` example).

The following setup is shared by the univariate and bivariate examples.

```r
library(PrabhakaR)

shape_values <- list(
  a = c(0.75, 2, 6),
  alpha = c(0.125, 0.5, 0.875),
  delta = c(0.125, 0.5, 2)
)

make_model <- function(parameter, value, mu, Omega) {
  shape <- c(a = 2, alpha = 0.5, delta = 0.5)
  shape[parameter] <- value
  pn_model(list(family = "ordinary", shape = shape,
                mu = mu, Omega = Omega))
}
```

#### Univariate shape comparisons

Plot the central density on the ordinary scale and the right tail on
the natural log-density scale. Within each row, all panels use identical
axis limits. The black dashed curve is the common reference model.

```r
x <- seq(-12, 12, length.out = 401)
curves <- lapply(names(shape_values), function(parameter) {
  models <- lapply(shape_values[[parameter]], function(value) {
    make_model(parameter, value, mu = 0, Omega = 1)
  })
  list(
    density = vapply(models, function(m) dPN(x, m), numeric(length(x))),
    log_density = vapply(models, function(m) dPN(x, m, log = TRUE),
                         numeric(length(x)))
  )
})
names(curves) <- names(shape_values)

cols <- c("#0072B2", "#222222", "#D55E00")
styles <- c(1, 2, 3)
density_limits <- c(0, max(vapply(curves, function(y) max(y$density), 0.0)))
log_limits <- range(vapply(curves, function(y) range(y$log_density), numeric(2)))

op <- par(mfrow = c(2, 3), mar = c(3.4, 3.8, 2.3, 0.8),
          mgp = c(2.2, 0.65, 0), tcl = -0.3)
for (parameter in names(curves)) {
  matplot(x, curves[[parameter]]$density, type = "l", col = cols,
          lty = styles, lwd = 2, xlim = c(-4, 4), ylim = density_limits,
          xlab = "x", ylab = "Density", main = paste("Vary", parameter))
  legend("topright", paste(parameter, "=", shape_values[[parameter]]),
         col = cols, lty = styles, lwd = 2, bty = "n", cex = 0.88)
}
for (parameter in names(curves)) {
  matplot(x, curves[[parameter]]$log_density, type = "l", col = cols,
          lty = styles, lwd = 2, xlim = c(0, 12), ylim = log_limits,
          xlab = "x", ylab = "Log density")
}
par(op)
```

![Univariate Prabhakar-normal densities as a, alpha and delta vary individually](inst/figures/pn-shape-univariate.png)

**Figure 6.** One-at-a-time shape variation at zero location and unit
scatter. The selected values of `a` produce particularly large
differences in the displayed tails; the selected values of `alpha` and
`delta` also yield visible changes in tail density. These are
illustrative comparisons, not universal monotonicity statements.

#### Bivariate shape comparisons

Use the same shape settings at zero location and a fixed scatter matrix
with unit diagonal entries and off-diagonal entry 0.6. Evaluate the
natural log-density on a common grid. All panels have identical coordinate
limits and share one color scale and the same contour levels.

```r
g <- seq(-5, 5, length.out = 61)
xy <- as.matrix(expand.grid(x1 = g, x2 = g))
Omega2 <- matrix(c(1, 0.6, 0.6, 1), nrow = 2)
grids <- lapply(names(shape_values), function(parameter) {
  lapply(shape_values[[parameter]], function(value) {
    m <- make_model(parameter, value, mu = c(0, 0), Omega = Omega2)
    matrix(dPN(xy, m, log = TRUE), nrow = length(g))
  })
})

# One color scale and the same log-density contour levels for all panels.
breaks <- seq(floor(min(unlist(grids))), ceiling(max(unlist(grids))),
              length.out = 65)
cols <- hcl.colors(64, "Viridis")

op <- par(no.readonly = TRUE)
layout(matrix(c(1, 2, 3, 10, 4, 5, 6, 10, 7, 8, 9, 10),
              nrow = 3, byrow = TRUE), widths = c(1, 1, 1, 0.35))
par(mar = c(2.0, 2.4, 1.9, 0.5), oma = c(2.0, 2.0, 0.4, 0.2),
    mgp = c(1.6, 0.45, 0), tcl = -0.25)
for (i in seq_along(grids)) {
  parameter <- names(shape_values)[i]
  for (j in seq_along(grids[[i]])) {
    z <- grids[[i]][[j]]
    image(g, g, z, col = cols, breaks = breaks, asp = 1,
          useRaster = TRUE, axes = FALSE, xlab = "", ylab = "",
          main = paste(parameter, "=", shape_values[[parameter]][j]))
    axis(1, at = c(-4, 0, 4))
    axis(2, at = c(-4, 0, 4), las = 1)
    box()
    contour(g, g, z, levels = c(-16, -12, -8, -4), add = TRUE,
            drawlabels = FALSE, col = "white", lwd = 0.7)
  }
}
par(mar = c(2, 0.3, 2, 2.8))
key <- matrix((head(breaks, -1) + tail(breaks, -1)) / 2, nrow = 1)
image(c(0, 1), breaks, key, col = cols, breaks = breaks,
      useRaster = TRUE, axes = FALSE, xlab = "", ylab = "")
axis(4, las = 1)
box()
mtext("Log density", side = 3, line = 0.3, cex = 0.85)
mtext(expression(x[1]), side = 1, outer = TRUE, line = 0.5)
mtext(expression(x[2]), side = 2, outer = TRUE, line = 0.5)
layout(1)
par(op)
```

![Nine bivariate Prabhakar-normal log-density contour panels comparing a, alpha and delta](inst/figures/pn-shape-bivariate.png)

**Figure 7.** Bivariate shape variation. Each row varies the parameter
named in its panel titles; the middle column repeats the reference model.
The white curves mark common natural log-density levels (-16, -12, -8,
and -4, where present within the plotted domain). The color key gives
natural log-density, not probability. These models have the same density
at the center under the package's mean-one precision parameterization;
shape changes are apparent away from the center.

All five figures use only PrabhakaR and base R graphics. The
[figure-generation script](inst/examples/density-plots.R) saves the plots
as PNG files when run from the repository root.

## Available functions

| Task | Functions |
| --- | --- |
| Special-function evaluation | `prabhakar_cm()` |
| Model construction, moments and shape diagnostics | `pn_model()`, `momentPN()`, `regionPN()` |
| Density, simulation and projection | `dPN()`, `rPN()`, `projectPN()` |
| Radial analysis | `radiusPN()`, `dPNrad()`, `pPNrad()` |
| Conditional precision and likelihood derivatives | `posteriorPN()`, `nllPN()` |
| Sample concentration and critical shape guard | `criticalGuardPN()` |
| Existence at the critical guard | `attainmentPN()`, `verifyAttainmentPN()` |
| Maximizing laws at the critical guard | `mleSetPN()`, `verifyMLESetPN()` |
| Fitting and checkpoint verification | `fitPN()`, `fitJointPN()`, `verifyCompletePN()` |

## Statistical modeling and estimation

### Check the sample geometry

`criticalGuardPN()` computes the
critical lower bound on the reduced shape `a`. Use the same plain numeric
observations as for `fitJointPN()`. Repeated rows matter.

```r
library(PrabhakaR)
g <- criticalGuardPN(c(0, 0, 0, 1))
g$guard          # "3/2"
g$witness$rows   # 1 2 3
g$restricted     # "unbounded" at the existing lower endpoint a = 1/2
```

Here the three repeated observations force a guard of 3/2. A search
that admits Student shapes below it with free location and scatter has
unbounded likelihood. Attainment at the guard requires separate analysis.
For `status == "unresolved"`, inspect `lower`, `upper` and `reason`. With
`status == "nonspanning"`, no finite guard suffices. See
`help("criticalGuardPN")` for work limits and the exact input convention.
This diagnostic leaves the fitting domain and checkpoints unchanged.

A fast check tries to prove that every cyclic block of `d + 1` distinct
sites stays affinely independent under any single exchange. It also checks
the largest possible counts on each flat using the observed multiplicities.
Success (`reason == "point_cover"`) proves the guard `d * m / (2 * (n - m))`
for maximum site count `m` and rules out ties with larger flats. Failure leaves the usual search
available. The code never assumes general position.

### Check whether the maximum exists

Use `attainmentPN()` for the full five-family model with free location,
positive definite scatter and the exact lower bound `a >= A_X`.

```r
x <- c(0, 0, 10, 11, 12)
a <- attainmentPN(x)
a$status                        # "attained"
verifyAttainmentPN(x, a)        # TRUE
attainmentPN(c(0, 0, 0, 1))$status  # "nonattained" at a >= 3/2
attainmentPN(rep(1, 4))$status      # "unbounded"
attainmentPN(c(-4, -1, rep(0, 4), 1, 4))$status  # "unresolved"
```

An attained result proves existence without identifying a maximizing
fit. Nonattainment means that a finite supremum can only be approached.
An unresolved result supports neither conclusion. Inspect `reason` and
`geometry` before increasing a work limit. The result contains a copy of
the observations for replay. See `help("attainmentPN")` for scope and limits.

### Recover maximizing laws when the proof is complete

Version 0.2.3.9003 adds a separate calculation over the full guarded domain.

```r
x <- c(0, 0, 0, 1, 1)
a <- mleSetPN(x)
a$guard                       # "3/4"
a$mle_set                     # "exact"
a$maximizers[[1]]$Omega       # "6/25"
verifyMLESetPN(x, a, details = TRUE)

R <- 2^52
x <- rep(c(-R-1, -R, 0, R, R+1), c(2, 3, 4, 3, 2))
a <- mleSetPN(x)
a$multiplicity$exact          # 2 distinct Student laws
a$maximizers[[2]]$mu_interval # keep rational endpoints
```

An exact set includes every maximizing law, with equivalent parameterizations
counted once. A finite unattained supremum and an unbounded likelihood both
give an empty set. An unresolved set can still have proved existence,
exclusions or a lower count. Check `attainment`, `escape`, `student_escape`,
`mle_set` and `stops` separately. A verified partial record leaves its
undecided fields open. The outer region gives necessary bounds only.
See `help("mleSetPN")` and the [proof notes](inst/mle-set.md).

### Fit and verify

Use `fitPN()` to fit an individual model family and inspect the returned
status. A fitted candidate need not be a proven global optimum.

```r
library(PrabhakaR)

observations <- c(-1, 0, 1, 20)
student <- pn_model(list(
  family = "student", shape = c(a = 3),
  mu = 0, Omega = 1
))
fit_one <- fitPN(observations, student)
fit_one$status
```

For the same four observations, use `fitJointPN()` to search across
Gaussian, Student, linked, beta and ordinary families within a documented
restricted shape domain. The data can have 1 to 1,000 rows and 1 to 8
variables.

```r
fit <- fitJointPN(observations, epsilon = "1/100", steps = 1L)
summary(fit)
```

Here `epsilon` requests a bound of 0.01 on the total negative
log-likelihood gap. A finite search may end with an open gap:
successful checkpoint replay does not by itself establish global
optimality or the requested gap. An objective bound is not a
parameter-uncertainty bound. The unrestricted unified likelihood may
be unbounded. Search budgets do not guarantee elapsed time.
Keep checkpoints private because they contain the observations.

See the [joint-fitting guide](inst/joint-fit.md) and
`help("fitJointPN")` for interpreting results, verifying and
resuming searches.

## Documentation and resources

- Run `vignette("workflow", package = "PrabhakaR")` for a worked example.
- The [installation guide](inst/installation.md) covers dependencies,
  source installation and reproducibility.
- The [diagnostics guide](inst/numerical-diagnostics.md) explains the model
  parameterization, error bounds and consistency checks.
- The [benchmark guide](inst/benchmarks/BENCHMARK.md) includes detailed
  results and reproducible comparison scripts for version 0.2.1.
- The [density evaluation note](inst/density-batch.md) explains the
  handling of mixed batches and large parameter values introduced in 0.2.2.
- The [joint-fitting guide](inst/joint-fit.md) covers likelihood bounds
  and checkpoints.
- Consult the [migration guide](inst/migration.md) and
  [release history](NEWS.md) for compatibility and version changes.

## References and citation

- Garrappa, R. (2015). Numerical evaluation of two and three parameter
  Mittag-Leffler functions. *SIAM Journal on Numerical Analysis, 53*(3),
  1350–1369. [DOI](https://doi.org/10.1137/140971191).
- Gill, G., & Straka, P. (2018). *MittagLeffleR: Using the Mittag-Leffler
  distributions in R*. [DOI](https://doi.org/10.6084/m9.figshare.6235898.v1).
- Giusti, A., et al. (2020). A practical guide to Prabhakar fractional
  calculus. *Fractional Calculus and Applied Analysis, 23*(1), 9–54.
  [DOI](https://doi.org/10.1515/fca-2020-0002).
- Cuenca, R. R., Patungan, W. R., & Ragas, R. (2026). Complete monotonicity
  of the Srivastava-Tomovski function and its Laplace-Wright realization:
  Necessary and sufficient conditions. Preprint.
  [arXiv:2608.08198](https://doi.org/10.48550/arXiv.2608.08198).

To cite PrabhakaR itself, use `citation("PrabhakaR")` in R.

## License

PrabhakaR is distributed under the GNU General Public License, version 3
(GPL-3). See [licensing details](inst/licensing.md).

## Guarded global likelihood

See [the cumulative manuscript](theory/global/master.tex) and the
[versioned evidence requirements](theory/global/9005/ACCEPTANCE.md).
Use `mleSetPN(x)` for sufficient proofs in the critically guarded model.
Inspect `attainment`, `escape` and `mle_set` separately. A retained
finite witness can prove existence while the complete set is unresolved.
The `representatives` field describes closed normalized shape boxes only
when recovery succeeds. Use `verifyMLESetPN(x, result, details=TRUE)`
to replay a version 1, 2 or 3 record. The bounded search in `fitJointPN()`
uses a different domain.

Version 3 can bracket escape when only points are critical, defeat every
critical Student candidate on a line, and certify additional empty sets
by translated inequalities. For example, with `x <- c(-5:5,20)`, the
Gaussian and critical Student fits both lose. The maximizing family
remains open. An exclusion of Student at the guard leaves higher Student
shapes eligible.
