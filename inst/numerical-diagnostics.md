# Numerical diagnostics and model parameterization

## Model conventions

The entries of `mu` and the axes of `Omega` must use the same
coordinate order. Data are organized with one observation per row.
In the package's mean-one precision parameterization, conditional
covariance is `Omega / T` for a positive mixing precision `T` with
mean one. Marginal covariance is `E[1/T] * Omega` when finite.
The scatter matrix is thus generally distinct from the marginal
covariance matrix. The precise family definitions and moment domains
are in `help("pn_model")` and `help("momentPN")`.

## Interpreting error diagnostics

For a successfully certified value, the returned absolute error
bound pertains to the evaluated quantity, scale and represented
parameters. It does not bound model-estimation uncertainty or guarantee
relative accuracy near zero. A request can be unresolved when the
specified tolerance cannot be attained. Distinguish a mathematically
valid zero from a positive result rounded to zero, and distinguish
a divergent moment from an unresolved finite calculation.

Use the diagnostic columns and attributes, including the reported
bounds, before transforming results. See the core manual
(`help("PrabhakaR")`) and function-specific help for the precise
diagnostic conventions. Direct logarithmic evaluation or MPFR output,
where supported, may be useful for small values or strict tolerances.

## Checking numerical consistency

The following example evaluates log densities and the total
negative log-likelihood independently at a fixed Student model.

```r
library(PrabhakaR)

m <- pn_model(list(family = "student", shape = c(a = 3), mu = 0, Omega = 1))
x <- c(-1, 0, 1, 20)
ld <- dPN(x, m, log = TRUE, diagnostics = TRUE)
total <- nllPN(x, m, diagnostics = TRUE)

stopifnot(total$status == "certified",
          abs(total$value + sum(ld$value)) <= total$abs_error +
              sum(ld$abs_error) + 1e-13)
```

This is an illustrative consistency check with an allowance for
floating-point summation; it is not an independent proof of the
numerical engines. The [worked analysis PDF](doc/workflow.pdf) and
the installed `workflow.R` give additional examples.
