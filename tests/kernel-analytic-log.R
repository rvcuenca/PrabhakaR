library(PrabhakaR)
options(warn = 2)

# The ordinary value is not required to form a logarithm on the
# exponential line. Exercise the portable path, mixed batches and
# cancellation of the gamma factor at beta = gamma = 1 or 2.
for (mode in c("auto", "mpfr", "double")) {
    z <- prabhakar_cm(c(0, 5000, 1e19), 1, c(1, 2, 1), c(1, 2, 1),
                      precision = mode, control = list(precision_start = 128L),
                      log = TRUE, diagnostics = TRUE)
    stopifnot(all(z$value == c(0, -5000, -1e19)), all(z$abs_error <= 1e-12),
              identical(attr(z, "log_zero_indices"), 1L))
    if (mode != "double") {
        for (i in 2:3) {
            row <- z$receipt[[i]]
            stopifnot(z$value[i] == row$log_value, z$abs_error[i] == row$log_bound,
                      row$input$alpha == "1/1", row$method == "analytical_special")
        }
    }
}
# Nontrivial log Gamma offset. Force auto promotion at an exact non-dyadic
# input and check against a separate MPFR reference at higher precision.
q <- Rmpfr::mpfr(15001, 384L) / 3
ref <- -q - log(Rmpfr::mpfr(2, 384L))
for (mode in c("auto", "mpfr")) {
    v <- prabhakar_cm("15001/3", 1, 3, 3, log = TRUE, precision = mode,
                      tol = "1e-50", diagnostics = TRUE)
    stopifnot(methods::is(v$value, "mpfr"),
              abs(v$value - ref) <= v$abs_error, v$abs_error <= 1e-50)
}
# The ordinary value remains useful when representable in the transfer
# budget. For remote arguments the returned bound must cover the center.
a <- prabhakar_cm(1000, 1, 1, 1, precision = "mpfr", diagnostics = TRUE)
stopifnot(a$value > 0, a$abs_error < a$value * 1e-20)
b <- prabhakar_cm("1e308", 1, 1, 1, precision = "auto", diagnostics = TRUE)
stopifnot(b$value == 0, b$abs_error > 0, b$abs_error <= 1e-12,
          identical(attr(b, "rounded_zero"), 1L))
# The requested precision cap must not be bypassed by a looser retry.
e <- tryCatch(prabhakar_cm("15001/3", 1, 3, 3, log = TRUE, precision = "mpfr",
                           tol = "1e-50", control = list(precision_max = 128L)),
              PN_error = identity)
stopifnot(inherits(e, "PN_error"), e$status == "UNRESOLVED")
# At the origin all admissible alpha and gamma share 1/Gamma(beta).
v <- prabhakar_cm(0, 0.5, 1000, 1, log = TRUE, precision = "auto",
                  diagnostics = TRUE, tol = "1e-35")
stopifnot(abs(v$value + lgamma(Rmpfr::mpfr(1000, 384L))) <= v$abs_error,
          v$abs_error <= 1e-35)
# A tiny beta can also give a large log Gamma offset at the origin.
# log Gamma(b) = -log(b) + log Gamma(1+b). At b = 10^-4000 the
# correction is less than 10^-3999 in magnitude.
v <- prabhakar_cm(c(0, 799), 1, "1e-4000", "1e-4000", log = TRUE,
                  precision = "auto", diagnostics = TRUE, tol = "1e-35")
ref <- -4000 * log(Rmpfr::mpfr(10, 384L)) - c(0, 799)
stopifnot(all(abs(v$value - ref) <= v$abs_error), all(v$abs_error <= 1e-35))
# Exercise the shared two-scale certification of a non-exponential ray.
r <- prabhakar_cm("1e30", 1, 2, 1, log = TRUE, precision = "mpfr",
                  tol = "1e-40", diagnostics = TRUE)
stopifnot(abs(r$value + 30 * log(Rmpfr::mpfr(10, 384L))) <= r$abs_error,
          r$abs_error <= 1e-40)

# Guard both the midpoint and the radius before exact conversion. Some
# FLINT versions clamp direct mag-to-double conversion at 2^-1000.
guard <- utils::getFromNamespace("pcm_dyadic_conversion_guard", "PrabhakaR")
Q <- flint::fmpq
check_guard <- function() {
    old <- options("flint.rnd")
    on.exit(options(old))
    for (rnd in c("N", "U", "D", "A", "Z")) {
        flint::flintRnd(rnd)
        for (cast in list(flint::mag, flint::arf)) {
            for (k in c(-4000L, -2050L, 2050L, 4000L)) {
                x <- Q(10L)^k
                for (v in list(cast(x), flint::arf(-x))) {
                    err <- tryCatch(guard(v), error = identity)
                    stopifnot(inherits(err, "pcm_dyadic_budget"))
                }
            }
            for (k in c(-1000L, 0L, 1000L))
                stopifnot(isTRUE(guard(cast(Q(10L)^k))))
            stopifnot(isTRUE(guard(cast(Q(0L)))))
        }
    }
}
check_guard()
# The explicit ordinary MPFR request must stay within the transfer budget.
e <- tryCatch(prabhakar_cm("1e308", 1, 1, 1, precision = "mpfr"),
              PN_error = identity)
stopifnot(inherits(e, "PN_error"), e$status == "RESOURCE_EXHAUSTED")

# At high working precision a perfectly ordinary midpoint can have an
# exceptionally small radius. Keep the latter bounded relative to p.
bits <- list(precision_start = 8192L, precision_max = 8192L)
z <- prabhakar_cm(0, 1, 3, 3, precision = "auto", control = bits,
                  diagnostics = TRUE)
stopifnot(z$value == 0.5, z$abs_error == 0)
z <- prabhakar_cm(1000, 1, c(3, 3.5, 4), c(3, 3.5, 4),
                  log = TRUE, precision = "auto", control = bits,
                  diagnostics = TRUE)
ref <- -1000 - lgamma(Rmpfr::mpfr(c(3, 3.5, 4), 384L))
stopifnot(all(abs(z$value - ref) <= z$abs_error), all(z$abs_error <= 1e-12))
err <- tryCatch(guard(flint::mag(Q(2L)^(-1000000L)), radius_bits = 100000L),
                error = identity)
stopifnot(inherits(err, "pcm_dyadic_budget"))
