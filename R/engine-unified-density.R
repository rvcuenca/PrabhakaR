.pnd_native_density <- function(points, location, scatter, shape, tol, log, diagnostics) {
  tryCatch(native_unified_density(points, location, scatter, shape$a, shape$alpha,
                                  shape$b, shape$weight, tol, log, diagnostics),
           error = native_failure)
}

.pnd_unified_density <- function(points, location, scatter, shape, tol, log, diagnostics, control,
                                 recover = FALSE) {
  if (shape$family == "gaussian")
    return(evaluate_pnd_density(points, 1L, 1L, 1L, location, scatter,
                                log = log, tol = tol, diagnostics = diagnostics, control = control))
  # The native geometry engine has bounded batch dimensions. The portable
  # evaluator also handles larger batches and caller-selected controls.
  if (is.null(control) && ncol(points) <= 64L && nrow(points) <= 1000000L) {
    result <- .pnd_native_density(points, location, scatter, shape, tol, log, diagnostics)
    if (!is.null(result)) {
      if (!diagnostics) return(result)
      return(evaluation_table(result$value, result$abs_error, names(result$value)))
    }
  }
  evaluate_density_portable(points, location, scatter, NULL, NULL, NULL,
                            tol, log, diagnostics, control, unified = shape, recover = recover)
}

# Only two identified arithmetic refusals can transfer to the other route.
# Each attempt evaluates exactly one finite row at the original tolerance.
# The called route has recovery disabled, so neither retries nor error
# conversions can cycle. All other errors, time limits and interrupts escape.
.pnd_recover_log <- function(failure, requested, i, points, location, scatter, law, tol,
                             replay = FALSE) {
  primary <- requested == "density"
  expected <- if (primary) "Prabhakar kernel DYADIC_RATIONAL_EXPONENT_BUDGET" else
    "radial enclosure unsuccessful at observation 1"
  if (!identical(failure$status, "RESOURCE_EXHAUSTED") ||
      !identical(failure$reason, expected)) {
    if (inherits(failure, "prabhakar_error")) stop(failure)
    pcm_abort(failure$status, failure$reason, i, failure)
  }
  row <- points[i, , drop = FALSE]
  # The native batch returns NULL if even one row needs the portable engine.
  # Before leaving the requested route, try this qualifying radius alone.
  # NULL means it too needs portable arithmetic, which has already refused.
  if (primary && replay) {
    single <- .pnd_native_density(row, location, scatter, law, tol, TRUE, TRUE)
    if (!is.null(single)) return(single)
  }
  alt <- tryCatch({
    if (primary)
      .pnd_row_log(row, location, scatter, law, tol, TRUE, NULL)
    else
      .pnd_unified_density(row, location, scatter, law, tol, TRUE, TRUE, NULL)
  }, prabhakar_error = function(e) {
    pcm_abort(e$status, paste0("alternate log density: ", e$reason,
              " (", requested, ": ", expected, ")"), i,
              list(requested = requested, primary = failure, alternate = e))
  })
  list(value = alt$value, abs_error = alt$abs_error, recovered = expected)
}

.pnd_log_receipt <- function(result, requested, index, reason) {
  attr(result, "fallback") <- data.frame(
    index = unname(index), requested = requested,
    used = if (requested == "density") "row_nll" else "density",
    status = "RESOURCE_EXHAUSTED", reason = unname(reason))
  result
}

.pnd_portable_reduced <- function(unified, half) {
  # Each component here was already reduced to a canonical base-ten fraction.
  rational <- function(x) {
    pair <- strsplit(x, "/", fixed = TRUE)[[1L]]
    flint::fmpq(num = pair[1L], den = if (length(pair) == 2L) pair[2L] else "1")
  }
  a <- rational(unified$a)
  if (!is.null(unified$weight)) {
    weight <- rational(unified$weight)
    return(list(gaussian = FALSE, base_a = a, order = a + half, weight = weight, rate = a + weight))
  }
  alpha <- rational(unified$alpha)
  b <- rational(unified$b)
  list(gaussian = FALSE, base_a = a, base_b = b, a = alpha, b = b + alpha * half, g = a + half)
}

.pnd_reduced_norm <- function(shape, half, determinant, bits) {
  if (!is.null(shape$weight)) {
    value <- pcm_pnd_log_normalizer(list(gaussian = TRUE), half, determinant, bits) +
      lgamma(pcm_ball(shape$order)) - lgamma(pcm_ball(shape$base_a)) -
      pcm_ball(half) * log(pcm_ball(shape$rate))
    return(list(log_ball = value))
  }
  if (pcm_eq(shape$a, pcm_one())) {
    m <- shape$base_a / shape$base_b
    lm <- log(pcm_ball(m))
    interval <- list(lo = m, hi = m)
  } else {
    lm <- log(pcm_ball(shape$base_a)) + lgamma(pcm_ball(shape$base_b)) -
      lgamma(pcm_ball(shape$base_b + shape$a))
    interval <- pcm_interval(exp(lm))
    if (!pcm_lt(pcm_zero(), interval$lo)) stop("precision mean needs higher precision")
  }
  value <- pcm_pnd_log_normalizer(shape, half, determinant, bits) - pcm_ball(half) * lm
  list(log_ball = value, mean = interval)
}
