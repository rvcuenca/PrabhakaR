pcm_pnd_scalar <- function(x, name) {
  if (!pcm_exact_vector(x) || length(x) != 1L)
    pcm_abort("INVALID_INPUT", paste(name, "must be a scalar exact number"))
  # A second nested handler would catch the resource condition raised by
  # the first and incorrectly relabel it as malformed input.
  tryCatch(pcm_q(x), error = function(e) {
    status <- if (inherits(e, "pcm_resource_exhausted")) "RESOURCE_EXHAUSTED" else "INVALID_INPUT"
    pcm_abort(status, paste(name, conditionMessage(e)))
  })
}

pcm_pnd_shape <- function(alpha, beta, gamma, half_dim) {
  a <- pcm_pnd_scalar(alpha, "alpha")
  g <- if (is.null(gamma)) half_dim + flint::fmpq(3L) else pcm_pnd_scalar(gamma, "gamma")
  b <- if (is.null(beta)) a * g + pcm_one() else pcm_pnd_scalar(beta, "beta")
  one <- pcm_one()
  delta <- b - a * g
  if (!pcm_lt(pcm_zero(), a) || !pcm_le(a, one) ||
      !pcm_lt(pcm_zero(), g) || !pcm_le(pcm_zero(), delta))
    pcm_abort("INVALID_INPUT", "shape must satisfy 0 < alpha <= 1, gamma > 0 and beta >= alpha * gamma")
  on_seam <- pcm_eq(delta, pcm_zero())
  gaussian <- on_seam && pcm_eq(a, one)
  if (on_seam && !gaussian) {
    # Cuenca, Proposition 3.3. The raw cancellation density and the
    # strict density at (alpha, beta + 1, gamma + 1) are equal.
    b <- b + one
    g <- g + one
  }
  if (!gaussian && !pcm_lt(half_dim, g)) {
    reason <- if (on_seam) "cancellation branch requires gamma > d/2 - 1" else
      "noncancelled branch requires gamma > d/2"
    pcm_abort("INVALID_INPUT", reason)
  }
  list(a = a, b = b, g = g, gaussian = gaussian)
}

pcm_pnd_radial <- function(data, check) {
  indices <- seq_len(data$d)
  rows <- lapply(indices, function(i) flint::fmpq(data$Sigma[i, ]))
  residuals <- lapply(indices, function(i) {
    flint::fmpq(data$x[, i]) - flint::fmpq(data$mu[i])
  })
  zero <- pcm_zero()
  Q <- flint::fmpq(numeric(nrow(data$x)))
  determinant <- pcm_one()
  # Exact symmetric elimination. Update each coordinate column across all
  # observations using the same multiplier from the Schur complement.
  for (j in indices) {
    if (!check()) pcm_abort("RESOURCE_EXHAUSTED", "soft elapsed limit in scatter factorization")
    pivot <- rows[[j]][j]
    if (!pcm_lt(zero, pivot))
      pcm_abort("INVALID_INPUT", "scatter must be positive definite")
    determinant <- determinant * pivot
    r <- residuals[[j]]
    Q <- Q + r * r / pivot
    if (j < data$d) for (i in seq.int(j + 1L, data$d)) {
      if (!check()) pcm_abort("RESOURCE_EXHAUSTED", "soft elapsed limit in scatter factorization")
      entry <- rows[[i]][j]
      if (!pcm_eq(zero, entry)) {
        multiplier <- entry / pivot
        rows[[i]] <- rows[[i]] - multiplier * rows[[j]]
        residuals[[i]] <- residuals[[i]] - multiplier * r
      }
    }
  }
  list(u = Q / pcm_two(), determinant = determinant)
}

pcm_pnd_log_normalizer <- function(shape, half_dim, determinant, bits) {
  two <- pcm_ball(pcm_two())
  log_norm <- -pcm_ball(half_dim) * log(two * flint::arb_const_pi(prec = bits)) -
    log(pcm_ball(determinant)) / two
  if (shape$gaussian) return(log_norm)
  log_norm + lgamma(pcm_ball(shape$g)) +
    lgamma(pcm_ball(shape$b - shape$a * half_dim)) -
    lgamma(pcm_ball(shape$g - half_dim))
}

pcm_pnd_exp_enclosure <- function(log_ball, log_interval) {
  zero <- pcm_zero()
  cutoff <- flint::fmpq(-800L)
  # exp(-800) < 2^-1075 since log(2) < 0.7. Avoid huge negative
  # exponents in rational conversion while still certifying a returned zero.
  if (pcm_le(log_interval$hi, cutoff))
    return(list(lo = zero, hi = pcm_one() / pcm_two()^1075L))
  if (pcm_le(log_interval$lo, cutoff))
    return(list(lo = zero, hi = pcm_interval(exp(pcm_ball(log_interval$hi)))$hi))
  interval <- pcm_interval(exp(log_ball))
  interval$lo <- pcm_max(zero, interval$lo)
  interval
}

pcm_pnd_from_receipt <- function(endpoints) {
  list(lo = pcm_internal_q(endpoints$lower), hi = pcm_internal_q(endpoints$upper))
}

pcm_pnd_row <- function(u, shape, get_norm, eps_abs, eps_log, lim, precisions, check, index) {
  zero <- pcm_zero()
  log_only <- !is.null(eps_log)
  gamma_mix <- !is.null(shape$weight)
  direct <- shape$gaussian || gamma_mix || pcm_eq(u, zero)
  divisor <- flint::fmpq(4L)
  reason <- "binary64 value or log tolerance was not attained"
  for (bits in precisions) {
    if (!check()) pcm_abort("RESOURCE_EXHAUSTED", "soft elapsed time limit", index)
    flint::flintPrec(bits)
    attempt <- tryCatch({
      norm <- get_norm(bits, !direct)
      if (direct) {
        if (gamma_mix) {
          h <- u / shape$rate
          tilt <- pcm_one() - shape$weight + shape$weight * (shape$order / shape$base_a) / (pcm_one() + h)
          log_density <- norm$log_ball - pcm_ball(shape$order) * log1p(pcm_ball(h)) + log(pcm_ball(tilt))
        } else {
          log_density <- norm$log_ball - if (shape$gaussian) pcm_ball(u) else lgamma(pcm_ball(shape$b))
        }
        J <- pcm_interval(log_density)
        if (!log_only) I <- pcm_pnd_exp_enclosure(log_density, J)
      } else {
        inner <- lim
        inner$precision_start <- bits
        kernel_at <- function(arg) {
          kernel <- pcm_eval_one(shape$a, shape$b, shape$g, arg,
                                 if (log_only) flint::fmpq(4L) else eps_abs / (divisor * norm$scale$hi),
                                 if (log_only) eps_log / divisor else NULL,
                                 "mpfr", inner, check)
          if (!identical(kernel$status, "CERTIFIED_SUCCESS_CONDITIONAL_ON_IMPLEMENTATION_VALIDATION"))
            pcm_abort(kernel$status, paste("Prabhakar kernel", kernel$reason), index, kernel)
          flint::flintPrec(bits)
          pcm_pnd_from_receipt(if (log_only) kernel$log_enclosure else kernel$source_enclosure)
        }
        # K is decreasing. Its lower endpoint uses the larger radial argument.
        if (is.null(norm$mean)) {
          K <- kernel_at(u)
        } else {
          K <- kernel_at(u / norm$mean$lo)
          if (!pcm_eq(norm$mean$lo, norm$mean$hi))
            K$hi <- kernel_at(u / norm$mean$hi)$hi
        }
        if (log_only) {
          J <- list(lo = norm$log_interval$lo + K$lo, hi = norm$log_interval$hi + K$hi)
        } else {
          I <- list(lo = pcm_max(zero, K$lo) * pcm_max(zero, norm$scale$lo),
                    hi = K$hi * norm$scale$hi)
        }
      }
      value <- if (log_only) {
        pcm_certify_pair(J, eps_log, "binary64", bits)
      } else {
        pcm_certify_pair(I, eps_abs, "binary64", bits)
      }
      if (isTRUE(value$ok)) list(value = value$value, abs_error = value$bound)
    }, error = identity)
    if (inherits(attempt, "prabhakar_error")) stop(attempt)
    if (inherits(attempt, "pcm_resource_exhausted"))
      pcm_abort("RESOURCE_EXHAUSTED", conditionMessage(attempt), index)
    if (inherits(attempt, "error")) {
      reason <- conditionMessage(attempt)
    } else if (!is.null(attempt)) {
      if (!check()) pcm_abort("RESOURCE_EXHAUSTED", "soft elapsed time limit", index)
      return(attempt)
    }
    divisor <- divisor * flint::fmpq(4L)
  }
  if (!check()) pcm_abort("RESOURCE_EXHAUSTED", "soft elapsed time limit", index)
  pcm_abort("UNRESOLVED", reason, index)
}


evaluate_density_portable <- function(points, location, scatter, alpha, beta, gamma,
                                      tol, log, diagnostics, control, unified = NULL,
                                      recover = FALSE, replay_native = FALSE) {
  recover <- recover && log && !is.null(unified) && is.null(control)
  limits <- check_controls(control)
  deadline <- proc.time()[["elapsed"]] + limits$max_seconds
  check <- function() proc.time()[["elapsed"]] < deadline
  pcm_need()
  old_prec <- options("flint.prec")
  on.exit(options(old_prec), add = TRUE)
  tolerance <- pcm_pnd_scalar(tol, "tol")
  if (!pcm_lt(pcm_zero(), tolerance)) pcm_abort("INVALID_INPUT", "tol must be positive")
  d <- ncol(points)
  if (is.null(location)) location <- numeric(d)
  if (is.null(scatter)) scatter <- diag(d)
  if (d == 1L && pcm_plain_numeric(scatter) && is.null(dim(scatter)) &&
      length(scatter) == 1L) scatter <- matrix(scatter, 1L, 1L)
  if (!pcm_plain_numeric(location) || !is.null(dim(location)) ||
      length(location) != d || any(!is.finite(location))) {
    pcm_abort("INVALID_INPUT", "location must be a finite numeric vector of length d")
  }
  if (!pcm_plain_numeric(scatter) || !is.matrix(scatter) || any(dim(scatter) != d) ||
      any(!is.finite(scatter)) || any(scatter != t(scatter))) {
    pcm_abort("INVALID_INPUT", "scatter must be a finite, exactly symmetric d by d matrix")
  }
  half <- flint::fmpq(d) / pcm_two()
  shape <- if (is.null(unified)) pcm_pnd_shape(alpha, beta, gamma, half) else
    .pnd_portable_reduced(unified, half)
  rescale_beta <- !shape$gaussian && is.null(shape$weight) && pcm_eq(shape$a, pcm_one()) &&
    pcm_true(shape$g >= 4L) && pcm_true(shape$g <= 16L) && pcm_true(shape$b - shape$g >= 172L)
  finite <- if (length(points)) rowSums(!is.finite(points)) == 0L else logical()
  index <- which(finite)
  geom <- list(x = points[finite, , drop = FALSE], mu = location, Sigma = scatter, d = d)
  radial <- pcm_pnd_radial(geom, check)
  cache <- new.env(parent = emptyenv())
  get_norm <- function(bits, need_scale) {
    key <- as.character(bits)
    norm <- cache[[key]]
    if (is.null(norm)) {
      norm <- if (is.null(unified)) {
        list(log_ball = pcm_pnd_log_normalizer(shape, half, radial$determinant, bits))
      } else .pnd_reduced_norm(shape, half, radial$determinant, bits)
    }
    if (need_scale && log && is.null(norm$log_interval)) {
      norm$log_interval <- pcm_interval(norm$log_ball)
    }
    if (need_scale && !log && is.null(norm$scale)) {
      norm$scale <- pcm_interval(exp(norm$log_ball))
      if (!pcm_lt(pcm_zero(), norm$scale$hi)) stop("invalid density normalizer enclosure")
    }
    cache[[key]] <- norm
    norm
  }
  precisions <- unique(c(seq.int(limits$precision_start, limits$precision_max,
                                 by = limits$precision_step), limits$precision_max))
  value <- rep.int(if (log) -Inf else 0, nrow(points))
  error <- numeric(nrow(points))
  if (length(index)) {
    keys <- pcm_string(radial$u)
    first <- which(!duplicated(keys))
    evaluate_row <- function(i) {
      if (rescale_beta && !pcm_eq(radial$u[i], pcm_zero())) {
        value <- pcm_pnd_beta_point(radial$u[i], shape, get_norm, tolerance, log, precisions, check)
        if (!is.null(value)) return(value)
      }
      pcm_pnd_row(radial$u[i], shape, get_norm, tolerance, if (log) tolerance,
                  limits, precisions, check, index[i])
    }
    rows <- lapply(first, function(i) {
      # A native batch miss says nothing about its other radii. Recover
      # each distinct radius in the requested density engine first, on
      # either scale. Request the complete pair even for value-only calls.
      # Native errors are not a signal to switch methods.
      if (replay_native) {
        if (!check()) pcm_abort("RESOURCE_EXHAUSTED", "soft elapsed time limit", index[i])
        row <- points[index[i], , drop = FALSE]
        one <- .pnd_native_density(row, location, scatter, unified, tol, log, TRUE)
        if (!check()) pcm_abort("RESOURCE_EXHAUSTED", "soft elapsed time limit", index[i])
        if (!is.null(one)) return(one)
      }
      if (!recover) return(evaluate_row(i))
      tryCatch(evaluate_row(i), prabhakar_error = function(e)
        .pnd_recover_log(e, "density", index[i], points, location, scatter, unified, tol))
    })
    positions <- match(keys, keys[first])
    value[index] <- vapply(rows, `[[`, numeric(1L), "value")[positions]
    if (diagnostics) error[index] <- vapply(rows, `[[`, numeric(1L), "abs_error")[positions]
  }
  if (!check()) pcm_abort("RESOURCE_EXHAUSTED", "soft elapsed time limit")
  names(value) <- rownames(points)
  if (!diagnostics) return(value)
  result <- evaluation_table(value, error, rownames(points))
  if (recover && length(index)) {
    # Reconstruct receipt positions after exact radius deduplication.
    reasons <- vapply(rows, function(z) if (is.null(z$recovered)) "" else z$recovered, "")
    at <- which(nzchar(reasons[positions]))
    if (length(at))
      result <- .pnd_log_receipt(result, "density", index[at], reasons[positions[at]])
  }
  result
}
