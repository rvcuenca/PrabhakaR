# Physical shape and eta are exact. Compute lower and upper log endpoints
# separately since both small eta and large b can lose an entire difference
# in a fixed-precision log-Gamma subtraction.
.pnd_stat_logs <- function(a, b, link, e, full, bits) {
    Q <- gmp::as.bigq
    v <- if (full) c(Q(1), -e, -2L * e) else c(Q(1), -e)
    s <- if (full) c(v, -a) else v
    # H(-s) is finite and positive even at s=-a in the proper chart.
    # The Gamma(a+s) term must not be evaluated at that final entry.
    side <- function(up) {
        G <- function(x, u) .fg_bound(x, "lgamma", u, bits)
        logh <- .fg_bound(1L + link * s, "log", up, bits) +
            G(1L + b, up) - G(1L + b + (b * link) * s, !up)
        logf <- G(a + v, up) - G(a, !up) + logh[seq_along(v)]
        list(h = logh, f = logf)
    }
    lower <- side(FALSE)
    upper <- side(TRUE)
    combine <- function(x, y) {
        scale <- x$f[1L] + x$f[2L] / e
        if (!full) return(scale)
        ratio <- x$f[3L] - 2L * y$f[2L]
        intensity <- if (link == 0L) Q(0) else x$h[4L] - (a / e) * y$h[2L]
        c(scale, ratio, intensity)
    }
    lo <- combine(lower, upper)
    hi <- combine(upper, lower)
    # Strict Jensen and variance inequalities hold away from the Gaussian
    # stratum. The Student reference has exactly unit relative tail intensity.
    if (any(lo > hi) || lo[1L] <= 0L ||
        (full && (lo[2L] <= 0L || (link > 0L && hi[3L] >= 0L)))) return(NULL)
    budget <- Q(2)^(-70L)
    width <- hi - lo
    if (any(width > budget) || any(width > budget * abs(lo))) return(NULL)
    # The Student inverse tests the rounded kurtosis itself. Rounding
    # the log ratio before expm1 can move the result by a full ulp.
    # Exponentiate outward, subtract exactly and require one rounding
    # cell for both endpoints. At eta = 1 the recurrence gives 3/(a-2).
    kurt <- NA_real_
    if (full && lo[2L] < 710L) {
        if (link == 0L && e == 1L) {
            kurt <- .pnd_stat_display(3L / (a - 2L))
        } else {
            w <- c(.fg_bound(lo[2L], "exp", FALSE, bits),
                   .fg_bound(hi[2L], "exp", TRUE, bits))
            k <- .pnd_stat_display(3L * (w - 1L))
            if (is.na(k[1L]) || is.na(k[2L]) || k[1L] != k[2L]) return(NULL)
            kurt <- k[1L]
        }
    }
    list(logs = (lo + hi) / 2L, kurt = kurt)
}

.pnd_stat_display <- function(q) {
    suppressWarnings(as.numeric(flint::arf(flint::fmpq(as.character(q)),
                                           prec = 53L, rnd = "N")))
}

pnd_statistical <- function(model, eta = 1) {
    .pnd_check_model(model)
    .pnd_statistical_resolved(model, eta)
}

# Only use after the current call has validated the active law and geometry.
.pnd_statistical_resolved <- function(model, eta) {
    if (!pcm_exact_vector(eta) || length(eta) != 1L || is.na(eta) ||
        (is.numeric(eta) && !is.finite(eta)))
        stop("eta must be a positive scalar number or exact string.")
    e <- .fg_gmp_q(pcm_q(unname(eta)))
    if (e <= 0L) stop("eta must be strictly positive.")
    normal <- model$family == "gaussian"
    a <- .fg_gmp_q(model$abc[["a"]])
    first <- normal || a > e
    full <- normal || a > 2L * e
    result <- list(status = if (full) "complete" else if (first) "partial" else "unavailable",
                   family = model$family, mu = model$mu,
                   eta = .pnd_stat_display(e), eta_exact = as.character(e),
                   nu = if (normal) Inf else .pnd_stat_display(2L * a),
                   nu_exact = if (normal) "Inf" else as.character(2L * a),
                   C_eta = NULL, kappa_eta = NA_real_, D_eta = NA_real_,
                   log_D_eta = NA_real_, dispersion_exists = first,
                   fourth_fractional_moment_exists = full,
                   bits = NA_integer_, reason = NULL)
    unresolved <- function(message) {
        result$status <- "unresolved"
        result$reason <- message
        result
    }
    if (!is.finite(result$eta) || result$eta <= 0) result$eta <- NA_real_
    if (!normal && (!is.finite(result$nu) || result$nu <= 0)) result$nu <- NA_real_
    if (is.na(result$eta) || is.na(result$nu))
        return(unresolved("eta or nu is outside the positive binary64 range."))
    if (normal) {
        result$C_eta <- model$Omega
        result$kappa_eta <- 0
        return(result)
    }
    if (!first) {
        result$reason <- "Fractional dispersion requires a > eta."
        return(result)
    }
    b <- .fg_gmp_q(model$abc[["b"]])
    link <- .fg_gmp_q(model$abc[["c"]])
    for (bits in c(128L, 256L, 512L, 1024L, 2048L, 4096L)) {
        result$bits <- bits
        logs <- .pnd_stat_logs(a, b, link, e, full, bits)
        if (!is.null(logs)) break
    }
    if (is.null(logs))
        return(unresolved("Log moments could not be separated at the precision limit."))
    z <- .pnd_stat_display(logs$logs)
    # Test the scaled matrix itself. The multiplier can exceed DBL_MAX
    # even when every entry of the returned matrix is representable.
    dispersion <- .pnd_rescale(model$Omega, z[1L])
    if (is.null(dispersion) || exp(z[1L]) <= 1)
        return(unresolved("The positive dispersion factor or matrix loses resolution in binary64."))
    result$C_eta <- dispersion
    if (!full) {
        result$reason <- "The full fractional tuple requires a > 2 * eta."
        return(result)
    }
    kurt <- logs$kurt
    tail <- exp(z[3L])
    # Rounding the log ratio to a subnormal value before expm1 and
    # multiplication by three can turn 1.95 minimum units into 3.
    # Never claim a resolved display in that regime.
    if (is.finite(kurt) && z[2L] >= .Machine$double.xmin)
        result$kappa_eta <- kurt
    if (is.finite(z[3L]) && (z[3L] < 0 || link == 0L)) result$log_D_eta <- z[3L]
    if (is.finite(tail) && tail >= .Machine$double.xmin && (tail < 1 || link == 0L)) result$D_eta <- tail
    if (is.na(result$kappa_eta) || is.na(result$D_eta))
        return(unresolved("Kurtosis or tail intensity loses resolution in binary64."))
    result
}
