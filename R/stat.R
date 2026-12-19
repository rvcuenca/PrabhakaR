# Shared order for the inverse map and model summaries. Preserve both
# forms so neither a large nor a tiny tail index loses its scale.
.adaptive_eta <- function(nu) if (nu >= 16) 1/(1+16/nu) else nu/(nu+16)
.fractional_bits <- c(192L,384L,768L,1536L,3072L,4096L)

# Statistical coordinates for the represented PN law.
# Based on the 4.1.4 (z, alpha^2) inverse. FLINT supplies the gamma
# differences. The roots and rescaling remain numerical approximations.
# Only Student and resolved ordinary interior inputs are accepted here.
.pn_stat_resolve <- function(mu, C_eta, nu, kappa_eta, D_eta, eta = NULL) {
    invalid <- function(reason) .bad(reason,"STAT_INPUT")
    unresolved <- function(reason) .bad(paste0(reason,
        " Use active family coordinates and Omega."),"STAT_UNRESOLVED")
    scalar <- function(x, name) {
        if (!.finite_scalar(x) || x <= 0)
            invalid(paste(name, "must be a finite positive numeric scalar."))
        as.double(x)
    }
    nu <- scalar(nu, "nu")
    kappa_eta <- scalar(kappa_eta, "kappa_eta")
    D_eta <- scalar(D_eta, "D_eta")
    if (D_eta > 1) invalid("D_eta must be at most one.")
    adaptive <- is.null(eta)
    if (adaptive) eta <- .adaptive_eta(nu)
    if (adaptive && eta == 0) unresolved("Adaptive eta underflow.")
    eta <- scalar(eta, "eta")
    a <- nu / 2
    if (2 * a != nu) unresolved("nu / 2 is not exactly representable.")
    if (a <= 2 * eta) invalid("The full fractional tuple requires nu > 4 eta.")

    if (!.num(mu) || !is.null(dim(mu)) || !length(mu) ||
        length(mu) > 64L || any(!is.finite(mu)))
        invalid("Supply a finite location vector of length 1 to 64.")
    if (!is.null(attr(C_eta, "pnd_scatter", exact = TRUE)))
        invalid("A tagged scatter matrix cannot be supplied as C_eta.")
    if (.num(C_eta) && is.null(dim(C_eta)) && length(C_eta) == 1L)
        C_eta <- matrix(C_eta)
    d <- length(mu)
    if (!.num(C_eta) || !is.matrix(C_eta) ||
        !identical(dim(C_eta), c(d, d)) || any(!is.finite(C_eta)) ||
        any(C_eta != t(C_eta))) invalid("Incompatible or asymmetric C_eta.")
    # Also insist on exact SPD of the input itself. A rounded rescaling can
    # otherwise turn an indefinite matrix into a positive definite one.
    invisible(pnd_model(location = mu, scatter = C_eta,
                                   family = "gaussian"))
    R <- tryCatch(chol(C_eta), error = function(e)
        unresolved("Cannot check the relative geometry error."))

    arb <- flint::arb
    old <- options(flint.prec = 192L)
    on.exit(options(old), add = TRUE)
    # Bracket and root decisions below use binary64 midpoints with a
    # conservative precision screen. No interval claim for the inverse.
    mid <- function(x) {
        value <- as.numeric(flint::arf(flint::Mid(x), prec = 53L, rnd = "N"))
        radius <- as.numeric(flint::Rad(x))
        if (!all(is.finite(c(value, radius))) ||
            any(radius > 1e-20 * pmax(abs(value), 1e-20)))
            unresolved("Working precision could not separate the coordinates.")
        value
    }
    aq <- arb(a)
    eq <- arb(eta)
    target_I <- mid(-log(arb(D_eta)))
    margin <- NA_real_
    if (D_eta == 1) {
        # D_eta = 1 forces the exact Student deficit J = 0. Check the
        # requested kurtosis independently of the forward MPFR endpoints.
        # Small eta may cancel most of a 192-bit log-gamma difference.
        target_J <- 0
        separated <- FALSE
        for (bits in .fractional_bits) {
            options(flint.prec = bits)
            A <- lgamma(aq - 2 * eq) + lgamma(aq) - 2 * lgamma(aq - eq)
            if (!isTRUE(A > 0)) next
            kurt <- 3 * expm1(A)
            theory <- suppressWarnings(as.numeric(flint::arf(
                flint::Mid(kurt), prec = 53L, rnd = "N")))
            if (!is.finite(theory) || theory < .Machine$double.xmin) next
            # Strict separation from both binary64 rounding boundaries.
            power <- floor(log2(theory))
            if (theory < 2^power) power <- power - 1L
            if (theory >= 2^(power + 1L)) power <- power + 1L
            half_up <- arb(2^power) * 2^(-53)
            half_down <- if (power > -1022L && theory == 2^power) half_up / 2 else half_up
            separated <- isTRUE(kurt > arb(theory) - half_down) &&
                         isTRUE(kurt < arb(theory) + half_up)
            if (separated) break
        }
        if (!separated) unresolved("Student kurtosis rounding is ambiguous.")
        options(flint.prec = 192L)
        if (kappa_eta != theory) {
            if (abs(kappa_eta / theory - 1) <= 1e-12)
                unresolved("Kurtosis differs from the rounded Student value.")
            invalid("D_eta = 1 requires the Student value of kappa_eta.")
        }
        family <- "student"
        shape <- c(a = a)
    } else {
        A <- lgamma(aq - 2 * eq) + lgamma(aq) - 2 * lgamma(aq - eq)
        target_J <- mid(A - log(1 + arb(kappa_eta) / 3))
        if (target_J <= 0 || target_I <= 0)
            invalid("Non-Student shape deficits must both be positive.")
        # For k = a + gap, log H(t) = log((k-t)/k)
        # + lgamma(1+alpha*k) - lgamma(1+alpha*(k-t)).
        # Form the gap separately even for t = a.
        shifted <- c(aq - eq, aq - 2 * eq, arb(0))
        at <- function(z, alpha) {
            gap <- aq * exp(arb(z))
            k <- aq + gap
            kt <- gap + shifted
            h <- log(kt / k)
            if (alpha > 0) {
                al <- arb(alpha)
                h <- h + lgamma(1 + al * k) - lgamma(1 + al * kt)
            }
            mid(c(2 * h[1L] - h[2L], (aq / eq) * h[1L] - h[3L]))
        }
        root <- function(f, lo, hi) {
            tryCatch(stats::uniroot(f, c(lo, hi), tol = 2e-13,
                maxiter = 150L, check.conv = TRUE)$root,
                error = function(e) unresolved("Could not resolve the inverse root."))
        }
        profile <- function(w) {
            alpha <- sqrt(w)
            f <- function(z) at(z, alpha)[2L] - target_I
            lo <- -1
            hi <- 1
            while (lo > -600 && f(lo) < 0) lo <- max(-600, 2 * lo)
            while (hi < 300 && f(hi) > 0) hi <- min(300, 2 * hi)
            z <- root(f, lo, hi)
            ji <- at(z, alpha)
            if (abs(ji[2L] - target_I) > 5e-10 * max(target_I, 1e-10))
                unresolved("The log-intensity root missed its target.")
            c(z, ji[1L])
        }
        lower <- profile(0)[2L]
        upper <- profile(1)[2L]
        # A rounded display of a boundary is not authority to select
        # its family. Add an absolute guard near the Student corner.
        guard <- max(64 * .Machine$double.eps * max(1, abs(mid(A))),
                     5e-11 * max(target_J, lower, upper))
        margin <- min(target_J - lower, upper - target_J)
        if (upper - lower <= 100 * guard)
            unresolved("The attainable region is too narrow.")
        if (margin < -guard) invalid("Outside the attainable statistical region.")
        if (margin <= guard)
            unresolved("Boundary or ambiguous statistical shape. No snapping.")
        w <- root(function(x) profile(x)[2L] - target_J, 0, 1)
        alpha <- sqrt(w)
        if (alpha <= 0 || alpha >= 1)
            unresolved("The interior root rounded to an endpoint.")
        z <- profile(w)[1L]
        delta <- mid(arb(alpha) * aq * exp(arb(z)))
        if (delta <= 0) unresolved("The native cancellation gap underflowed.")
        family <- "ordinary"
        shape <- c(a = a, alpha = alpha, delta = delta)
    }

    # Independently recompute summaries from the *actual* stored native shape.
    unit <- pnd_model(shape = shape, family = family)
    unit_stat <- .pnd_statistical_resolved(unit, eta = eta)
    if (unit_stat$status != "complete" || !is.finite(unit_stat$C_eta[1L]))
        unresolved("Cannot recover the scatter multiplier.")
    Omega <- C_eta / unit_stat$C_eta[1L]
    if (!all(is.finite(Omega)) || any(C_eta != 0 & Omega == 0))
        unresolved("Mean-one scatter overflows or underflows.")
    # Test before the backward multiplication rounds a second time.
    # Subnormal C_eta values can give a zero round-trip residual even
    # when Omega differs appreciably from the intended rescaling.
    nz <- C_eta != 0
    error_scale <- max(abs((Omega[nz] / C_eta[nz]) * unit_stat$C_eta[1L] - 1))
    if (!is.finite(error_scale) || error_scale > 1e-10)
        unresolved("Relative precision lost in scatter rescaling.")
    out <- pnd_model(shape = shape, family = family,
                                  location = mu, scatter = Omega)
    st <- .pnd_statistical_resolved(out, eta = eta)
    if (st$status != "complete" || !identical(out$family, family) ||
        st$nu != nu || st$eta != eta)
        unresolved("Converted model or output order could not be replayed.")
    residual <- c(J = log1p(kappa_eta / 3) - log1p(st$kappa_eta / 3),
                  I = -st$log_D_eta - target_I)
    relative <- c(kappa_eta = abs(st$kappa_eta / kappa_eta - 1),
                  D_eta = abs(st$D_eta / D_eta - 1))
    whitened <- backsolve(R, t(backsolve(R, st$C_eta, transpose = TRUE)),
                          transpose = TRUE)
    native_white <- backsolve(R, t(backsolve(R, Omega, transpose = TRUE)),
                              transpose = TRUE)
    floating_screen <- max(norm(whitened - diag(d), type = "F"),
                       norm(native_white * unit_stat$C_eta[1L] - diag(d),
                            type = "F"))
    if (!is.finite(floating_screen) || floating_screen > 1e-10)
        unresolved("The represented law failed the statistical residual checks.")
    # A tiny Cholesky pivot can lose the residual in an almost null
    # direction. For symmetric R and positive definite C, the squared
    # whitened Frobenius norm is tr((C^{-1} R)^2). Compute this on the
    # represented rationals and compare *before* any binary64 display.
    exact_geometry <- function() {
        Q <- flint::fmpq
        C <- Q(unname(C_eta))
        U <- Q(unname(Omega)) * Q(unit_stat$C_eta[1L])
        V <- Q(unname(st$C_eta))
        scale <- max(abs(U[nz] / C[nz] - 1L))
        if (!isTRUE(scale <= Q("1/10000000000")))
            stop("Exact entrywise rescaling residual exceeds the limit.")
        q <- max(.geometry_squared(C,U), .geometry_squared(C,V))
        # Display only after the exact decisions. Square root precedes
        # double conversion, including for very small positive residuals.
        c(as.numeric(scale),as.numeric(flint::Mid(sqrt(flint::arb(q)))))
    }
    checked <- tryCatch(exact_geometry(),
        error=function(e) unresolved(paste("Statistical geometry.",conditionMessage(e))))
    discrepancy <- checked[2L]
    error_scale <- checked[1L]
    if (!all(is.finite(c(residual, relative, discrepancy, error_scale))) ||
        any(abs(residual) > 1e-12 + 1e-10 * abs(c(target_J, target_I))) ||
        any(relative > 1e-10) || discrepancy > 1e-10)
        unresolved("The represented law failed the statistical residual checks.")
    list(model = out, conversion = list(
        status = "numerical", certified = FALSE,
        scope = "Density error bounds apply to the represented native law only.",
        family = family, eta = eta, adaptive = adaptive,
        snapped = FALSE, image_margin_J = margin, residual = residual,
        relative_error = relative, scale_error = error_scale,
        whitened_error = discrepancy, floating_screen = floating_screen,
        geometry_check = "exact rational residuals for represented matrices"
    ))
}

# C must be symmetric positive definite. Both matrices are exact rationals.
# The trace of (C^{-1}E)^2 is the squared whitened Frobenius residual.
.geometry_squared <- function(C, V) {
    E <- V - C
    if (!isTRUE(all(E == t(E)))) stop("Nonsymmetric geometry residual.")
    if (isTRUE(all(E == 0L))) return(flint::fmpq(0L))
    D <- solve(C,E)
    if (!isTRUE(all(C %*% D == E))) stop("Failed exact geometry residual solve.")
    q <- sum(D * t(D))
    if (!isTRUE(q >= 0L) || !isTRUE(q <= flint::fmpq("1/100000000000000000000")))
        stop("Exact whitened geometry residual exceeds the limit.")
    q
}
