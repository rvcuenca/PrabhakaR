# Embedded rule E, based on PNrecover 0.2.0.9002.
# Robust nuisance estimates for a Gaussian precision mixture.
# The working t scale is deliberately excluded from the PN parameter estimates.
.pn_geom_data <- function(X) {
    if (is.data.frame(X)) {
        if (!all(vapply(X, function(v) is.numeric(v) && !is.object(v) &&
                       is.null(dim(v)) && length(v)==nrow(X), logical(1)))) stop("Expected numeric columns.")
        X <- as.matrix(X)
    }
    if (!typeof(X) %in% c("integer","double") || is.object(X) || !length(X) || any(!is.finite(X)))
        stop("Expected finite numeric observations.")
    if (is.null(dim(X))) X <- matrix(X, ncol = 1L)
    if (!is.matrix(X)) stop("Expected rows of observations.")
    storage.mode(X) <- "double"
    unname(X)
}

# Return log(||(X-mu) chol(V)^(-1)||^2 / 2), using row scaling.
.pn_logradius <- function(X, mu, V) {
    X <- .pn_geom_data(X)
    d <- ncol(X)
    if (!is.numeric(mu) || length(mu) != d || any(!is.finite(mu)) ||
        !is.matrix(V) || !is.numeric(V) || !all(dim(V) == d) ||
        any(!is.finite(V)) || !isSymmetric(unname(V)))
        stop("Location or scatter is incompatible with X.")
    A <- t(chol(unname(V)))
    D <- t(X) - as.numeric(mu)
    if (any(!is.finite(D))) stop("Centered observations overflowed.")
    b <- abs(D[1L, ])
    if (d > 1L) for (j in 2:d) b <- pmax(b, abs(D[j, ]))
    if (any(b == 0)) stop("A zero radius precludes the log-radius transform.")
    v <- forwardsolve(A, t(t(D) / b))
    y <- 2 * log(b) + log(colSums(v * v)) - log(2)
    if (any(!is.finite(y))) stop("Unresolved squared radius.")
    y
}

.pn_geometry <- function(X, df = 3, maxit = 2048L, tol = 1e-8) {
    X <- .pn_geom_data(X)
    n <- nrow(X)
    d <- ncol(X)
    if (n <= d + 1L) stop("Geometry requires at least d + 2 observations.")
    scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
    if (!scalar(df) || df < 1 || df > 1e6 || !scalar(maxit) || maxit < 1 ||
        maxit != floor(maxit) || maxit > 1e6 || !scalar(tol) || tol <= 0 || tol >= 1)
        stop("Invalid working degrees of freedom, iteration limit or tolerance.")

    # Robust preconditioning only. Recompute the final residuals on the
    # represented input scale, where very large translations may lose bits.
    mid <- apply(X, 2L, stats::median)
    D <- t(X) - mid
    if (any(!is.finite(D))) stop("Centering overflowed.")
    h <- apply(abs(D), 1L, stats::median)
    h[h == 0] <- apply(abs(D), 1L, max)[h == 0]
    if (any(h == 0)) stop("A constant coordinate has no positive scale.")
    Z <- D / h
    if (any(!is.finite(Z))) stop("Standardized observations overflowed.")
    # Bounded row scaling leaves exact rank unchanged.
    b <- pmax(1, abs(Z[1L, ]))
    if (d > 1L) for (j in 2:d) b <- pmax(b, abs(Z[j, ]))
    if (qr(cbind(1, t(Z)) / b, tol = 1e-12)$rank < d + 1L)
        stop("Insufficient numerical affine rank.")

    mu <- numeric(d)
    B <- diag(d)
    for (i in seq_len(maxit)) {
        L <- t(chol(B))
        Y <- Z - mu
        # Avoid forming an extreme residual's squared norm or tiny weight.
        if (max(abs(Y)) < 1e125 && min(diag(L)) > 1e-15) {
            U <- forwardsolve(L, Y)
            sw <- 1 / sqrt(df + colSums(U * U))
        } else {
            b <- pmax(1, abs(Y[1L, ]))
            if (d > 1L) for (j in 2:d) b <- pmax(b, abs(Y[j, ]))
            U <- forwardsolve(L, t(t(Y) / b))
            sw <- (1 / b) / sqrt(df / b / b + colSums(U * U))
        }
        if (any(!is.finite(sw)) || any(sw <= 0))
            stop("Working weights exceed representable range.")
        sw <- sw / max(sw)
        sw <- sw / sqrt(sum(sw * sw))
        W <- t(Y) * sw
        dm <- colSums(W * sw)
        J <- crossprod(W - tcrossprod(sw, dm))
        if (any(!is.finite(J)) || rcond(J) < 1e-12)
            stop("Working scatter is numerically singular.")
        R <- forwardsolve(L, t(forwardsolve(L, J)))
        change <- max(sqrt(sum(forwardsolve(L,dm)^2)),
                      sqrt(sum((R - diag(d))^2) / d))
        if (!is.finite(change)) stop("Nonfinite geometry residual.")
        # When converged the retained point is the one with tested residual.
        if (change <= tol || i == maxit) break
        mu <- mu + dm
        B <- J
    }
    loc <- mid + h * mu
    kh <- log(h) - mean(log(h))
    V <- if (d == 1L) matrix(1,1,1) else
        B * exp(outer(kh, kh, "+") - 2 * mean(log(diag(L))))
    y <- .pn_logradius(X, loc, V)
    list(mu = loc, V = V, y = y,
         log_scale = stats::median(y) - log(stats::qchisq(.5,d)/2),
         iterations = i, converged = change <= tol, change = change,
         df = df, working_log_scale = 2 * (mean(log(diag(L))) + mean(log(h))))
}
