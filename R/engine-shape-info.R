# One exact conversion for the public shape summary and the row-NLL route.
.pnd_shape_info <- function(law, unified_only=FALSE) {
    Q <- gmp::as.bigq
    rho <- u <- v <- Q(0L)
    shape <- character()
    a <- NULL
    family <- law$family
    if (family != "gaussian") {
        a <- Q(law$a)
        rho <- 1L / a
        shape <- c(a = law$a)
        if (family == "linked") {
            v <- Q(law$weight) / a
            shape <- c(shape, k = as.character(1L / v))
        } else if (family %in% c("beta", "ordinary")) {
            alpha <- Q(law$alpha)
            w <- alpha / Q(law$b)
            u <- alpha * w
            v <- (1L - alpha) * w
            if (family == "ordinary") shape <- c(alpha = law$alpha, shape)
            shape <- c(shape, delta = law$delta)
        }
    }
    unified <- c(rho = as.character(rho), u = as.character(u), v = as.character(v))
    if (unified_only) return(unified)
    xi <- switch(family,
        ordinary = c(a = law$a, b = law$b, alpha = law$alpha),
        linked = c(a = law$a, c = as.character(v)),
        shape)
    abc <- switch(family,
        gaussian = c(a="1", b="1", c="1"),
        student = c(a=law$a, b="0", c="0"),
        linked = c(a=law$a, b="0", c=as.character(v)),
        c(a=law$a, b=law$b, c=as.character(u+v)))
    # All inequalities concern canonical a, after exact alias reduction.
    list(family = family, shape = shape, xi = xi, abc = abc,
         unified = unified,
         radial_moment_upper = if (is.null(a)) "Inf" else as.character(2L * a),
         mean_exists = is.null(a) || 2L * a > 1L,
         covariance_exists = is.null(a) || a > 1L,
         scatter_convention = "mean-one precision")
}

pnd_shape_info <- function(shape = NULL, family = NULL) {
    .pnd_shape_info(.pnd_unified_shape(shape, family))
}

.pnd_row_log <- function(points, location, scatter, law, tol, diagnostics, control,
                         recover = FALSE) {
    if (!is.null(control))
        pcm_abort("INVALID_INPUT", "row_nll does not accept portable density controls")
    d <- ncol(points)
    if (!nrow(points) || nrow(points) > 1000000L || d > 64L || any(!is.finite(points)))
        pcm_abort("INVALID_INPUT", "row_nll requires 1 to 1000000 finite rows and 1 to 64 columns")
    if (is.null(location)) location <- numeric(d)
    if (is.null(scatter)) scatter <- diag(d)
    if (d == 1L && is.null(dim(scatter)) && length(scatter) == 1L) scatter <- matrix(scatter)
    if (!pcm_plain_numeric(location) || !pcm_plain_numeric(scatter))
        pcm_abort("INVALID_INPUT", "location and scatter must be numeric")
    theta <- .pnd_shape_info(law)$unified
    value <- error <- numeric(nrow(points))
    reasons <- NULL
    options <- .nj_options(0L, "double", tol, 1024L, 4096L)
    for (i in seq_len(nrow(points))) {
        out <- .nj_joint(points[i, , drop = FALSE], theta, location,
            scatter, NULL, "intrinsic", NULL, options, FALSE, NULL, 1L,
            internal = TRUE)
        if (identical(out$status, "CERTIFIED_POINT")) {
            value[i] <- -out$value$nll
            error[i] <- out$abs_error$nll
        } else {
            if (!recover) pcm_abort(out$status, out$reason, i, out)
            alt <- .pnd_recover_log(out, "row_nll", i, points, location, scatter, law, tol)
            value[i] <- alt$value
            error[i] <- alt$abs_error
            if (diagnostics) {
                if (is.null(reasons)) reasons <- character(nrow(points))
                reasons[i] <- alt$recovered
            }
        }
    }
    labels <- rownames(points)
    names(value) <- labels
    result <- if (diagnostics) evaluation_table(value, error, labels) else value
    attr(result, "method") <- "row_nll"
    if (!is.null(reasons)) {
        at <- which(nzchar(reasons))
        result <- .pnd_log_receipt(result, "row_nll", at, reasons[at])
    }
    result
}
