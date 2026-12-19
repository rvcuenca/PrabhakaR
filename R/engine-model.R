# Inputs are exact shape coordinates and represented binary64 geometry.
# Rounding of derived views must never feed back into the authoritative law.
.pnd_log_m <- function(family, xi) {
    if (family == "gaussian") return(0)
    v <- lapply(as.list(xi), .fg_gmp_q)
    a <- v$a
    factor <- if (family == "ordinary") {
        list(kind="gamma_ratio", a=a, b=v$b, alpha=v$alpha)
    } else list(kind="rational", value=switch(family, student=a,
        linked=a*(1L+v$c), beta=a/(a+v$delta)))
    # The difference of the two log-gamma terms can lose all binary64 digits.
    for (bits in c(160L,320L,640L,1280L,2560L,5120L,10240L,20480L)) {
        lo <- .fg_log_scale(factor, FALSE, bits)
        hi <- .fg_log_scale(factor, TRUE, bits)
        if (hi >= lo && hi-lo <= gmp::as.bigq(2L)^(-80L))
            return(as.numeric(Rmpfr::mpfr((lo+hi)/2L, 128L)))
    }
    pcm_abort("RESOURCE_EXHAUSTED", "precision mean unresolved")
}

.pnd_tag <- function(W, convention) {
    if (!is.null(W)) attr(W, "pnd_scatter") <- convention
    W
}

.pnd_replay_guard <- function(scatter, normalized, beta=NULL, gamma=NULL) {
    label <- attr(scatter, "pnd_scatter", exact=TRUE)
    if (!is.null(label) && !identical(label, if (normalized) "omega" else "raw"))
        pcm_abort("INVALID_INPUT", "scatter convention mismatch; use an intact model from coef(fit)")
    if (!normalized && (isTRUE(attr(beta,"pnd_loss")) || isTRUE(attr(gamma,"pnd_loss"))))
        pcm_abort("INVALID_INPUT", "rounded triple changed a shape boundary; use an intact model from coef(fit)")
    invisible(NULL)
}

# Validate the represented matrix and obtain the exact determinant
# in one LDL factorization. The native routine rejects nonpositive
# pivots, nonfinite entries and any asymmetry before returning a ratio.
.pnd_spd_det <- function(x) {
    if (!is.matrix(x) || !pcm_plain_numeric(x) || nrow(x)!=ncol(x) ||
        nrow(x)<1L || nrow(x)>64L) return(NULL)
    q <- native_prepare(numeric(nrow(x)),x,FALSE,"determinant",NULL)
    if (is.null(q)) return(NULL)
    gmp::as.bigq(q)
}

# A rounded display is optional. A representable normalized scatter
# may not admit a representable unit-determinant or raw display.
.pnd_display <- function(W, z, detW=NULL, other=NULL) {
    ans <- W
    use <- W != 0
    mult <- exp(z)
    ans[use] <- if (is.finite(mult) && mult >= .Machine$double.xmin)
        W[use]*mult else sign(W[use])*exp(log(abs(W[use]))+z)
    if (any(!is.finite(ans)) || any(ans[use] == 0)) return(NULL)
    # The only reusable factors belong to exactly matching entries
    # in this same call. No global state or tolerance-based matching.
    if (!is.null(other) && identical(other$matrix,ans)) return(other)
    det <- if (!is.null(detW) && all(ans == W)) detW else .pnd_spd_det(ans)
    if (is.null(det)) return(NULL)
    list(matrix=ans, determinant=det)
}

.pnd_rescale <- function(W, z) .pnd_display(W,z)$matrix

pnd_model <- function(shape = NULL, family = NULL, location = NULL,
                      scatter = NULL, dimension = NULL) {
    spec <- pnd_shape_info(shape, family)
    .pnd_replay_guard(scatter, TRUE)
    if (!is.null(scatter) && is.null(dim(scatter)) && length(scatter)==1L &&
        pcm_plain_numeric(scatter)) scatter <- matrix(scatter)
    d <- if (!is.null(dimension)) dimension else if (!is.null(location)) length(location) else
         if (is.matrix(scatter)) nrow(scatter) else 1L
    if (!pcm_plain_numeric(d) || !is.null(dim(d)) || length(d)!=1L ||
        !is.finite(d) || d!=floor(d) || d<1 || d>64)
        pcm_abort("INVALID_INPUT","model dimension must be an integer from 1 through 64")
    d <- as.integer(d)
    if (is.null(location)) location <- numeric(d)
    if (is.null(scatter)) scatter <- diag(d)
    if (pcm_plain_numeric(scatter)) attr(scatter,"pnd_scatter") <- NULL
    if (!pcm_plain_numeric(location) || !is.null(dim(location)) || length(location)!=d ||
        any(!is.finite(location)) || !identical(dim(scatter),c(d,d)) ||
        is.null(detq <- .pnd_spd_det(scatter)))
        pcm_abort("INVALID_INPUT","expected finite location and matching symmetric positive definite Omega")
    log_m <- .pnd_log_m(spec$family, spec$xi)
    s <- as.numeric(log(Rmpfr::mpfr(detq, 160L)) / d)
    # The determinant refers to the rounded display, when available.
    # Never use a rounded auxiliary matrix to accept or reject Omega.
    normalized <- .pnd_display(scatter, -s, detq)
    V <- normalized$matrix
    detV <- if (is.null(normalized)) NA_character_ else
        as.character(normalized$determinant)
    raw <- .pnd_display(scatter, log_m, detq, normalized)$matrix
    src <- list(shape=shape, family=family)
    # Never reconstruct the represented gap by subtracting rounded beta and alpha*gamma.
    orig <- switch(spec$family, gaussian=c(alpha="1",beta="1",gamma="1"),
        ordinary=, beta={
            p <- gmp::as.bigq(d,2L)
            a <- gmp::as.bigq(spec$abc[["a"]])
            b <- gmp::as.bigq(spec$abc[["b"]])
            alpha <- b*gmp::as.bigq(spec$abc[["c"]])
            c(alpha=as.character(alpha),beta=as.character(b+alpha*p),gamma=as.character(a+p))
        }, NULL)
    lossless <- if (is.null(orig)) NA else {
        z <- gmp::as.bigq(unname(orig))
        dbl <- suppressWarnings(as.numeric(Rmpfr::mpfr(z, 160L)))
        all(is.finite(dbl)) && all(gmp::as.bigq(dbl)==z)
    }
    structure(c(spec, list(d=d, mu=location, Omega=scatter, V=V, s=s,
        V_determinant_exact=detV,
        h=s+log_m, log_m=log_m, Sigma_raw=.pnd_tag(raw,"raw"),
        raw_available=!is.null(raw), original=orig, original_binary64_exact=lossless, input=src)), class="pnd_model")
}

.pnd_check_model <- function(model) {
    if (!inherits(model,"pnd_model") || !is.list(model) ||
        !identical(names(model$input),c("shape","family")))
        pcm_abort("INVALID_INPUT","supply a pnd_model")
    current <- pnd_model(model$input$shape, model$input$family,
                         model$mu, model$Omega, model$d)
    if (!identical(current, model))
        pcm_abort("INVALID_INPUT","inconsistent model fields; reconstruct the model")
    invisible(model)
}
