# Embedded rule E, based on PNrecover 0.2.0.9002.
# Rule E uses the same admission check in the pilot and its public report.
.pn_eligible <- function(n, d, family) {
    d <= 8L && n >= max(40L, 8*d) && n <= min(1080L, 400L+110L*d) &&
        family != "gaussian"
}

.pn_solve <- function(X, family) {
    d <- ncol(X)
    n <- nrow(X)
    g <- .pn_geometry(X)
    if (!g$converged) stop("Working geometry did not converge.")
    if (family %in% c("student","auto")) {
        alt <- .pn_tail_pilot(X,family)
        if (!is.null(alt)) return(alt)
    }
    calibrated <- .pn_eligible(n, d, family)
    p <- if (calibrated) .pn_decision(g,d,family) else NULL
    if (is.null(p)) {
        p <- .pn_mellin(g$y,d,family,.pn_extreme(X))
        p$diagnostic$rule <- "mellin"
        if (isTRUE(p$diagnostic$convergence!=0)) stop("Incomplete decision optimization.")
    }
    p$mu <- g$mu
    p$V <- g$V
    p$Omega <- exp(p$s)*g$V
    if (any(!is.finite(p$Omega))||any(diag(p$Omega)<=0)) stop("Unrepresentable pilot scatter.")
    invisible(chol(p$Omega))
    p <- .pn_expand(X,p,family)
    z <- .pn_lecam(X,p,shape_ridge=max(4,1e-5*n))
    z$abc <- .pn_as_abc(z$family,z$xi)
    z$pilot <- p[c("family","xi","abc","mu","Omega","s")]
    z$diagnostic <- p$diagnostic
    z$diagnostic$geometry_steps <- g$iterations
    z$diagnostic$geometry_change <- g$change
    z$diagnostic$family_input <- family
    z$diagnostic$identification <- if(family=="auto")"unconfirmed" else "specified"
    z$diagnostic$shape_limited <- length(z$scoring$profile_eigen)>0 &&
        min(z$scoring$profile_eigen)*n < z$scoring$shape_ridge
    z$diagnostic$dimension_caution <- n<4*d
    z$method <- z$diagnostic$rule
    z$n <- n
    z$d <- d
    z
}

# Reconstruct only the requested physical units. Refuse collapsed precision.
.pn_restore <- function(z,center,unit) {
    out <- (z$Omega*unit)*rep(unit,each=length(unit))
    out <- out/2+t(out)/2
    z$mu <- unname(center+z$mu*unit)
    z$s <- z$s+2*mean(log(unit))
    if (any(!is.finite(c(z$mu,z$s,out))) || any(diag(out)<.Machine$double.xmin))
        stop("Unrepresentable physical scatter. Rescale the columns.")
    if (abs(2*mean(log(diag(chol(out))))-z$s)>1e-6)
        stop("Loss of precision while restoring scatter. Rescale the columns.")
    z$Omega <- out
    z
}

# Point estimation only. The public caller validates x and family.
.pn_fit <- function(x, family) {
    X <- .pn_geom_data(x)
    n <- nrow(X)
    d <- ncol(X)
    if (d>64L||n<max(12L,d+2L)) stop("Require d <= 64 and n >= max(12, d + 2).")
    center <- apply(X,2L,median)
    Y <- sweep(X,2L,center)
    if (!all(is.finite(Y))) stop("Centering overflowed. Rescale the data.")
    unit <- apply(abs(Y),2L,median)
    for (j in which(unit==0)) unit[j] <- max(abs(Y[,j]))
    if (any(unit<=0)) stop("A constant column has no positive scale.")
    if (any(abs(center)/unit>1e12)) warning("Large offsets may have erased significant digits.")
    Z <- sweep(Y,2L,unit,"/")
    if (!all(is.finite(Z))) stop("Data exceed the representable standardized range.")
    f <- .pn_solve(Z,family)
    # A single remote point can be missed by the central quartile ratio.
    # This independent warning never selects or replaces a pilot.
    f$tail_extreme <- family %in% c("student","auto") && max(abs(Z))>=2^16
    f <- .pn_restore(f,center,unit)
    if (!is.null(f$pilot)) f$pilot <- .pn_restore(f$pilot,center,unit)
    # Auxiliary log scales in the public object are in the original units.
    shift <- 2*mean(log(unit))
    f$h <- f$h+shift
    f$V <- NULL
    if (!is.null(f$diagnostic$expansion$phase_scale))
        f$diagnostic$expansion$phase_scale <- f$diagnostic$expansion$phase_scale+shift
    if (!is.null(f$diagnostic$expansion$gaussian_profile_scale))
        f$diagnostic$expansion$gaussian_profile_scale <-
            f$diagnostic$expansion$gaussian_profile_scale+shift
    f$diagnostic$candidates <- NULL
    if (f$diagnostic$dimension_caution)
        warning("Few observations relative to dimension. Fitted radii may hide tail variation.")
    f
}
