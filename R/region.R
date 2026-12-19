# Attainable fractional shapes, in kappa units. A point on an active face
# is distinguished from a rounded tuple that could have come from it.
.region_num <- function(x) {
    suppressWarnings(as.numeric(flint::arf(flint::Mid(x),prec=53L,rnd="N")))
}

# At eta=1 let v=1/(k-1). The two kurtoses determine v^2 (linked)
# and v (beta). Only an exact rational identity counts as equality.
.region_identity <- function(a,e,kappa,D) {
    Q <- flint::fmpq
    if (!isTRUE(e==1L && a>=3L && a<=256L)) return(NULL)
    n <- as.integer(as.numeric(a))
    if (!isTRUE(a==n)) return(NULL)
    s <- 1L-(a-2L)/(a-1L)*(1L+Q(kappa)/3L)
    if (!isTRUE(s>0L && s*(n-1L)<1L)) return(NULL)
    if (isTRUE(prod(1L-Q(seq_len(n-1L))*s)==Q(D))) return("beta")
    v <- tryCatch(sqrt(s),error=function(e) NULL)
    if (!is.null(v) && isTRUE(v*v==s && v*(n-1L)<1L &&
          (1L-(n-1L)*v)*(1L+v)^(n-1L)==Q(D))) return("linked")
    NULL
}

# For each fixed I=-log(D), solve in z=log((k-a)/a), k>a.
# The knot at a must use the gap directly even when k-a cancels.
# A root finder supplies only a candidate. Its residual controls error
# because 0 < dJ/dI <= eta/(a-eta) on each endpoint profile.
.region_profile <- function(beta,a,e,A,I,goal,display,extended) {
    B <- flint::arb
    mid <- .region_num
    k0 <- c(a-e,a-2L*e,B(0))
    r <- a/e
    profile <- function(z) {
        gap <- a*exp(B(z))
        k <- a+gap
        h <- if (beta) lgamma(k)-lgamma(gap+k0) else log((gap+k0)/k)
        c(r*h[1L]-h[3L]-I,2L*h[1L]-h[2L])
    }
    f <- function(z) mid(profile(z)[1L])
    lo <- -1
    hi <- 1
    while (lo > -2048 && f(lo)<0) lo <- 2*lo
    while (hi < 2048 && f(hi)>0) hi <- 2*hi
    root <- stats::uniroot(f,c(lo,hi),tol=.Machine$double.eps,
                           check.conv=TRUE,maxiter=150L)$root
    # A binary64 approximation to z may miss the beta endpoint by
    # many orders of magnitude when D is small. Refine the candidate in
    # Arb. The following residual test is independent of convergence.
    z <- B(root)
    v <- profile(z)
    for (i in seq_len(7L)) {
        if (isTRUE(abs(v[1L])*e/(a-e)<goal*abs(A-v[2L]))) break
        gap <- a*exp(z)
        k <- a+gap
        deriv <- if (beta) gap*((r-1L)*digamma(k)-r*digamma(gap+k0[1L])+
                                 digamma(gap)) else -a*(a-e)/(k*(gap+k0[1L]))
        if (!isTRUE(deriv<0L)) break
        proposal <- B(flint::Mid(z-v[1L]/deriv))
        if (!isTRUE(abs(proposal-z)<1L)) break
        z <- proposal
        v <- profile(z)
    }
    dy <- e/(a-e)*abs(v[1L])
    y <- A-v[2L]
    # Direct interval comparisons with these balls do not depend on the
    # decimal formatting of a reported coordinate or the root.
    # The scalar extension retains powers of two as signed integers.
    # A log endpoint below 2^30 keeps its base-two exponent in range.
    limit <- if (extended) 2^30 else 710L
    if (!isTRUE(y+dy<limit)) stop("Endpoint exceeds the numerical range.")
    low <- 3L*expm1(y-dy)
    high <- 3L*expm1(y+dy)
    if (extended && isTRUE(low>B(.Machine$double.xmax)))
        return(list(value=NA_real_,radius=NA_real_,z=mid(z),residual=mid(v[1L]),
                    low=low,high=high,small=FALSE))
    value <- mid(3L*expm1(y))
    if (!is.finite(value) || value<0 || (value==0 &&
        (display || !isTRUE(high<B(2^-1074)/2L)))) stop("Unrepresentable endpoint.")
    # Include rounding of the exported profile in the comparison radius.
    radius <- max(abs(mid(low)-value),abs(mid(high)-value),
                  as.numeric(flint::arf(flint::Rad(low),prec=53L,rnd="N")),
                  as.numeric(flint::arf(flint::Rad(high),prec=53L,rnd="N")),
                  .Machine$double.eps*value,2^-1074)
    radius <- 4*radius
    small <- radius>5e-13*value
    if (!is.finite(radius) || !isTRUE(low>B(value)-B(radius)) ||
        !isTRUE(high<B(value)+B(radius)) || !isTRUE(low>0L) ||
        (small && (display || value>=.Machine$double.xmin)))
        stop("Insufficient accuracy in a boundary profile.")
    list(value=value,radius=radius,z=mid(z),residual=mid(v[1L]),
         low=low,high=high,small=small)
}

# Form the differences in Arb *before* binary64 conversion. A range
# [lo, hi] has separate interval enclosures at its two ends. Each stored
# mantissa and radius is checked against both ends at the chosen scale.
.region_scaled <- function(linked,beta,target,edge) {
    B <- flint::arb
    lo <- c(linked$low,beta$low,linked$low-target,target-beta$high,
            linked$low-beta$high)
    hi <- c(linked$high,beta$high,linked$high-target,target-beta$low,
            linked$high-beta$low)
    keys <- c("linked","beta","margin_linked","margin_beta","width")
    exact <- if (is.null(edge)) 0L else match(edge,keys)+2L
    keep <- seq_along(keys)!=exact
    lo <- lo[keep]
    hi <- hi[keep]
    if (!isTRUE(all(lo>0L | hi<0L)))
        stop("Insufficient separation of the endpoint or margin intervals.")
    center <- (lo+hi)/2L
    power <- floor(.region_num(log2(abs(center))))
    unit <- B(2L)^as.integer(power)
    value <- .region_num(center/unit)
    radius <- 4*.Machine$double.eps*abs(value)
    if (!all(is.finite(value) & abs(value)>0) ||
        !isTRUE(all(lo>(B(value)-B(radius))*unit &
                    hi<(B(value)+B(radius))*unit)))
        stop("Insufficient accuracy in a scaled endpoint or margin.")
    out <- matrix(0,5L,3L,dimnames=list(keys,c("value","abs_error","exponent")))
    out[keep,] <- cbind(value,radius,power)
    if (any(out[c(1L,2L,5L),1L]<=0)) stop("Profile order could not be established.")
    out
}

.region_core <- function(aq,eq,kappa,D,law,bits,display) {
    B <- flint::arb
    Q <- flint::fmpq
    a <- B(aq)
    e <- B(eq)
    A <- lgamma(a-2L*e)+lgamma(a)-2L*lgamma(a-e)
    if (!isTRUE(A>0L)) stop("Student reference could not be separated.")
    active <- !is.null(law)
    family <- law$family
    if (active && family!="student") {
        # Evaluate from exact active coordinates, independently of location,
        # dispersion, and any rounded forward statistical display.
        t <- c(eq,2L*eq,aq)
        h <- if (family=="linked") {
            log(B(1L-(Q(law$weight)/aq)*t))
        } else {
            b <- Q(law$b)
            lgamma(B(b))-lgamma(B(b-Q(law$alpha)*t))
        }
        I <- (a/e)*h[1L]-h[3L]
        K <- A+h[2L]-2L*h[1L]
        if (!isTRUE(I>0L && I<750L && K>0L && K<710L))
            stop("Shape coordinates exceed the working precision or display range.")
        target <- 3L*expm1(K)
        kappa <- .region_num(target)
        D <- .region_num(exp(-I))
        # An active shape carries its exact target, even when that target
        # is positive and below the first binary64 rounding threshold.
        if (!is.finite(kappa) || kappa<0 || D<=0 || D>=1 ||
            (kappa==0 && !isTRUE(target<B(2^-1074)/2L)))
            stop("Active coordinates lose resolution in the statistical display.")
    } else if (active || D==1) {
        if (!isTRUE(A<710L)) stop("Student reference exceeds the display range.")
        student <- 3L*expm1(A)
        s <- .region_num(student)
        if (!is.finite(s) || s<.Machine$double.xmin)
            stop("Student reference cannot be represented.")
        # Verify the binary64 rounding cell before matching a display.
        p <- floor(log2(s))
        if (s<2^p) p <- p-1
        if (s>=2^(p+1)) p <- p+1
        up <- B(2^p)*B(2^-53)
        down <- if (s==2^p && p> -1022) up/2L else up
        if (!isTRUE(student>B(s)-down && student<B(s)+up))
            stop("Ambiguous Student rounding.")
        if (active) kappa <- s
        delta <- kappa-s
        guard <- 1e-12*s
        status <- if (delta==0) "boundary" else if (abs(delta)<=guard)
            "unresolved" else "exterior"
        return(list(classification=status,
            boundary=if (status=="boundary") "student" else NA_character_,
            kappa_eta=kappa,D_eta=1,profiles=c(linked=s,beta=s),
            margins=c(linked=-delta,beta=delta),
            conditioning=list(width=0,guard=guard,precision_bits=bits,
                              collapsed=TRUE),
            reason=if (status=="unresolved") "Near the rounded Student value." else NULL))
    } else {
        I <- -log(B(D))
        target <- B(kappa)
    }
    goal <- if (bits==192L || display) B(2^-62) else B(2L)^(-(bits%/%2L))
    extended <- !active && !display
    linked <- .region_profile(FALSE,a,e,A,I,goal,display,extended)
    beta <- .region_profile(TRUE,a,e,A,I,goal,display,extended)
    profiles <- c(linked=linked$value,beta=beta$value)
    radii <- c(linked=linked$radius,beta=beta$radius)
    edge <- if (active) {
        if (family %in% c("linked","beta")) family
    } else .region_identity(aq,eq,kappa,D)
    margins <- c(linked=linked$value-kappa,beta=kappa-beta$value)
    overflow <- is.na(profiles)
    if (any(overflow)) {
        if (!extended || !is.null(edge)) stop("Unrepresentable endpoint.")
        # Neither the binary64 comparison nor its diagnostics apply here.
        # Only the scaled interval test below may classify this point.
        guard <- NA_real_
        collapsed <- NA
        status <- "unresolved"
    } else {
        width <- linked$value-beta$value
        scale <- max(profiles,kappa)
        guard <- max(128*.Machine$double.eps*scale,2*max(radii),2^-1074)
        if (!isTRUE(abs(target-B(kappa))<B(guard))) stop("Uncertain target kurtosis.")
        # Comparisons use ball bounds, also when the displayed margins are tiny.
        inside <- isTRUE(target>B(beta$value)+B(guard) &&
                         target<B(linked$value)-B(guard))
        outside <- isTRUE(target<B(beta$value)-B(guard) ||
                          target>B(linked$value)+B(guard))
        if (width< -sum(radii)) stop("Endpoint order conflicts with the model.")
        collapsed <- width<=sum(radii)
        if (!is.null(edge)) {
            if (!isTRUE(abs(target-B(profiles[[edge]]))<=B(radii[[edge]])))
                stop("Boundary identity conflicts with the computed profile.")
            margins[edge] <- 0
            status <- "boundary"
        } else if (collapsed && !outside) {
            status <- "unresolved"
        } else if (active) {
            if (outside) stop("Active shape conflicts with a computed boundary.")
            status <- if (inside) "interior" else "unresolved"
        } else status <- if (inside) "interior" else if (outside) "exterior" else "unresolved"
    }
    scaled <- NULL
    if (!display && (status=="unresolved" || linked$small || beta$small)) {
        scaled <- .region_scaled(linked,beta,target,edge)
        if (is.null(edge)) {
            status <- if (all(scaled[3:4,1L]>0)) "interior" else "exterior"
            if (active && status=="exterior")
                stop("Active shape conflicts with a computed boundary.")
        }
        # Round the differences themselves rather than subtracting rounded
        # endpoints. The scaled enclosures remain authoritative on underflow.
        unscaled <- .region_num(B(scaled[3:5,1L])*B(2L)^as.integer(scaled[3:5,3L]))
        unscaled[!is.finite(unscaled)] <- NA_real_
        margins[] <- unscaled[1:2]
        width <- unscaled[3L]
    }
    # A nearest binary64 display can underestimate this derivative.
    # Round the exact rational ceiling upward and recheck the stored bits.
    exact_slope <- eq/(aq-eq)
    slope <- max(.Machine$double.xmin,
                 as.numeric(flint::arf(exact_slope,prec=53L,rnd="U")))
    if (!isTRUE(Q(slope)>=exact_slope && slope<=1))
        stop("Could not enclose the endpoint slope after conversion.")
    out <- list(classification=status,boundary=if (is.null(edge)) NA_character_ else edge,
         kappa_eta=kappa,D_eta=D,profiles=profiles,margins=margins,
         conditioning=list(width=width,guard=guard,precision_bits=bits,
            collapsed=collapsed,profile_error=radii,width_over_guard=width/guard,
            log_gap_ratio=c(linked=linked$z,beta=beta$z),
            log_intensity_residual=c(linked=linked$residual,beta=beta$residual),
            log_slope_bound=slope),
         reason=if (status=="unresolved") {
             if (collapsed) "Endpoint profiles are numerically inseparable."
             else if (active) "The displayed coordinate is too near a boundary."
             else "Near a boundary. Supply the original active model."
         } else NULL)
    if (!is.null(scaled)) out$conditioning$scaled <- scaled
    if (any(overflow)) out$conditioning$profile_overflow <- overflow
    out
}

regionPN <- function(nu, eta, kappa_eta, D_eta, ..., model=NULL, display=FALSE) {
    call <- match.call(definition=function(...) NULL,call=sys.call())
    .args(call,names(formals(regionPN)),...length())
    if (missing(eta) || !.finite_scalar(eta) || eta<=0) .bad("Supply a positive finite eta.")
    eta <- as.double(eta)
    eq <- flint::fmpq(eta)
    coordinate_length <- if (missing(display)) 5L else 6L
    .flag(display,"display")
    active <- !missing(model)
    law <- record <- NULL
    if (active) {
        if (!missing(nu) || !missing(kappa_eta) || !missing(D_eta) || length(call)!=3L)
            .bad("Specify only model and eta in active model mode.")
        z <- .resolve(model,compact=TRUE)
        record <- z$record
        law <- z$law
        normal <- law$family=="gaussian"
        aq <- if (!normal) flint::fmpq(law$a)
        nu <- if (normal) Inf else .pnd_stat_display(2L*gmp::as.bigq(law$a))
        kappa_eta <- if (normal) 0 else NA_real_
        D_eta <- NA_real_
    } else {
        if (missing(nu) || missing(kappa_eta) || missing(D_eta) || length(call)!=coordinate_length ||
            !.num(nu) || !is.null(dim(nu)) || length(nu)!=1L || is.na(nu) || nu<=0 ||
            !.finite_scalar(kappa_eta) || kappa_eta<0) .bad("Supply positive nu and nonnegative finite kappa_eta.")
        nu <- as.double(nu)
        kappa_eta <- as.double(kappa_eta)
        normal <- is.infinite(nu)
        if (normal) {
            if (kappa_eta!=0 || length(D_eta)!=1L || is.object(D_eta) ||
                !is.null(dim(D_eta)) || !typeof(D_eta)%in%c("logical","double","integer") ||
                !is.na(D_eta) || is.nan(D_eta)) .bad("Gaussian requires nu=Inf, kappa_eta=0 and D_eta=NA.")
            D_eta <- NA_real_
        } else {
            if (!.finite_scalar(D_eta) || D_eta<=0 || D_eta>1) .bad("Require 0 < D_eta <= 1.")
            D_eta <- as.double(D_eta)
            aq <- flint::fmpq(nu)/2L
        }
    }
    empty <- c(linked=NA_real_,beta=NA_real_)
    out <- list(classification="unresolved",boundary=NA_character_,kappa_eta=kappa_eta,D_eta=D_eta,
                profiles=empty,margins=empty,conditioning=list(width=NA_real_,guard=NA_real_),
                reason=NULL)
    if (normal) {
        out$classification <- "boundary"
        out$boundary <- "gaussian"
        out$reason <- "Relative tail intensity is undefined for Gaussian models."
    } else {
        if (!isTRUE(aq>2L*eq)) .bad("The full fractional tuple requires nu > 4 eta.")
        old <- options(flint.prec=192L)
        on.exit(options(old),add=TRUE)
        if (!is.finite(nu) || nu<=0) out$reason <- "Tail index exceeds the display range."
        else for (bits in .fractional_bits) {
            options(flint.prec=bits)
            result <- tryCatch(.region_core(aq,eq,kappa_eta,D_eta,law,bits,display),
                               error=identity)
            if (!inherits(result,"error")) { out <- result; break }
            out$reason <- conditionMessage(result)
            out$conditioning$precision_bits <- bits
        }
    }
    out$nu <- nu
    out$nu_exact <- if (normal) "Inf" else as.character(2L*aq)
    out$eta <- eta
    out$source <- if (active) "model" else "coordinates"
    if (active) attr(out,"model") <- record
    out
}
