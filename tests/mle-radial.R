library(PrabhakaR)
local({
    radial <- get(".pms_radial",asNamespace("PrabhakaR"))
    upper <- get(".pms_radial_log",asNamespace("PrabhakaR"))
    q <- gmp::as.bigq
    simplex <- function(m,bits=2097152L) {
        n <- sum(m)
        p <- q(length(m)-1L)/2L
        A <- q(n)/(2L*min(m))-p
        Q <- q(n)/(2L*q(m))-q(1L)/2L
        radial(Q,A,p,list(max_bits=bits))
    }
    # Bounds from the exponential series through 1/8!, and a geometric tail.
    E <- sum(q(1L)/q(c(1L,1L,2L,6L,24L,120L,720L,5040L,40320L)))
    U <- E+q(1L)/(8L*40320L)
    # Direct rational powers independently verify both sides of the
    # old and new signs. This comparison uses no logarithm implementation.
    m <- c(3L,5L,5L,5L,5L)
    h <- simplex(m)
    stopifnot(h$method=="radial_split",h$ell=="3/23",h$kappa=="35/47",
        E^23L*q("11/92")^6L*q("20/23")^63L>1L,
        U^805L*q("517/3220")^282L*q("20/23")^805L*q("664/805")^1328L<1L,
        simplex(m,0L)$stop=="radial_bit_limit",
        simplex(rep(1L,3L))$method=="constant_radius",
        simplex(c(20L,15L,15L))$ell=="3/5",
        U^19L*q("3/5")^60L<1L,
        is.null(simplex(c(1L,2L,3L))),
        is.null(radial(q(c(0L,2L)),q(1L),q(1L),list(max_bits=2097152L))))
    # Exact elementary bounds across signed binary scalings.
    z <- q(c("1/100","1/2","2/3","1","3/2","2","100"))
    y <- upper(z,12L)
    stopifnot(all(y>=2L*(z-1L)/(z+1L) | z<1L),
              all(y<=z-1L),y[4L]==0L,
              all(upper(z,4L)>=y),all(y>=upper(z,36L)))
    X <- rbind(rep(0,4L),diag(4L))[rep(seq_along(m),m),,drop=FALSE]
    fit <- mleSetPN(X)
    stopifnot(fit$attainment=="attained",fit$escape=="strict",
              fit$mle_set=="exact",fit$multiplicity$exact==1L,
              fit$maximizers[[1L]]$family=="Gaussian",verifyMLESetPN(X,fit))
})
