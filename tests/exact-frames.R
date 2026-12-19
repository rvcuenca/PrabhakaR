# The old Windows failure was the rectangular rational cross-product
# in the proof stage. A weaker enclosure alone cannot pass this test.
library(PrabhakaR)
local({
    private <- function(s) utils::getFromNamespace(s, "PrabhakaR")
    radii <- private(".tg_radius")
    Q <- gmp::as.bigq
    x <- c(-5,-2,-1,0,1,2,5)
    z <- private("certifyJointPN")(x,keep_tree=TRUE,max_steps=42L)
    baseline <- private("regionsJointPN")(z)$weights[,1L]
    tighten <- private("tightenGeometryPN")
    result <- tighten(z)
    w <- result$proof$witness
    n <- length(x)
    stopifnot(length(w)==3L, result$diagnostics$verified_bands==3L,
              all(result$normalized[,1L]>baseline),
              all(result$diagnostics$mu_width_ratio<1))
    # Independent closed form for [1,x] from the 2 by 2 inverse.
    line <- function(a,y) {
        s0 <- sum(y)
        s1 <- sum(y*a)
        s2 <- sum(y*a*a)
        det <- s0*s2-s1*s1
        stopifnot(det>0L)
        length(y)*(s2-2L*s1*a+s0*a*a)/(2L*det)
    }
    cols <- list(Q(rep(1L,n)),Q(x))
    for (b in seq_along(w)) {
        lo <- Q(result$proof$edges[b])
        hi <- Q(result$proof$edges[b+1L])
        C <- Q(1)-Q(1)/(2L*hi)
        stopifnot(identical(dim(w[[b]]),c(n,n)),all(is.finite(w[[b]])))
        for (j in seq_len(n)) {
            y <- Q(w[[b]][,j])
            ref <- line(cols[[2L]],y)
            got <- radii(cols,y)
            stopifnot(inherits(got,"bigq"),length(got)==n,all(got==ref),
                      all(y>0L),y[j]<=lo,all((y*(ref+C))[-j]<1L))
        }
        stopifnot(all(result$proof$lower[,b]==pmax(baseline,apply(w[[b]],1L,min))))
    }
    stopifnot(all(result$normalized[,1L]==apply(result$proof$lower,1L,min)))
    weak <- tighten(z,steps=1L,bands=1L)
    stopifnot(is.null(weak$proof$witness[[1L]]),
              all(weak$proof$lower[,1L]==baseline))
    # Weighted projection is constant within each of three groups that
    # form an affine basis, even for extreme, shifted binary coordinates.
    group <- c(1L,2L,3L,3L,1L,2L,1L)
    a <- Q((2^45+c(0,1,1))[group])
    b <- Q(c(0,0,2^-600)[group])
    y <- Q(c(1,2^-30,0.1,0.2,0.4,0.6,2^-100))
    expected <- Q(integer(n))
    for (g in 1:3) expected[group==g] <- Q(n)/(2L*sum(y[group==g]))
    for (cc in list(list(cols[[1L]],a,b),list(b,a,cols[[1L]]))) {
        ans <- radii(cc,y)
        stopifnot(inherits(ans,"bigq"),length(ans)==n,all(ans==expected))
    }
    # Exact nonzero differences below the floating product range.
    p <- Q(x*2^-600)
    got <- radii(list(cols[[1L]],p),y)
    stopifnot(inherits(got,"bigq"),length(got)==n,all(got==line(p,y)),
              is.null(radii(c(cols,cols[2L]),y)),
              is.null(radii(cols,Q(c(0,rep(1,n-1L))))),
              is.null(radii(cols,Q(c(-1,rep(1,n-1L))))),
              is.null(radii(cols,y[-1L])))
    cat("Verified 3 bands, 21 exact anchor witnesses, fallback and scaled designs.\n")
})
