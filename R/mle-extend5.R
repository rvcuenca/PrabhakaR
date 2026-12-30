# Finish version 2 first. Each new proof uses an independent allowance.
.pms_extend5 <- function(z) {
    z$schema <- 3L
    if (!z$guard_complete || z$mle_set!="unresolved") return(z)
    A <- gmp::as.bigq(z$guard)
    S <- z$sites
    ctl <- z$control
    d <- ncol(S$x)
    if (d==1L) {
        if (z$student$status=="exact" && !length(z$excluded_slices) && 2L*A<1L) {
            e <- .pms_finite5(S,A,gmp::as.bigq(z$proof$empirical$det),
                              z$student$winners,ctl)
            z$stops <- union(z$stops,e$stop)
            if (!is.null(e$margin)) {
                .pms_assert(z$student_escape=="proved" && !z$proof$line$transfer)
                z$proof$finite5 <- e
                z$excluded_slices <- "Student at A_X"
                z$attainment <- "attained"
                z$escape <- "strict"
                z$multiplicity$lower <- max(1L,z$multiplicity$lower)
            }
        }
        # Equal counts reduce to one row per site. At a nearest site,
        # distances to every other site are at least half the site gaps.
        # The entire critical Student slice is then bounded by 2^n B_X.
        H <- z$proof$line4$height
        if (z$student$status=="unresolved" && !length(z$excluded_slices) &&
            !is.null(H) && 2L*A<1L && all(S$primitive==1L)) {
            V <- gmp::as.bigq(z$proof$empirical$det)
            N <- nrow(S$x)-1L
            f <- 11L*V*.pna_K2(A,1L)
            if (N*.pna_bits(f)+.pna_bits(gmp::as.bigq(H))<=ctl$max_bits) {
                ratio <- gmp::as.bigq(H)*f^N
                if (ratio<1L) {
                    z$proof$nearest5 <- list(ratio=as.character(ratio))
                    z$excluded_slices <- "Student at A_X"
                    z$attainment <- "attained"
                    z$escape <- "strict"
                    z$multiplicity$lower <- max(1L,z$multiplicity$lower)
                }
            } else z$stops <- union(z$stops,"nearest5_bits")
        }
        return(z)
    }
    if (z$attainment!="unresolved") return(z)
    if (isTRUE(z$points_only)) {
        M <- list(det=gmp::as.bigq(z$proof$empirical$det))
        e <- .pms_point5(S,M,A,ctl)
        z$stops <- union(z$stops,e$stop)
        if (!is.null(e)) z$proof$point5 <- e
        if (!is.null(e$escape)) z$student_escape <- "proved"
        if (isTRUE(e$exclude_gaussian))
            z$excluded_families <- union(z$excluded_families,"Gaussian")
        if (isTRUE(e$strict)) {
            z$attainment <- "attained"
            z$escape <- "strict"
            z$multiplicity$lower <- max(1L,z$multiplicity$lower)
            return(z)
        }
    }
    if (2L*A>1L) {
        e <- .pms_block5(S,A,z$flats,z$dimensions,ctl)
        z$stops <- union(z$stops,e$stop)
        if (!is.null(e$numerator)) {
            z$proof$translate5 <- e
            z <- .pms_empty(z,FALSE)
        }
    }
    z
}
