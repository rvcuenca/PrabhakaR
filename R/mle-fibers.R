# All representatives in the closed normalized (1/a, a/k, alpha) cube.
# Geometry is read from the indexed winner. A NULL fiber list means
# incomplete recovery. An empty list proves that there are no fits.
.pms_fibers <- function(z) {
    z["representatives"] <- list(NULL)
    if (z$mle_set=="unresolved") return(z)
    z$representatives <- lapply(seq_along(z$maximizers),function(i) {
        w <- z$maximizers[[i]]
        unit <- c("0","1")
        if (w$family=="Gaussian") {
            B <- list(list(r=c("0","0"),z=unit,alpha=unit),
                      list(r=as.character(c(gmp::as.bigq(0L),1L/gmp::as.bigq(z$guard))),
                           z=c("1","1"),alpha=c("1","1")))
        } else {
            .pms_assert(w$family=="Student" && identical(w$A,z$guard))
            B <- list(list(r=rep(as.character(1L/gmp::as.bigq(z$guard)),2L),
                           z=c("0","0"),alpha=unit))
        }
        list(winner=i,boxes=B)
    })
    z
}
