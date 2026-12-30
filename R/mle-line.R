# Sorted line rows at primitive multiplicities, with the exact supplied guard.
.pms_line <- function(x, A, ctl, extended=FALSE) {
    keys <- c("max_centers", "max_moments", "max_degree", "max_refine", "max_bits")
    limits <- vapply(ctl[keys], as.integer, integer(1L), USE.NAMES = FALSE)
    if (extended) limits <- c(limits,as.integer(ctl$max_pairs))
    z <- native_mle_line(as.double(x), limits)
    if (!is.null(z$proof$A) && !identical(z$proof$A, as.character(A)))
        stop("inconsistent guard in line certificate")
    z
}
