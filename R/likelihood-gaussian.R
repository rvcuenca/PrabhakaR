# Round exact fractions to binary64, including midpoint ties, subnormals
# and the overflow threshold. The scaled integer has at most 53 bits
# before rounding and may carry to the next power of two.
.pn_gaussian_round <- function(q) {
    x <- abs(q)
    e <- gmp::sizeinbase(gmp::numerator(x),2L) -
         gmp::sizeinbase(gmp::denominator(x),2L)
    two <- gmp::as.bigq(2L)
    e <- e - (x < two^e)
    step <- pmax.int(-1074L, e - 52L)
    scaled <- x / two^step
    whole <- floor(scaled)
    twice <- (scaled - whole) * 2L
    up <- twice > 1L | (twice == 1L & whole %% 2L != 0L)
    sign(q) * (as.numeric(whole) + up) * 2^step
}

# Full affine rank is checked by the caller. Use exact raw moments of the
# represented observations, without intermediate floating-point centering
# or a rectangular rational matrix product. The divisor is n, not n-1.
.pn_gaussian_mle <- function(X) {
    d <- ncol(X)
    n <- flint::fmpq(nrow(X))
    labels <- .labels(colnames(X))
    cols <- lapply(seq_len(d), function(j) flint::fmpq(unname(X[,j])))
    means <- lapply(cols, function(x) sum(x)/n)
    triangle <- vector("list", d*(d+1L)/2L)
    p <- 0L
    for (j in seq_len(d)) for (i in seq_len(j)) {
        p <- p + 1L
        triangle[[p]] <- sum(cols[[i]]*cols[[j]])/n - means[[i]]*means[[j]]
    }
    q <- .fg_gmp_q(do.call(c,c(means,triangle)))
    unpack <- function(values) {
        mu <- values[seq_len(d)]
        names(mu) <- labels
        S <- matrix(NA,d,d)
        S[upper.tri(S,diag=TRUE)] <- values[-seq_len(d)]
        S[lower.tri(S)] <- t(S)[lower.tri(S)]
        if (!is.null(labels)) dimnames(S) <- list(labels,labels)
        list(mu=mu,Omega=S)
    }
    exact <- unpack(as.character(q))
    rounded <- .pn_gaussian_round(q)
    unavailable <- function(why) list(model=NULL,exact=exact,
        represented_exact=FALSE,reason=why)
    if (any(!is.finite(rounded)))
        return(unavailable("The rounded Gaussian optimum exceeds binary64 range."))
    point <- tryCatch(pn_model(c(unpack(rounded),list(family="gaussian"))),
                      PN_error=identity)
    if (inherits(point,"PN_error")) {
        if (point$status=="INTERNAL_ERROR") stop(point)
        return(unavailable(paste("Cannot represent the rounded Gaussian optimum.",
                                 conditionMessage(point))))
    }
    list(model=point,exact=exact,
         represented_exact=all(gmp::as.bigq(rounded)==q),reason=NA_character_)
}
