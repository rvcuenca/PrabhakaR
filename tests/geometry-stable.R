library(PrabhakaR)
options(warn=2)
set.seed(738314)
state <- .Random.seed
mp <- function(x) Rmpfr::mpfr(x,512L)
g <- function(W) list(mu=numeric(nrow(W)),Omega=W,family="gaussian")
for (direction in c(-1,1)) {
    # Both optional normalization overflow and underflow leave Omega intact.
    exponents <- direction*c(-900,900,900,-900)
    omega <- diag(2^exponents)
    parent <- pn_model(g(omega))
    p <- projectPN(parent,subset=1:3,diagnostics=TRUE)
    child <- p$model
    W <- omega[1:3,1:3]
    stopifnot(p$exact,all(child$Omega==W),all(summary(child)$statistical$C_eta==W),
              identical(pn_model(child),child),radiusPN(numeric(3),child)==0)
    z <- dPN(numeric(3),child,log=TRUE,diagnostics=TRUE)
    ref <- -(3*log(2*Rmpfr::Const("pi",512L)) + direction*900*log(mp(2)))/2
    stopifnot(abs(mp(z$value)-ref)<=mp(z$abs_error),
              identical(pn_model(g(W))$Omega,child$Omega))
    # The exact 2x2 principal minor is zero or negative.
    for (off in c(1,1+2^-52)) {
        bad <- W
        bad[1,2] <- bad[2,1] <- off
        for (fn in list(function()pn_model(g(bad)),
                        function()dPN(numeric(3),g(bad)),
                        function()rPN(1,g(bad))))
            stopifnot(inherits(tryCatch(fn(),error=identity),"error"))
    }
}
# Coordinate-level equality after square-root rounding still blocks sampling.
edge <- list(mu=2^52, Omega=matrix(1+2^-52), family="gaussian")
for (m in list(edge,pn_model(edge))) {
    stopifnot(radiusPN(edge$mu,m)==0)
    e <- tryCatch(rPN(1,m),error=identity)
    stopifnot(inherits(e,"error"),e$status=="REPRESENTATION_LIMIT")
}
stopifnot(identical(state,.Random.seed))
cat("Exact marginal and invalid-scatter regression checks passed.\n")
