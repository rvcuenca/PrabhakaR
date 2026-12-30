library(PrabhakaR)
local({
    q <- gmp::as.bigq
    check <- function(x) {
        a <- mleSetPN(x)
        u <- a$proof$point5
        stopifnot(isTRUE(a$points_only),a$guard_complete,verifyMLESetPN(x,a),
            a$attainment=="attained",a$escape=="strict",isTRUE(u$strict),
            identical(vapply(u$centers,"[[",integer(1L),"site"),
                      which(a$sites$primitive==max(a$sites$primitive))),
            q(u$escape[1L])<=q(u$escape[2L]),max(q(u$margins[1:2]))>0L)
        a
    }
    x <- outer(1:6,1:2,"^")
    a <- check(x)
    bad <- a
    bad$proof$point5$centers[[1L]]$weight[1L] <- "0"
    stopifnot(!verifyMLESetPN(x,bad))
    bad <- a
    bad$proof$point5$centers[[2L]] <- NULL
    stopifnot(!verifyMLESetPN(x,bad))
    bad <- a
    bad$proof$point5$margins[1L] <- "-1"
    stopifnot(!verifyMLESetPN(x,bad))
    b <- check(x[rep(6:1,2L),,drop=FALSE])
    stopifnot(identical(a$proof$point5,b$proof$point5))
    for (arg in c("max_bits","max_centers","max_refine","max_windows","max_basis")) {
        z <- do.call(mleSetPN,c(list(x=x),setNames(list(0L),arg)))
        stopifnot(verifyMLESetPN(x,z),!isTRUE(z$proof$point5$strict),
                  z$attainment=="unresolved",length(z$proof$point5$stop)>0L)
    }
    c1 <- check(outer(1:6,1:4,"^"))
    stopifnot(all(vapply(c1$proof$point5$centers,
        function(z) q(z$imbalance)==0L,logical(1L))))
    c2 <- check(outer(1:9,1:5,"^"))
    stopifnot(c2$proof$point5$exclude_gaussian,
              "Gaussian" %in% c2$excluded_families,
              q(c2$proof$point5$margins[1L])<0L)
    # Affine images whose original projection tests missed a direction.
    x <- matrix(c(-7,0,-5,-7,-5,-6,-4,6,-1,-3,2,4,5,-2),ncol=2L,byrow=TRUE)
    y <- matrix(c(-6,4,-5,-6,7,-4,-5,7,4,-2,-1,-5,3,2,1,5,0,4,5,3,5,7,1,-4),
                ncol=3L,byrow=TRUE)
    image <- function(X,w,B) {
        t <- sweep(X %*% B,2L,2L*seq_len(ncol(X)),"+")
        z <- check(t[rep(seq_along(w),w),,drop=FALSE])
        stopifnot(q(z$proof$point5$denominator)>1L)
    }
    image(x,c(2,5,3,6,3,5,4),diag(c(128,1/64)))
    image(y,c(5,2,3,3,4,4,3,6),matrix(c(128,0,0,1/64,1/64,0,24,8,8),3L,3L))
    # Positive-dimensional critical flats have different escape formulas.
    v <- rbind(c(0,0),c(0,1),c(1,0))
    z <- mleSetPN(v)
    stopifnot(verifyMLESetPN(v,z),!isTRUE(z$points_only),is.null(z$proof$point5))
})
