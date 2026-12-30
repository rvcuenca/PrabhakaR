library(PrabhakaR)
# The .9003 gap argument alone cannot transfer these complete slices.
x1 <- rep(c(-2^18,0,1),c(6,4,3))
R <- 2^35
x2 <- rep(c(-R-1,-R,0,R,R+1),c(2,3,4,3,2))
check <- getFromNamespace(".pms_transfer_check","PrabhakaR")
for (x in list(x1,x2)) {
    fit <- mleSetPN(x)
    k <- if (length(x)==13L) 1L else 2L
    L <- fit$proof$line
    A <- L$proof$cells
    stopifnot(!L$proof$transfer$passed,L$transfer,L$exact,
              fit$mle_set=="exact",fit$multiplicity$exact==k,
              fit$escape=="strict",length(fit$maximizers)==k,
              A$J==if (k==1L) 22L else 305L,
              check(fit), verifyMLESetPN(x,fit))
    if (k==2L) stopifnot(L$proof$comparison$equality=="reflection")
    image <- mleSetPN(rep(3-2*rev(x),3L))
    stopifnot(image$mle_set=="exact",image$multiplicity$exact==k)
    for (partial in list(mleSetPN(x,max_pairs=1L),
                         mleSetPN(x,max_moments=2L))) {
        stopifnot(partial$attainment=="attained",
                  partial$student$status=="exact",partial$mle_set=="unresolved",
                  !partial$proof$line$transfer,verifyMLESetPN(x,partial))
    }
    for (edit in list(
        function(y) { y$partition <- y$partition[-1L]; y },
        function(y) { y$partition[[1L]][4L] <- "0"; y },
        function(y) { y$J <- y$J-1L; y },
        function(y) { y$C2 <- "1"; y },
        function(y) { y$lower <- "2"; y })) {
        bad <- fit
        bad$proof$line$proof$cells <- edit(A)
        stopifnot(!verifyMLESetPN(x,bad),inherits(try(check(bad),silent=TRUE),"try-error"))
    }
    bad <- fit
    bad$maximizers <- bad$maximizers[-1L]
    stopifnot(!verifyMLESetPN(x,bad))
}
