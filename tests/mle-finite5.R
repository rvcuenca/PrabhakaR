library(PrabhakaR)
local({
    q <- gmp::as.bigq
    old <- options(flint.prec=111L)
    on.exit(options(old))
    test <- function(x,method) {
        z <- mleSetPN(x)
        e <- z$proof$finite5
        stopifnot(z$schema==3L,z$student$status=="exact",z$mle_set=="unresolved",
            z$attainment=="attained",z$escape=="strict",
            identical(z$excluded_slices,"Student at A_X"),identical(method,e$method),
            q(e$margin)>0L,q(e$margin)==q(e$lower)-max(q(e$upper)),
            length(z$student$winners)==length(e$upper),
            isTRUE(verifyMLESetPN(x,z,details=TRUE)$verified["excluded_slices"]),
            getOption("flint.prec")==111L)
        for (value in list(NA_character_,"0",list(1L),structure(e$margin,class="bad"))) {
            b <- z
            b$proof$finite5$margin <- value
            stopifnot(!verifyMLESetPN(x,b))
        }
        b <- z
        b$student$winners <- list()
        stopifnot(!verifyMLESetPN(x,b))
        b <- z
        b$schema <- 2L
        stopifnot(!verifyMLESetPN(x,b))
        z
    }
    a <- test(rep(c(0,1,9),c(2,2,3)),"Gaussian")
    x <- c(-1,-1,0,1,1,9)
    test(x,"increment")
    test(rep(15-2*rev(x),3L),"increment")
    test(c(-1,-1,0,1,9),"Cauchy")
    b <- mleSetPN(x,max_work=0L)
    stopifnot(verifyMLESetPN(x,b),is.null(b$proof$finite5),
              b$student$status=="exact",b$attainment=="attained")
    r <- 2^35
    x <- rep(c(-r-1,-r,0,r,r+1),c(2,3,4,3,2))
    b <- mleSetPN(x,max_moments=0L)
    stopifnot(verifyMLESetPN(x,b),b$student$status=="exact",
        length(b$student$winners)==2L,is.null(b$proof$finite5),
        !length(b$excluded_slices),b$mle_set=="unresolved")
    # Widen just the last box. A comparison with the first alone would pass.
    compare <- getFromNamespace(".pms_finite5","PrabhakaR")
    U <- a$student$winners
    V <- q(a$proof$empirical$det)
    guard <- q(a$guard)
    W <- U[[1L]]
    W$mu_interval <- c("0","9")
    W$Omega_interval <- c("1/1000","1000")
    stopifnot(is.null(compare(a$sites,guard,V,c(U,list(W)),a$control)$margin))
    W$Omega_interval <- c("0","1")
    stopifnot(is.null(compare(a$sites,guard,V,c(U,list(W)),a$control)$margin))
})
local({
    x <- c(-5:5,20)
    z <- mleSetPN(x)
    stopifnot(z$attainment=="attained",z$mle_set=="unresolved",
              z$student$status=="unresolved","Gaussian" %in% z$excluded_families,
              z$excluded_slices=="Student at A_X",length(z$proof$nearest5$ratio)==1L,
              gmp::as.bigq(z$proof$nearest5$ratio)<1L,verifyMLESetPN(x,z))
    z$proof$nearest5$ratio <- "1"
    stopifnot(!verifyMLESetPN(x,z))
})
