library(PrabhakaR)
local({
    op <- options(warn=2L)
    on.exit(options(op))
    x <- c(4,4.25,-4.5,4)
    sp <- list(x=x,d=1L,n=length(x),theta=c("2","1/3","1/3"),
               location=0,geometry=1,geometry_input="scatter",shape_chart="intrinsic",
               stratum="ordinary",order=0L,dense=FALSE,directions=NULL,eps="1e-26",
               binary64=FALSE,diagnostics=TRUE,start=128L,step=128L,max_bits=256L,
               max_terms=4096L,workers=1L,seconds=35,recover=TRUE,accelerated=TRUE)
    f <- PrabhakaR:::prabhakar_nll_joint_cpp
    method <- "scalar_midpoint_mellin"
    # For a=alpha=delta=1/2 the normalized precision is C*sqrt(G)
    # with G gamma(1/4,1). Completing the square gives erfc directly.
    y <- Rmpfr::mpfr(1,512L)
    pi0 <- Rmpfr::Const("pi",512L)
    g <- gamma(y/4)
    cc <- g/gamma(3*y/4)
    z <- cc*x^2/4
    exact <- sum(log(2*pi0)/2-log(sqrt(cc*pi0)*exp(z^2)*Rmpfr::erfc(z)/g))
    check <- function(s) {
        r <- f(s)
        stopifnot(r$status=="CERTIFIED_POINT",all(r$method==method),
                  all(r$terms>1L & r$terms<=s$max_terms),length(unique(r$terms))==1L,
                  r$bits==s$max_bits)
        exponent <- if(s$eps=="1e-26") -26L else -12L
        iv <- PrabhakaR:::.nll_pair(r,s,gmp::as.bigq(10)^exponent)
        stopifnot(abs(iv[1]-exact)<=iv[2])
    }
    check(sp)
    alt <- sp
    alt$x <- c("4","-9/2","17/4","4")
    alt$max_bits <- 128L
    alt$eps <- "1e-12"
    check(alt)
    limited <- sp
    limited$max_bits <- 128L
    limited$max_terms <- 2L
    refused <- f(limited)
    stopifnot(refused$status!="CERTIFIED_POINT",is.null(refused$value),is.null(refused$abs_error))
    timeout <- sp
    timeout$seconds <- 1e-12
    stopifnot(f(timeout)$status=="RESOURCE_EXHAUSTED")
    m <- list(mu=0,Omega=1,family="ordinary",shape=c(a=.5,alpha=.5,delta=.5))
    a <- nllPN(x,m,accelerated=TRUE,precision="mpfr",tol="1e-26",diagnostics=TRUE,
               control=list(precision_start=96L,precision_step=80L,precision_max=240L))
    stopifnot(a$status=="certified",a$precision_bits==240L,abs(a$value-exact)<=a$abs_error)
    b <- nllPN(x,m,accelerated=TRUE,precision="mpfr",tol="1e-80",diagnostics=TRUE,
               control=list(precision_start=128L,precision_max=128L))
    stopifnot(b$status=="unresolved",is.na(b$value),is.na(b$abs_error))
    cat("Passed scalar midpoint contour, erfc oracle, reversed rationals, caps and timeout.\n")
})
