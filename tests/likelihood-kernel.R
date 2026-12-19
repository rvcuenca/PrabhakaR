library(PrabhakaR)
local({
    old <- options(warn=2L,flint.prec=512L)
    on.exit(options(old))
    Q <- gmp::as.bigq
    model <- function(d,alpha=.5) list(mu=numeric(d),Omega=diag(d),family="ordinary",
                                         shape=c(a=1.25,alpha=alpha,delta=1))
    # The normalized first moment at zero is exactly one.
    u <- nllPN(c(0,0),model(2),precision="mpfr",diagnostics=TRUE,accelerated=TRUE,tol="1e-38",
               control=list(precision_start=128L,precision_max=128L))
    stopifnot(u$status=="certified",u$precision_bits==128L,
              u$abs_error<=1e-38,abs(u$value-log(2*Rmpfr::Const("pi",512L)))<=u$abs_error)
    # Internal route checks stop a disabled shortcut from passing the suite
    # by silently doing all of the work with a general-purpose method.
    m <- model(1)
    w <- c(0,.5,4,8,4,-.5)
    spec <- list(x=w,n=length(w),d=1L,theta=c("4/5","2/13","2/13"),
                 location=0,geometry=1,geometry_input="scatter",shape_chart="intrinsic",
                 stratum="ordinary",order=0L,dense=FALSE,directions=NULL,eps="1e-10",
                 binary64=TRUE,start=128L,step=128L,max_bits=2048L,max_terms=4096L,
                 workers=1L,seconds=35,recover=TRUE,accelerated=TRUE)
    run <- function(s) PrabhakaR:::prabhakar_nll_joint_cpp(s)
    raw <- run(spec)
    stopifnot(raw$status=="CERTIFIED_POINT",
              identical(raw$method,c("scalar_series","scalar_series","guarded_scalar_series",
                                         "scalar_residues","guarded_scalar_series","scalar_series")),
              all(raw$terms>=1L & raw$terms<=spec$max_terms))
    overlap <- function(x,e,y,f) stopifnot(abs(Q(x)-Q(y))<=Q(e)+Q(f))
    public <- nllPN(w,m,tol="1e-10",diagnostics=TRUE,accelerated=TRUE)
    stopifnot(public$status=="certified")
    overlap(raw$value$nll,raw$abs_error$nll,public$value,public$abs_error)
    capped <- spec
    capped$max_bits <- 128L
    capped$x <- 4
    capped$n <- 1L
    restricted <- run(capped)
    stopifnot(restricted$status=="CERTIFIED_POINT",restricted$bits==128L,
              !any(restricted$method=="guarded_scalar_series"))
    a <- nllPN(4,m,diagnostics=TRUE,accelerated=TRUE)
    overlap(restricted$value$nll,restricted$abs_error$nll,a$value,a$abs_error)
    legacy <- nllPN(w,m,tol="1e-10",diagnostics=TRUE)
    stopifnot(legacy$status=="certified",
              identical(legacy,nllPN(w,m,tol="1e-10",diagnostics=TRUE,accelerated=FALSE)))
    overlap(legacy$value,legacy$abs_error,public$value,public$abs_error)
    bad <- function(...) {
        x <- tryCatch(nllPN(1,m,...),PN_error=identity)
        stopifnot(inherits(x,"PN_error"),x$status=="INVALID_INPUT")
    }
    bad(accelerated=NA)
    bad(accelerated=1)
    bad(accelerated=c(FALSE,TRUE))
    bad(accelerated=TRUE,order=1L)
    bad(accel=TRUE)
    # Closely spaced alphas exercise the rational and general branches.
    for (alpha in c(.5,.5+2^-53,.625,.75)) {
        x <- c(0,1,-1,2,.875,1+2^-52,2)
        m <- model(1,alpha)
        v <- nllPN(x,m,diagnostics=TRUE,accelerated=TRUE)
        revv <- nllPN(rev(x),m,diagnostics=TRUE,accelerated=TRUE)
        z <- nllPN(x,m,order=1L,diagnostics=TRUE)
        stopifnot(v$status=="certified",revv$status=="certified",z$status=="certified")
        overlap(v$value,v$abs_error,revv$value,revv$abs_error)
        overlap(v$value,v$abs_error,z$value$nll,z$abs_error$nll)
    }
    cat("Passed scalar series, guarded precision, tail, normalization and derivative controls.\n")
})
