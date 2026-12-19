library(PrabhakaR)
local({
    opts <- options(warn=2L, warnPartialMatchDollar=TRUE)
    on.exit(options(opts))
    # Watch the actual native calls through private copies. Never alter the
    # package namespace or count a routing decision as an evaluation.
    ns <- asNamespace("PrabhakaR")
    e <- new.env(parent=ns)
    for (key in c("searchPN",".fn_finish",".fitpn_measure",".nll_run")) {
        e[[key]] <- ns[[key]]
        environment(e[[key]]) <- e
    }
    m <- list(mu=0,Omega=1,family="student",shape=c(a=2))
    x <- -3:3
    specs <- list()
    attack <- "none"
    e$prabhakar_nll_joint_cpp <- function(spec) {
        specs[[length(specs)+1L]] <<- spec
        ans <- ns$prabhakar_nll_joint_cpp(spec)
        stopifnot(ans$status=="CERTIFIED_POINT")
        if (attack=="shift") ans$value$nll <- "1@0"
        if (attack=="shrink") ans$abs_error$nll <- "1@-1000"
        if (attack=="bits") ans$bits <- ans$bits+1L
        if (attack=="repacked") {
            ans$value$nll <- c(ans$value$nll,ans$abs_error$nll)
            ans$abs_error <- list()
        }
        ans
    }
    tie <- function() e$searchPN(x,m,auto=0L,max_iter=0L,polish=0L,
        starts=list(same=m),finish=list(calls=6L,steps=0L))$finish
    f <- tie()
    stopifnot(f$ranking=="overlap",f$spent==6L,length(specs)==6L,
        all(vapply(specs,function(s) !s$binary64 && s$order==0L,TRUE)),
        identical(vapply(specs,"[[","","eps"),rep(c("1e-26","1e-42","1e-60"),each=2L)),
        identical(f$evaluation,nllPN(x,m,tol="1e-60",accelerated=TRUE,
                                     precision="mpfr",diagnostics=TRUE)))
    for (attack in c("shift","repacked","bits","shrink")) {
        specs <- list()
        err <- tryCatch(tie(),PN_error=identity)
        stopifnot(length(specs)==1L,inherits(err,"PN_error"),err$status=="INTERNAL_ERROR")
    }
    # The tight tolerance predicts refusal imperfectly. At this near-zero
    # bivariate Student NLL the binary64 answer itself is adequate.
    m <- list(mu=c(0,0),Omega=diag(2)/(2*pi),family="student",shape=c(a=2))
    p <- ns$.resolve(m,compact=TRUE)
    seen <- logical()
    inject <- function(s) {
        seen <<- c(seen,s$binary64)
        if (!s$binary64) return(list(status="PRECISION_LIMIT",reason="test"))
        ns$prabhakar_nll_joint_cpp(s)
    }
    z <- ns$.nll_run(c(0,0),1L,p,NULL,"1e-26",gmp::as.bigq(10L)^(-26L),
        ns$.batch_defaults,0L,NULL,"auto",TRUE,TRUE,FALSE,native=inject,mpfr_first=TRUE)
    stopifnot(identical(seen,c(FALSE,TRUE)),z$status=="certified",
        identical(z,nllPN(c(0,0),m,precision="double",tol="1e-26",
                          diagnostics=TRUE,accelerated=TRUE)))
    cat("Direct MPFR, scalar mutations and binary64 fallback passed.\n")
})
