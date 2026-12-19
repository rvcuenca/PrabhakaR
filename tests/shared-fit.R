library(PrabhakaR)
local({
    get_fun <- function(key) utils::getFromNamespace(key,"PrabhakaR")
    # A tight flat in the original center chart changes only the last
    # weight. Compare with a compact vertex having the same exact weights.
    decode <- get_fun(".completion_point")
    x <- matrix(c(0,2,8),ncol=1L,dimnames=list(NULL,"Y"))
    z <- list(data=x,status="open_gap",upper="11",gap="1/2",
        geometry=list(tight=matrix(c(TRUE,TRUE,FALSE),ncol=1L)),
        point=list(source="centre",family="linked",
                   theta=c("2","1/2","1/4","1/2","1/2","1/2")))
    a <- decode(z,TRUE)
    z$point$source <- "vertex"
    z$point$theta <- c("2","1/2","1/2","1","1/2")
    b <- decode(z,FALSE)
    stopifnot(identical(a$source,"centre"),identical(b$source,"vertex"),
              identical(a$shape,c(a="2",c="1/4")),identical(a$mu,c(Y="3")),
              identical(a$Omega,matrix("6",1L,1L,dimnames=list("Y","Y"))))
    b$source <- a$source
    stopifnot(identical(a,b))

    # A gap, decreased lower bound or inverted weight invalidates a cover.
    cover <- get_fun(".iv_cover")
    grid <- seq(.5,32,length.out=97L)
    v <- list(wl=1,wh=1,out=0,
              cover=cbind(grid[-97L],grid[-1L],matrix(0,96L,8L)))
    stopifnot(is.matrix(cover(v)))
    for (j in c(1L,4L)) {
        bad <- v
        bad$cover[2L,j] <- bad$cover[2L,j] + if (j==1L) 2^-50 else -2^-50
        stopifnot(is.null(cover(bad)))
    }
    v$wh <- 1-2^-53
    stopifnot(is.null(cover(v)))

    # Preserve each historical replay rule for signed zero.
    replay <- get_fun(".iv_replay")
    ref <- list(global_value_certified=TRUE,status="value_certified",
                control=list(bits=160L,max_steps=13L),elapsed=1,lower=0)
    run <- function(bits,steps) ref
    signed <- ref
    signed$lower <- -0
    stopifnot(replay(signed,run,TRUE),!replay(signed,run,FALSE))
    signed$elapsed <- -1
    stopifnot(!replay(signed,run,TRUE),!replay(signed,run,FALSE))

    # Exercise cleanup on a failed fit with an active native cache.
    cached <- get_fun(".fitpn_cached")
    prepare <- get_fun("native_prepare")
    ctx <- list(X=diag(3L),batch=list())
    model <- list(mu=numeric(3L),Omega=diag(3L),family="student",shape=c(a=2))
    exercise <- function() get_fun("nllPN")(c(2,3,4),model,order=1L,diagnostics=TRUE)
    prepare(NULL,NULL,FALSE,"fit_enter",NULL)
    exercise()
    stopifnot(sum(prepare(NULL,NULL,FALSE,"fit_leave",NULL))>0)
    err <- tryCatch(cached(ctx,{
        exercise()
        stop("injected failure")
    }),error=identity)
    stopifnot(identical(conditionMessage(err),"injected failure"),
              all(prepare(NULL,NULL,FALSE,"fit_leave",NULL)==0))
})
