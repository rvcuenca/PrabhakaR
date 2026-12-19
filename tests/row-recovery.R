library(PrabhakaR)
local({
    op <- options(warn=2L)
    on.exit(options(op))
    Q <- gmp::as.bigq
    x <- c(.25,-2.625,2.625,4.5,5.75)
    m <- list(mu=0,Omega=1,family="ordinary",shape=c(a=.5,alpha=.5,delta=1))
    s <- list(x=x,d=1L,n=length(x),theta=c("2","1/5","1/5"),
              location=0,geometry=1,geometry_input="scatter",shape_chart="intrinsic",
              stratum="ordinary",order=2L,dense=TRUE,directions=NULL,eps="1e-10",
              binary64=TRUE,diagnostics=TRUE,start=128L,step=128L,max_bits=2048L,
              max_terms=4096L,workers=1L,seconds=90,recover=TRUE,fast_derivatives=TRUE)
    f <- PrabhakaR:::prabhakar_nll_joint_cpp
    series <- "recovered_derivative_series"
    residues <- "recovered_unrotated_residues"
    a <- nllPN(x,m,order=2L,fast_derivatives=TRUE,diagnostics=TRUE,tol="1e-10")
    b <- f(s)
    stopifnot(a$status=="certified",b$status=="CERTIFIED_POINT",
        identical(a$method,c("derivative_series",series,series,residues,residues)),
        identical(a$recovered,2:5),identical(a$method,b$method),identical(a$terms,b$terms),
        identical(a$curvature,b$curvature),a$curvature$classification=="indefinite",
        identical(a$terms[2L],a$terms[3L]),a$terms[2L]<=1024L)
    readback <- function(y,sp=s)
        PrabhakaR:::.nll_jet_values(y,sp,a$coordinate_names,NULL,Q(10L)^(-10L))
    checked <- readback(b)
    stopifnot(identical(checked$value,a$value),identical(checked$abs_error,a$abs_error))
    corrupt <- function(y,sp=s) {
        err <- tryCatch(readback(y,sp),PN_error=identity)
        stopifnot(inherits(err,"PN_error"),identical(err$status,"INTERNAL_ERROR"))
    }
    for (k in c(0L,1L,3L,49L,50L,193L)) {
        bad <- b; bad$terms[4L] <- k; corrupt(bad)
    }
    for (k in c(0L,1L,1025L)) {
        bad <- b; bad$terms[2L] <- k; corrupt(bad)
    }
    for (k in c(1L,2L,32L,36L,40L)) {
        bad <- b; bad$terms[2:3] <- k; corrupt(bad)
    }
    sp <- s; sp$start <- 96L; bad <- b; bad$bits <- 96L; corrupt(bad,sp)
    bad <- b; bad$method[1L] <- "guarded_derivative_series"; corrupt(bad)
    bad <- b; bad$method[] <- series; bad$terms[] <- 120L; corrupt(bad)
    sp <- s; sp$fast_derivatives <- FALSE; corrupt(b,sp)
    sp <- s; sp$max_bits <- 128L; corrupt(b,sp)
    sp <- s; sp$binary64 <- FALSE; corrupt(b,sp)
    sp <- s; sp$start <- 256L; bad <- b; bad$bits <- 256L; corrupt(bad,sp)
    # Reverse the rows, retain their method labels and test every interval.
    v <- function(u) Q(unlist(u,use.names=FALSE))
    sp <- s; sp$x <- rev(x)
    revb <- f(sp)
    stopifnot(identical(revb$status,b$status),identical(revb$method,rev(b$method)),
              identical(revb$terms,rev(b$terms)),identical(revb$curvature,b$curvature),
              all(abs(v(b$value)-v(revb$value))<=v(b$abs_error)+v(revb$abs_error)))
    # An outer tier below 128 must preserve the original routes.
    early <- s; early$start <- 96L; early$max_bits <- 96L
    early$x <- 5; early$n <- 1L; early$eps <- "1e-7"
    low <- f(early)
    stopifnot(low$status=="CERTIFIED_POINT",low$bits==96L,
              !any(low$method %in% c(series,residues)))
    # The same exact inputs in different encodings must agree.
    sp$x <- c("23/4","9/2","21/8","-21/8","1/4")
    exact <- f(sp)
    stopifnot(identical(exact$value,revb$value),identical(exact$abs_error,revb$abs_error))
    sp <- s; sp$seconds <- 1e-12
    timeout <- f(sp)
    stopifnot(timeout$status=="RESOURCE_EXHAUSTED",is.null(timeout$value),
              is.null(timeout$abs_error),is.null(timeout$curvature))
    sp <- s; sp$max_terms <- 2L; sp$max_bits <- 128L
    refused <- f(sp)
    stopifnot(refused$status!="CERTIFIED_POINT",is.null(refused$value),
              is.null(refused$abs_error),is.null(refused$curvature))
    after <- f(s)
    strip <- function(z) { z$timing_seconds <- NULL; z }
    stopifnot(identical(strip(b),strip(after),num.eq=FALSE))
    cat("Verified both recovery methods, 21 corruptions, row order, caps and cleanup.\n")
})
