library(PrabhakaR)
local({
    op <- options(warn=2L)
    on.exit(options(op))
    Q <- gmp::as.bigq
    model <- function(alpha=.5) list(mu=0,Omega=1,family="ordinary",
                                     shape=c(a=1.25,alpha=alpha,delta=1))
    x <- c(0,.375,-.375,1.75,1.25,-1.75,3.25)
    f <- function(y=x, m=model(), order=2L,...) {
        nllPN(y,m,order=order,tol="1e-10",diagnostics=TRUE,...)
    }
    compare <- function(a,b) {
        stopifnot(a$status=="certified",b$status=="certified",
                  identical(names(a$value),names(b$value)))
        for (key in names(a$value)) {
            d <- abs(Q(as.vector(a$value[[key]]))-Q(as.vector(b$value[[key]])))
            e <- Q(as.vector(a$abs_error[[key]]))+Q(as.vector(b$abs_error[[key]]))
            stopifnot(all(d<=e),all(e<=Q("1/5000000000")))
        }
    }
    for (alpha in c(.5,.5+2^-53,.5-2^-54,.625,.75)) {
        m <- model(alpha)
        a <- f(x,m,fast_derivatives=TRUE)
        b <- f(rev(x),m)
        compare(a,b)
        stopifnot(all(a$method[1:6]=="derivative_series"),
                  a$method[7]=="guarded_derivative_series",
                  length(unique(a$terms[2:6]))==1L)
    }
    s <- list(x=x,d=1L,n=length(x),theta=c("4/5","2/13","2/13"),
              location=0,geometry=1,geometry_input="scatter",shape_chart="intrinsic",
              stratum="ordinary",order=2L,dense=TRUE,directions=NULL,eps="1e-10",
              binary64=TRUE,diagnostics=TRUE,start=128L,step=128L,max_bits=128L,
              max_terms=4096L,workers=1L,seconds=35,recover=TRUE,fast_derivatives=TRUE)
    r <- PrabhakaR:::prabhakar_nll_joint_cpp(s)
    coords <- f()$coordinate_names
    readback <- function(z,sp=s)
        PrabhakaR:::.nll_jet_values(z,sp,coords,NULL,Q("1/10000000000"))
    stopifnot(r$status=="CERTIFIED_POINT",all(r$method=="derivative_series"))
    invisible(readback(r))
    corrupt <- function(z,sp=s) {
        h <- tryCatch(readback(z,sp),PN_error=identity)
        stopifnot(inherits(h,"PN_error"),h$status=="INTERNAL_ERROR")
    }
    z <- r; z$method[1] <- "guarded_derivative_series"; corrupt(z)
    z <- r; z$terms[2] <- 0L; corrupt(z)
    z <- r; z$terms[2] <- 1025L; corrupt(z)
    sp <- s; sp$fast_derivatives <- FALSE; corrupt(r,sp)
    sp <- s; sp$max_terms <- 2L
    capped <- PrabhakaR:::prabhakar_nll_joint_cpp(sp)
    stopifnot(capped$status!="CERTIFIED_POINT" ||
              !any(capped$method %in% c("derivative_series","guarded_derivative_series")))
    # On the nonstandard precision grid 96,176,256 the strict request
    # must still meet the exact storage bound. An inadequate cap must refuse.
    tight <- function(max,precision) nllPN(x,model(),order=2L,fast_derivatives=TRUE,
        diagnostics=TRUE,tol="1e-39",precision=precision,
        control=list(precision_start=96L,precision_step=80L,precision_max=max))
    failed <- tight(96L,"mpfr")
    a <- tight(256L,"auto")
    stopifnot(failed$status=="unresolved",is.null(failed$value),a$status=="certified",
              a$storage=="mpfr",a$precision_bits %in% c(176L,256L),
              all(vapply(a$abs_error,function(e) all(e<=1e-39),TRUE)))
    for (bad in list(NA,1,logical(),c(FALSE,TRUE),"TRUE")) {
        e <- tryCatch(f(fast_derivatives=bad),PN_error=identity)
        stopifnot(inherits(e,"PN_error"),e$status=="INVALID_INPUT")
    }
    e <- tryCatch(f(order=0L,fast_derivatives=TRUE),PN_error=identity)
    stopifnot(inherits(e,"PN_error"),e$status=="INVALID_INPUT")
    cat("Passed derivative table, near-rational, receipt, grid and refusal controls.\n")
})
