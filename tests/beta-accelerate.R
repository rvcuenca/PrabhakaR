library(PrabhakaR)
local({
    old <- options(warn=2L)
    on.exit(options(old))
    Q <- gmp::as.bigq
    exact <- function(x) {
        x <- as.vector(x)
        if (!inherits(x,"mpfr")) return(Q(x))
        q <- Q(integer(length(x)))
        ix <- which(x!=0)
        if (length(ix)) q[ix] <- Rmpfr::.mpfr2bigq(x[ix])
        q
    }
    m <- list(mu=0,Omega=1,family="beta",shape=c(a=.5,delta=3))
    x <- c(0,4,-4,1,5)
    k <- 4L
    cn <- c("rho","u","mu_1","eta_1")
    I <- diag(k)
    dimnames(I) <- list(cn,cn)
    # At 384 bits the unaccelerated alternating sum has ample headroom.
    # A different order of equal-radius observations tests mixed partials.
    ref <- nllPN(rev(x),m,order=2L,diagnostics=TRUE,precision="mpfr",
                 control=list(precision_start=384L),tol="1e-34")
    stopifnot(ref$status=="certified",all(ref$method %in%
              c("direct_moments","fused_moment_series")))
    for (fmt in c("double","mpfr")) for (mode in c("dense","hvp","score")) {
        a <- nllPN(x,m,order=if (mode=="score") 1L else 2L,precision=fmt,
                  directions=if (mode=="hvp") I,diagnostics=TRUE,
                  fast_derivatives=TRUE,tol=if (fmt=="double") "1e-10" else "1e-23")
        ix <- c(2L,3L,5L)
        stopifnot(a$status=="certified",identical(which(a$method=="beta_kummer_series"),ix),
                  all(a$terms[ix]%%64L==0L),all(a$terms[ix]>=64L & a$terms[ix]<=1024L),
                  !length(a$recovered),identical(a$coordinate_names,cn))
        for (field in names(a$value)) {
            key <- if (field=="hvp") "hessian" else field
            u <- exact(a$value[[field]])
            v <- exact(ref$value[[key]])
            e <- exact(a$abs_error[[field]])+exact(ref$abs_error[[key]])
            stopifnot(length(u)==length(v),all(abs(u-v)<=e),all(abs(u-v+1L)>e))
        }
    }
    # Short cap and altered receipts. No accelerated method can be reported
    # when the original evaluator, precision grid or term cap rules it out.
    sp <- list(x=4,n=1L,d=1L,theta=c("2","2/7","0"),location=0,geometry=1,
               geometry_input="scatter",shape_chart="intrinsic",stratum="beta",
               order=2L,dense=TRUE,directions=NULL,eps="1e-10",binary64=TRUE,
               diagnostics=TRUE,start=128L,step=128L,max_bits=128L,max_terms=4096L,
               workers=1L,seconds=35,recover=TRUE,fast_derivatives=TRUE)
    r <- PrabhakaR:::prabhakar_nll_joint_cpp(sp)
    check <- function(z,s=sp) PrabhakaR:::.nll_jet_values(z,s,cn,NULL,Q("1/10000000000"))
    stopifnot(r$status=="CERTIFIED_POINT",identical(r$method,"beta_kummer_series"))
    invisible(check(r))
    invalid <- function(z,s=sp) {
        e <- tryCatch(check(z,s),PN_error=identity)
        stopifnot(inherits(e,"PN_error"),identical(e$status,"INTERNAL_ERROR"))
    }
    for (t in c(0L,63L,65L,1088L)) {
        z <- r
        z$terms <- t
        invalid(z)
    }
    for (field in c("fast_derivatives","recover")) {
        off <- sp
        off[[field]] <- FALSE
        invalid(r,off)
    }
    for (j in 1:2) {
        # Exactly 48 and 512, then the neighboring representable inputs.
        m$shape <- c(a=c(1,.5)[j],delta=c(5,1.5)[j])
        x <- c(4,16)[j]*c(1-2^-53,1,1+2^-52)
        a <- nllPN(x,m,order=2L,fast_derivatives=TRUE,diagnostics=TRUE,tol="1e-10")
        stopifnot(a$status=="certified",
                  identical(a$method=="beta_kummer_series",if (j==1L)
                            c(FALSE,TRUE,TRUE) else c(TRUE,TRUE,FALSE)))
    }
    # With a very large b and a small q, z alone is a poor proxy
    # for cancellation. Preserve the short alternating series.
    m$shape <- c(a=.5,delta=2047.5)
    y <- nllPN(rep(c(-.5,.5),8),m,order=2L,fast_derivatives=TRUE,
               diagnostics=TRUE,tol="1e-10")
    stopifnot(y$status=="certified",all(y$method=="fused_moment_series"))
    off <- sp
    off$max_terms <- 63L
    b <- PrabhakaR:::prabhakar_nll_joint_cpp(off)
    stopifnot(b$status!="CERTIFIED_POINT" || b$method!="beta_kummer_series")
    cat("Passed beta positive series, order, HVP, precision, receipt and cap checks.\n")
})
