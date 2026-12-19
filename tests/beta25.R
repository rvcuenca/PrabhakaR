library(PrabhakaR)
local({
    old <- options(warn=2L)
    on.exit(options(old))
    m <- list(mu=0,Omega=1,family="beta",shape=c(a=.5,delta=3))
    x <- c(14,-24,29)
    cn <- c("rho","u","mu_1","eta_1")
    I <- diag(4L)
    dimnames(I) <- list(cn,cn)
    mp <- function(x) Rmpfr::mpfr(x,512L)
    # Beta(1/2,3) has cancelling residue values at all k >= 3.
    # The intrinsic shape derivatives still see the reciprocal gamma zeros.
    # Integral of exp(-z*t)*(1-t)^2 on [0,1] supplies an independent NLL.
    z <- mp(7)*x^2/2
    c0 <- (15*sqrt(mp(7))/16)/sqrt(2*Rmpfr::Const("pi",512L))
    closed <- -sum(log(c0*(z^2-2*z+2-2*exp(-z))/z^3))
    ref <- nllPN(rev(x),m,order=2L,diagnostics=TRUE,precision="mpfr",
                 fast_derivatives=TRUE,control=list(precision_start=384L),tol="1e-40")
    name <- "beta_early_residues"
    stopifnot(ref$status=="certified",all(ref$method==name),
              abs(ref$value$nll-closed)<=ref$abs_error$nll)
    for (mode in c("score","dense","hvp")) {
        w <- nllPN(x,m,order=if(mode=="score") 1L else 2L,precision="double",
                   directions=if(mode=="hvp") I,fast_derivatives=TRUE,
                   diagnostics=TRUE,tol="1e-10")
        stopifnot(w$status=="certified",all(w$method==name),!length(w$recovered),
            all(w$terms>=2L & w$terms<=192L),identical(w$coordinate_names,cn),
            abs(mp(w$value$nll)-closed)<=mp(w$abs_error$nll))
        for (field in names(w$value)) {
            target <- if (field=="hvp") "hessian" else field
            gap <- mp(as.vector(w$value[[field]]))-as.vector(ref$value[[target]])
            err <- mp(as.vector(w$abs_error[[field]]))+as.vector(ref$abs_error[[target]])
            stopifnot(length(gap)==length(err),all(abs(gap)<=err),all(abs(gap+1)>err))
        }
    }
    # Neighboring floating-point arguments straddle the strict and closed ends.
    for (j in 1:2) {
        m$shape["delta"] <- c(1.5,2.5)[j]
        xx <- c(16,32)[j]*c(1-2^-53,1,1+2^-52)
        w <- nllPN(xx,m,order=2L,precision="mpfr",tol="1e-22",diagnostics=TRUE,
                   control=list(precision_start=256L),fast_derivatives=TRUE)
        stopifnot(w$status=="certified",identical(w$method==name,
            if (j==1L) c(FALSE,FALSE,TRUE) else c(TRUE,TRUE,FALSE)))
    }
    # Adversarial receipts and a budget below the needed prefix.
    sp <- list(x=24,n=1L,d=1L,theta=c("2","2/7","0"),location=0,geometry=1,
               geometry_input="scatter",shape_chart="intrinsic",stratum="beta",
               order=2L,dense=TRUE,directions=NULL,eps="1e-10",binary64=TRUE,
               diagnostics=TRUE,start=128L,step=128L,max_bits=128L,max_terms=4096L,
               workers=1L,seconds=35,recover=TRUE,fast_derivatives=TRUE)
    r <- PrabhakaR:::prabhakar_nll_joint_cpp(sp)
    check <- function(z,s=sp)
        PrabhakaR:::.nll_jet_values(z,s,cn,NULL,gmp::as.bigq("1/10000000000"))
    stopifnot(r$status=="CERTIFIED_POINT",identical(r$method,name))
    invisible(check(r))
    invalid <- function(z,s=sp) {
        e <- tryCatch(check(z,s),PN_error=identity)
        stopifnot(inherits(e,"PN_error"),identical(e$status,"INTERNAL_ERROR"))
    }
    for (n in c(0L,1L,3L,50L,193L)) {
        z <- r
        z$terms <- n
        invalid(z)
    }
    for (field in c("fast_derivatives","recover")) {
        off <- sp
        off[[field]] <- FALSE
        invalid(r,off)
    }
    off <- sp
    off$max_terms <- 2L
    invalid(r,off)
    b <- PrabhakaR:::prabhakar_nll_joint_cpp(off)
    stopifnot(b$status!="CERTIFIED_POINT" || b$method!=name)
    cat("Passed beta early residues, closed loss, HVP, endpoints, caps and receipt checks.\n")
})
