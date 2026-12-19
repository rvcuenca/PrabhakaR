library(PrabhakaR)
local({
    old <- options(warn=2L)
    on.exit(options(old))
    set.seed(67439)
    rng <- .Random.seed
    # Gaussian total for standardized scalar observations. These dyadics
    # give exact geometry derivatives, including the log-diagonal correction.
    g <- pn_model(list(mu=0,Omega=1,family="gaussian"))
    x <- c(-1,0,1,2)
    coords <- c("mu_1","eta_1")
    for (fmt in c("double","mpfr","auto")) {
        z <- nllPN(x,g,order=2L,diagnostics=TRUE,precision=fmt)
        stopifnot(z$status=="certified",identical(z$coordinate_names,coords),
                  identical(attr(z,"model"),g),z$stationarity=="excluded",
                  z$curvature$classification=="positive_definite",
                  all(z$value$gradient==c(-2,-2)),all(z$abs_error$gradient==0),
                  all(as.vector(z$value$hessian)==c(4,4,4,12)),
                  all(z$abs_error$hessian==0),all(z$gradient_sign== -1L))
        dir <- matrix(c("1/2","-3/4","0","0"),2L,dimnames=list(coords,c("v","zero")))
        a <- nllPN(x,g,order=2L,precision=fmt,directions=dir)
        stopifnot(is.null(a$value$hessian),identical(dimnames(a$value$hvp),dimnames(dir)),
                  all(as.vector(a$value$hvp)==c(-1,-7,0,0)),all(a$abs_error$hvp==0))
    }
    zero <- nllPN(c(-1,1),g,order=2,diagnostics=TRUE,tol="1e-80")
    stopifnot(zero$storage=="mpfr",zero$stationarity=="exact_zero",
              all(zero$gradient_sign==0L),zero$curvature$classification=="positive_definite")
    # All canonical families. Compare true intervals over the exact dyadics.
    Q <- gmp::as.bigq
    shapes <- list(gaussian=NULL,student=c(a=3),linked=c(a=3,k=5),
                   beta=c(a=3,delta=2),ordinary=c(a=3,alpha=.75,delta=1))
    active <- list(gaussian=character(),student="rho",linked=c("rho","v"),
                   beta=c("rho","u"),ordinary=c("rho","u","v"))
    X <- rbind(c(1,0),c(0,-1),c(1,-1),c(-1,2))
    for (f in names(shapes)) {
        m <- pn_model(list(mu=c(1,-1),Omega=matrix(c(4,1,1,1.25),2L),family=f,shape=shapes[[f]]))
        cn <- c(active[[f]],"mu_1","mu_2","eta_1","L_2_1","eta_2")
        z <- nllPN(X,m,order=2L,precision="double",diagnostics=TRUE)
        y <- nllPN(X[4:1,],m,order=1L,precision="double")
        v <- nllPN(X,m,order=2L,precision="double",
                   directions=matrix(diag(length(cn)),length(cn),dimnames=list(cn,cn)))
        stopifnot(z$status=="certified",identical(z$coordinate_names,cn),
                  identical(z$value$hessian,t(z$value$hessian)),
                  all(abs(Q(z$value$gradient)-Q(y$value$gradient))<=
                      Q(z$abs_error$gradient)+Q(y$abs_error$gradient)),
                  all(abs(Q(z$value$hessian)-Q(v$value$hvp))<=
                      Q(z$abs_error$hessian)+Q(v$abs_error$hvp)))
    }
    # Same radius on opposite sides of the center. Stale derivative slots
    # from the preceding observation would corrupt the location components.
    m <- pn_model(list(mu=0,Omega=1,family="ordinary",shape=c(a=19,alpha=.5,delta=1000)))
    z <- nllPN(c(1,24,-24,-1),m,order=2,diagnostics=TRUE,tol="1e-35")
    stopifnot(z$status=="certified",identical(z$recovered,2:3),z$storage=="mpfr",
              all(z$method[2:3]=="recovered_derivative_residues"),
              abs(z$value$gradient[4L])<=z$abs_error$gradient[4L],
              all(abs(z$value$hessian[4L,-4L])<=z$abs_error$hessian[4L,-4L]),
              identical(.Random.seed,rng))
    # Concentrated beta law. A displaced unit location differentiates the
    # likelihood directly even at a log density below -1100.
    b <- pn_model(list(mu=0,Omega=1,family="beta",shape=c(a=1000,delta=4000)))
    h <- nllPN(64,b,order=2L,diagnostics=TRUE,tol="1e-30",precision="mpfr")
    stopifnot(h$status=="certified",h$method=="recovered_derivative_kummer",
              h$terms>0L,h$terms<=24576L,h$value$nll>1100,h$value$nll<1200)
    # With log-diagonal coordinate e and residual y, g_e=1+y*g_mu.
    # Differentiating with respect to the shape coordinates gives the
    # following two exact identities for the mixed partials.
    Qm <- function(x) Rmpfr::.mpfr2bigq(as.vector(x))
    for (j in 1:2) {
        a <- h$value$hessian[j,3:4]
        e <- h$abs_error$hessian[j,3:4]
        stopifnot(all(a!=0),all(e>0),
                  abs(Qm(a[2])-64L*Qm(a[1]))<=Qm(e[2])+64L*Qm(e[1]))
    }
    stopifnot(identical(.Random.seed,rng))
    cat("Five-family derivatives, geometry, repeated tails and HVP identities passed.\n")
})
