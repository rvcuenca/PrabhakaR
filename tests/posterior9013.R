library(PrabhakaR)
local({
    old <- options(warn=2L)
    on.exit(options(old))
    Q <- gmp::as.bigq
    rational <- function(x) {
        stopifnot(length(x)==1L,is.finite(x))
        if (x==0) Q(0L) else if (methods::is(x,"mpfr")) Rmpfr::.mpfr2bigq(x) else Q(x)
    }
    readout <- function(y,tol) {
        stopifnot(y$status=="certified",y$exists)
        e <- rational(y$abs_error)
        v <- rational(y$value)
        stopifnot(e>=0L,e<=tol,v>e,e*Q(2L)^40L<=v)
        list(v=v,e=e)
    }

    # The beta posterior has density proportional to
    # t^(A-1) (1-t)^(D-1) exp(-z*t) in raw units. Integrating the
    # derivative of t^A (1-t)^D exp(-z*t) gives a three-term identity.
    for (case in list(c(1,64),c(4,64),c(10,64),c(3,24),
                      c(1,230),c(1,256),c(1,1e10))) {
        d <- as.integer(case[1L])
        x <- case[2L]
        X <- c(x,numeric(d-1L))
        m <- pn_model(list(mu=numeric(d),Omega=diag(d),family="beta",
                           shape=c(a=1000L,delta=4000L)))
        A <- Q(1000L)+Q(d)/2L
        z <- Q(x)^2L*5L/2L
        B <- A+4000L
        s <- lapply(1:2,function(j) {
            t <- readout(posteriorPN(X,m,order=j,diagnostics=TRUE),Q(1L)/Q(10L)^12L)
            s <- readout(posteriorPN(X,m,order=j,target="S",diagnostics=TRUE,
                                     tol="1e-48",precision="mpfr"),Q(1L)/Q(10L)^48L)
            scale <- Q(5L)^j
            stopifnot(abs(t$v-scale*s$v)<=t$e+scale*s$e)
            s
        })
        r <- A-(B+z)*s[[1L]]$v+z*s[[2L]]$v
        e <- (B+z)*s[[1L]]$e+z*s[[2L]]$e
        stopifnot(abs(r)<=e,abs(r+3L*e)>e)
    }

    # For delta=1, the posterior is a gamma truncated at the upper
    # endpoint of the beta law. All three orders and the denominator
    # have gamma shapes <=4099 and standardized truncation point 8194.
    # Their omitted probabilities are <= 2^4099 exp(-4097) by Markov
    # at 1/2. Use exp(1)>5/2 to make a fully rational reference bound.
    m <- list(mu=c(0,0),Omega=diag(2L),family="beta",shape=c(a=4096L,delta=1L))
    X <- c(128L,0L)
    tail <- Q(2L)^4099L*(Q(2L)/5L)^4097L
    for (target in c("T","S")) for (j in c(-1L,1L,2L)) {
        rate <- if (target=="T") Q(8192L) else Q(8194L)
        ratio <- if (j<0L) rate/4096L else if (j==1L) Q(4097L)/rate else
                     Q(4097L)*4098L/rate^2L
        y <- readout(posteriorPN(X,m,order=j,target=target,precision="mpfr",
                                 tol="1e-50",diagnostics=TRUE),Q(1L)/Q(10L)^50L)
        stopifnot(abs(y$v-ratio)+ratio*tail/(1L-tail)<=y$e)
    }
    # Far beyond the positive-series cap, a low-degree integer beta
    # polynomial requires a separate truncation bound for negative orders.
    for (D in 1:4) {
        spec <- list(mu=0,Omega=1,family="beta",shape=c(a=4097L,delta=D))
        j <- lapply(-3:-1,function(k) {
            y <- posteriorPN(2^40,spec,order=k,target="S",diagnostics=TRUE)
            readout(y,Q(1L)/Q(10L)^12L)
        })
        A <- Q(4097L)+Q(1L)/2L-3L
        z <- Q(2L)^79L*(4097L+D)/4097L
        r <- A*j[[1L]]$v-(A+D+z)*j[[2L]]$v+z*j[[3L]]$v
        e <- A*j[[1L]]$e+(A+D+z)*j[[2L]]$e+z*j[[3L]]$e
        stopifnot(abs(r)<=e,abs(r-3L*e)>e)
    }
    # Retain the open integrability boundary and refuse inadequate precision.
    z <- posteriorPN(X,m,order="-4097",diagnostics=TRUE)
    y <- posteriorPN(X,m,tol="1e-120",precision="mpfr",diagnostics=TRUE,
                     control=list(precision_max=128L))
    stopifnot(z$status=="divergent",!z$exists,is.infinite(z$value),
              y$status=="unresolved",y$exists,is.na(y$value),is.na(y$abs_error))
    cat("PASS beta posterior recurrences, scaling, truncated-gamma bounds and guards.\n")
})
