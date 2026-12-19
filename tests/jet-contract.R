library(PrabhakaR)
local({
    old <- options(warn=2L)
    on.exit(options(old))
    invalid <- function(expr,status="INVALID_INPUT") {
        e <- tryCatch(expr,error=identity)
        stopifnot(inherits(e,"PN_error"),identical(e$status,status))
    }
    g <- pn_model(list(mu=0,Omega=1,family="gaussian"))
    v <- c(mu_1=1,eta_1=2)
    for (x in list(NA_real_,-1,1.5,3,TRUE,"1",Inf,matrix(1),1:2))
        invalid(nllPN(0,g,order=x))
    for (d in list(unname(v),rev(v),c(mu_1=1,eta_1=Inf),c(mu_1="1/0",eta_1="1"),
                   matrix(1:4,2,dimnames=list(names(v),c("a","a")))))
        invalid(nllPN(0,g,order=2L,directions=d,diagnostics=TRUE))
    invalid(nllPN(0,g,order=1L,directions=v))
    invalid(nllPN(0,g,order=2L,dir=v))
    invalid(nllPN(0,g,order=2L,directions=matrix(1,2L,65L,dimnames=list(names(v),NULL))),
            "RESOURCE_EXHAUSTED")
    for (o in 1:2) {
        u <- nllPN(0,g,order=o,precision="double",tol="1e-75",diagnostics=TRUE)
        stopifnot(u$status=="unresolved",is.null(u$value),is.null(u$abs_error),
                  is.null(u$stationarity),is.null(u$curvature),nzchar(u$reason))
        invalid(nllPN(0,g,order=o,precision="double",tol="1e-75"),"UNRESOLVED")
    }
    # The dense allocation can be refused without preventing an HVP.
    m <- pn_model(list(mu=numeric(64),Omega=diag(64),family="gaussian"))
    y <- numeric(64)
    z <- nllPN(y,m,order=2L,diagnostics=TRUE)
    stopifnot(z$status=="unresolved",is.null(z$value),length(z$coordinate_names)==2144L)
    v <- setNames(rep(1L,length(z$coordinate_names)),z$coordinate_names)
    h <- nllPN(y,m,order=2L,directions=v)
    stopifnot(h$status=="certified",all(h$value$hvp[1:64,1]==1),
              all(h$value$hvp[-(1:64),1]==0))
    # Converted and projected models retain their scope.
    st <- pn_model(list(mu=c(A=0,B=1),Omega=diag(2),family="student",shape=c(a=3)))
    projected <- projectPN(st,subset="B")
    r <- nllPN(c(0,1),projected,order=1L)
    stopifnot(identical(attr(r,"model"),projected),
              identical(attr(r,"conversion"),projected$conversion))
    cat("Derivative input guards, refusal semantics, projection and large HVP passed.\n")
})
