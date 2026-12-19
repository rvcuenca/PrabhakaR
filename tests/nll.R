library(PrabhakaR)
local({
    old <- options(warn=2L,flint.prec=512L)
    on.exit(options(old))
    set.seed(11387)
    before <- .Random.seed
    Q <- gmp::as.bigq
    # Every interval comparison includes error in both returned values.
    certified <- function(z) {
        stopifnot(nrow(z)==1L,z$status=="certified",is.na(z$reason),
                  is.finite(z$value),is.finite(z$abs_error),z$abs_error>=0,
                  Q(z$abs_error)<=Q("1/1000000000000"))
        z
    }
    shapes <- list(gaussian=NULL,student=c(a=3),linked=c(a=3,k=5),
                   beta=c(a=3,delta=2),ordinary=c(a=3,alpha=.75,delta=1))
    x <- rbind(c(0,0),c(1,2),c(-2,-1),c(1,3))
    colnames(x) <- c("U","V")
    for (family in names(shapes)) {
        m <- pn_model(list(mu=c(U=1,V=2),Omega=diag(c(4,1)),
                           family=family,shape=shapes[[family]]))
        f <- function(y) certified(nllPN(y,m,diagnostics=TRUE))
        z <- f(x)
        stopifnot(z$n==4L,z$d==2L,z$order==0L,identical(attr(z,"model"),m),
                  identical(nllPN(as.data.frame(x),m),z$value))
        a <- f(x[4:1,])
        b <- f(rbind(x,x))
        l <- f(x[1L,])
        r <- f(x[-1L,])
        stopifnot(abs(Q(z$value)-Q(a$value))<=Q(z$abs_error)+Q(a$abs_error),
                  abs(2L*Q(z$value)-Q(b$value))<=2L*Q(z$abs_error)+Q(b$abs_error),
                  abs(Q(z$value)-Q(l$value)-Q(r$value))<=
                      Q(z$abs_error)+Q(l$abs_error)+Q(r$abs_error))
        for (method in c("density","row_nll")) {
            y <- dPN(x,m,log=TRUE,method=method,diagnostics=TRUE)
            stopifnot(abs(Q(z$value)+sum(Q(y$value)))<=Q(z$abs_error)+sum(Q(y$abs_error)))
        }
        if (family %in% c("gaussian","student")) {
            # Direct two-dimensional formulas at det(Omega)=4 and a=3.
            B <- flint::arb
            u <- B(((x[,1]-1)^2/4+(x[,2]-2)^2)/2)
            ref <- 4*log(4*flint::arb_const_pi(prec=512L))+
                if (family=="gaussian") sum(u) else 4*sum(log1p(u/3))
            stopifnot(isTRUE(abs(B(z$value)-ref)<=B(z$abs_error)))
        }
    }
    mixed <- pn_model(list(family="ordinary",mu=0,Omega=1,
                           shape=c(a=19,alpha=.5,delta=1000)))
    z <- certified(nllPN(c(1,24),mixed,diagnostics=TRUE))
    y <- dPN(c(1,24),mixed,method="row_nll",log=TRUE,diagnostics=TRUE)
    stopifnot(z$recovered==1L,identical(attr(z,"fallback")$observations[[1L]],2L),
              abs(Q(z$value)+sum(Q(y$value)))<=Q(z$abs_error)+sum(Q(y$abs_error)))
    copy <- z[c(1L,1L),]
    stopifnot(identical(attr(copy,"fallback")$index,1:2))
    copy$value <- 0
    stopifnot(is.null(attr(copy,"fallback")),is.null(attr(copy,"model")))
    g <- pn_model(list(family="gaussian",mu=0,Omega=1))
    zz <- nllPN(c("1/3","0004/0008"),g,tol="1e-55",diagnostics=TRUE)
    stopifnot(zz$status=="certified",methods::is(zz$value,"mpfr"),
              methods::is(zz$abs_error,"mpfr"),zz$abs_error<=1e-55)
    mp <- function(v) Rmpfr::mpfr(v,512L)
    ref <- log(2*Rmpfr::Const("pi",512L))+mp(13)/72
    stopifnot(abs(zz$value-ref)<=zz$abs_error)
    for (joined in list(rbind(rbind(z,z),zz),rbind(zz,rbind(z,z)))) {
        stopifnot(methods::is(joined$value,"mpfr"),methods::is(joined$abs_error,"mpfr"),
                  is.null(attr(joined,"model")),is.null(attr(joined,"fallback")),
                  sum(joined$value==zz$value)==1L,sum(joined$value==z$value)==2L)
    }
    refused <- nllPN(1,g,tol="1e-55",precision="double",diagnostics=TRUE)
    cap <- nllPN(1,g,tol="1e-55",precision="mpfr",diagnostics=TRUE,
                 control=list(precision_start=64L,precision_max=64L))
    for (u in list(refused,cap))
        stopifnot(u$status=="unresolved",is.na(u$value),is.na(u$abs_error),
                  nzchar(u$reason))
    invalid <- function(expr,code="INVALID_INPUT") {
        e <- tryCatch(expr,error=identity)
        stopifnot(inherits(e,"PN_error"),e$status==code)
    }
    invalid(nllPN(1,g,order=3L))
    stopifnot(nllPN(1,g,order=1L)$status=="certified")
    invalid(nllPN(1,g,order=FALSE))
    invalid(nllPN(1,g,tol=0))
    invalid(nllPN(1,g,tol="1e-55",precision="double"),"UNRESOLVED")
    invalid(nllPN(1,g,control=list(max_second=5)))
    invalid(nllPN(1,g,diag=TRUE))
    invalid(nllPN("1/0",g))
    invalid(nllPN("1e-4097",g),"RESOURCE_EXHAUSTED")
    invalid(nllPN(c(0,Inf),g))
    invalid(nllPN(c(0,NA_real_),g))
    invalid(nllPN(numeric(),g))
    invalid(nllPN(x[,2:1],m))
    stopifnot(identical(before,.Random.seed))
    cat("Total NLL, exact errors, mixed recovery, MPFR and refusals passed.\n")
})
