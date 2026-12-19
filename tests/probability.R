library(PrabhakaR)
qPNrad <- utils::getFromNamespace("qPNrad", "PrabhakaR")
options(warn=2)
set.seed(90517L)
seed <- .Random.seed
prec <- getOption("flint.prec")
g <- pn_model(list(family="gaussian",mu=c(-2,8),Omega=diag(2)))
s <- pn_model(list(family="student",shape=c(a=3),mu=c(0,0),Omega=diag(2)))

# Endpoint conventions, both scales and tails, including log input.
for (sq in c(FALSE,TRUE)) for (low in c(FALSE,TRUE)) for (lg in c(FALSE,TRUE)) {
    x <- c(-Inf,-1,0,Inf)
    want <- if (low) c(0,0,0,1) else c(1,1,1,0)
    pt <- pPNrad(x,g,squared=sq,lower.tail=low,log.p=lg,diagnostics=TRUE)
    qt <- qPNrad(if (lg) c(-Inf,0) else c(0,1),g,
                 squared=sq,lower.tail=low,log.p=lg,diagnostics=TRUE)
    stopifnot(identical(pt$value,if (lg) log(want) else want),
              identical(qt$value,if (low) c(0,Inf) else c(Inf,0)))
    for (tab in list(pt,qt))
        stopifnot(all(tab$status=="certified"),all(tab$abs_error==0),
                  all(is.na(tab$reason)),all(tab$iterations==0L))
}
z <- pPNrad(c(one=1,two=2),g,lower.tail=FALSE,log.p=TRUE)
stopifnot(identical(names(z),c("one","two")),all(abs(z+c(.5,2))<=1e-12))
ext <- qPNrad(c(-20,-1000),g,squared=TRUE,lower.tail=FALSE,log.p=TRUE,
              diagnostics=TRUE)
stopifnot(all(ext$status=="certified"),all(abs(ext$value-c(40,2000))<=ext$abs_error))

# Exact Student references. Check both argument types and precision promotion.
pt <- pPNrad(6,s,squared=TRUE,lower.tail=FALSE,diagnostics=TRUE)
qt <- qPNrad("1/8",s,squared=TRUE,lower.tail=FALSE,
             precision="mpfr",tol="1e-40",diagnostics=TRUE)
stopifnot(pt$status=="certified",abs(pt$value-1/8)<=pt$abs_error,
          qt$status=="certified",methods::is(qt$value,"mpfr"),
          abs(qt$value-6)<=qt$abs_error)
for (fn in list(pPNrad,qPNrad)) {
    empty <- fn(numeric(),s,diagnostics=TRUE)
    double <- fn(.1,s,diagnostics=TRUE)
    exact <- fn("1/10",s,precision="mpfr",diagnostics=TRUE)
    bound <- rbind(rbind(empty,double),exact)
    stopifnot(is.character(empty$status),is.integer(empty$iterations),
              nrow(bound)==2L,methods::is(bound$value,"mpfr"),
              all(bound$value==c(Rmpfr::mpfr(double$value,53L),exact$value)),
              identical(bound[[1L]],c(as.character(gmp::as.bigq(.1)),"1/10")),
              is.null(attr(bound,"model")),inherits(bound,"prabhakar_evaluation"))
}

# Cross-check all five families in an odd dimension, including the two
# radial scales. These round trips supplement the independent references.
for (family in c("gaussian","student","linked","beta","ordinary")) {
    shape <- switch(family,gaussian=NULL,student=c(a=3),linked=c(a=2,k=4),
                    beta=c(a=2,delta=1.5),ordinary=c(a=2,alpha=.75,delta=.625))
    m <- pn_model(list(family=family,shape=shape,mu=numeric(3),Omega=diag(3)))
    x <- c(.75,1.25)
    r <- pPNrad(x,m)
    y <- pPNrad(x*x,m,squared=TRUE,lower.tail=FALSE)
    stopifnot(all(r>0),all(r<1),all(diff(r)>0),
              all(abs(r+y-1)<3e-12),all(abs(qPNrad(r,m)-x)<1e-9))
}

# Unattainable double tolerance on an irrational probability and quantile.
for (fn in list(pPNrad,qPNrad)) {
    z <- fn(.5,g,precision="double",tol="1e-50",diagnostics=TRUE)
    stopifnot(z$status=="unresolved",is.na(z$value),is.na(z$abs_error),
              !is.na(z$reason),
              inherits(tryCatch(fn(.5,g,precision="double",tol="1e-50"),
                                error=identity),"error"))
}
relay <- function(...) qPNrad(...)
for (expr in as.list(expression(
    pPNrad(1,g,lower=TRUE), pPNrad(0,g,q=,model=), relay(.5,g,log.p=),
    relay(.5,g,p=,model=), qPNrad(c(.5,1.001),g), qPNrad("1e-300",g,log.p=TRUE),
    qPNrad(Inf,g), qPNrad("100000000000000000001/100000000000000000000",g),
    pPNrad(NaN,g), pPNrad("bad",g), qPNrad(numeric(),g,tol="0"),
    pPNrad(1,g,control=list(precision_start=10)), qPNrad(0,g,control=list(bad=1))
))) stopifnot(inherits(tryCatch(eval(expr),error=identity),"error"))
stopifnot(identical(.Random.seed,seed),identical(getOption("flint.prec"),prec))
cat("Radial probability and quantile checks passed.\n")
