library(PrabhakaR)
options(warn=2)
# Independent scalar check for the returned MPFR numbers.
read_scalar <- function(x) {
    stopifnot(methods::is(x,"mpfr"),length(x)==1L,is.finite(x))
    if (x==0L) gmp::as.bigq(0L) else Rmpfr::.mpfr2bigq(x)
}
set.seed(90817L)
stream <- .Random.seed
prec <- getOption("flint.prec")

# A Student observation updates mean-one precision to a Gamma with
# shape a+d/2 and rate a+Q/2, including at the location.
m <- pn_model(list(mu=c(X=1,Y=-3),Omega=diag(c(1,4)),
                   family="student",shape=c(a="1/2")))
x <- rbind(center=c(X=1,Y=-3),far=c(X=4,Y=5),other=c(X=-2,Y=-11))
y <- posteriorPN(x,m)
t <- c(3,3/26,3/26)
s <- posteriorPN(as.data.frame(x),m,target="S",diagnostics=TRUE)
lg <- posteriorPN(x,m,order=-1,log=TRUE)
stopifnot(identical(names(y),rownames(x)),all(abs(y-t)<1e-12),
          identical(s$index,1:3),identical(s$label,rownames(x)),
          all(s$status=="certified"),all(s$exists),all(s$abs_error<=1e-12),
          all(abs(s$value-t/2)<1e-12),all(abs(lg-log(c(1,26,26)))<1e-12))
g <- projectPN(m,subset="X")
q <- posteriorPN(c(a="1",b="4/3"),g,tol="1e-45",diagnostics=TRUE)
stopifnot(methods::is(q$value,"mpfr"),all(q$abs_error<=1e-45),
          identical(attr(q,"model"),g),q$value[1L]==2,
          abs(read_scalar(q$value[2L])-gmp::as.bigq("9/5"))<=
             read_scalar(q$abs_error[2L]))
bad <- posteriorPN("4/3",g,tol="1e-45",precision="double",diagnostics=TRUE)
stopifnot(bad$status=="unresolved",bad$exists,is.na(bad$value),is.na(bad$abs_error))
div <- posteriorPN(x,m,order="-3/2",log=TRUE,diagnostics=TRUE)
stopifnot(all(!div$exists),all(div$value==Inf),all(div$status=="divergent"),
          all(is.na(div$abs_error)),all(posteriorPN(x,m,order=0)==1))

# Check the strict posterior boundary and binding across exact formats.
a <- list(mu=0,Omega=1,family="student",shape=c(a="1/10"))
lo <- posteriorPN(0,a,order="-0.6",log=TRUE,diagnostics=TRUE)
hi <- posteriorPN(0,a,order=-.6,log=TRUE,diagnostics=TRUE,precision="mpfr")
z <- rbind(rbind(lo,lo),hi)
stopifnot(identical(z$exists,c(FALSE,FALSE,TRUE)),is.null(attr(z,"model")),
          methods::is(z$value,"mpfr"),is.finite(z$value[3]),
          z$order[3]==as.character(gmp::as.bigq(-.6)))
laws <- list(gaussian=NULL,linked=c(a=.5,k=2),beta=c(a=.5,delta=1),
             ordinary=c(a=.5,alpha=.5,delta=1))
for(f in names(laws)) {
    p <- list(mu=0,Omega=1,family=f,shape=laws[[f]])
    w <- posteriorPN(c(0,1,-1),p,diagnostics=TRUE)
    stopifnot(all(w$status=="certified"),all(w$value>0),w$value[2]==w$value[3],
              if(f=="gaussian") all(w$value==1) else w$value[1]>w$value[2])
}
for(expr in as.list(expression(
    posteriorPN(x,m,1),posteriorPN(x,m,ord=1),posteriorPN(x,m,target="t"),
    posteriorPN(x,m,order=c(1,2)),posteriorPN(x,m,order="1/0"),
    posteriorPN(c(Y=1,X=2),m),posteriorPN(c(0,NA),m,order=0),
    posteriorPN(c("0","1/0"),m,order=-9),posteriorPN(x,m,model=)
))) stopifnot(inherits(tryCatch(eval(expr),error=identity),"error"))
stopifnot(identical(.Random.seed,stream),identical(getOption("flint.prec"),prec))
cat("Posterior precision, support, readback and argument checks passed.\n")

# At x=mu and d=2 the likelihood size bias cancels T^(-1) identically.
for (f in c("gaussian","student","linked","beta","ordinary")) {
    s <- switch(f,gaussian=NULL,student=c(a=2),linked=c(a=.75,k=2),
                beta=c(a=2,delta=.5),ordinary=c(a="5/4",alpha="1/4",delta="7/8"))
    z <- list(mu=c(1,-2),Omega=matrix(c(4,1,1,2),2),family=f,shape=s)
    for (lg in c(FALSE,TRUE)) for (fmt in c("double","auto","mpfr")) {
        v <- posteriorPN(z$mu,z,order=-1,log=lg,precision=fmt,tol="1e-1000",
                         diagnostics=TRUE,control=list(precision_max=128))
        stopifnot(v$status=="certified",v$exists,v$value==as.numeric(!lg),v$abs_error==0)
    }
}
stopifnot(identical(.Random.seed,stream),identical(getOption("flint.prec"),prec))
cat("30 exact central inverse moments passed.\n")
