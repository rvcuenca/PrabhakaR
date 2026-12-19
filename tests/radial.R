library(PrabhakaR)
estimatePN <- utils::getFromNamespace("estimatePN", "PrabhakaR")
rPNrad <- utils::getFromNamespace("rPNrad", "PrabhakaR")
options(warn=2)
set.seed(73512)
g <- pn_model(list(mu=0,Omega=1,family="gaussian"))
s <- pn_model(list(mu=c(a=3,b=-5),Omega=diag(2),family="student",shape=c(a=3)))
seed <- .Random.seed
stopifnot(identical(dPNrad(c(-Inf,-1,Inf),s),rep(0,3)),
          identical(dPNrad(c(-Inf,-1,Inf),s,log=TRUE),rep(-Inf,3)),
          dPNrad(0,g,squared=TRUE)==Inf,
          abs(dPNrad(0,g)-sqrt(2/pi)) < 1e-15,
          dPNrad(0,s)==0,dPNrad(0,s,squared=TRUE)==1/2,
          length(dPNrad(numeric(),g))==0L,length(rPNrad(0,g))==0L,
          identical(.Random.seed,seed))
x <- c(small=.125,one=1,two=2,eight=8)
stopifnot(identical(names(dPNrad(x,s)),names(x)),
          max(abs(dPNrad(x,s) - x*(1+x^2/6)^(-4)))<1e-14)
mp <- dPNrad(c("1/2","1","17/3"),s,precision="mpfr",tol="1e-50",diagnostics=TRUE)
stopifnot(all(mp$status=="certified"),methods::is(mp$value,"mpfr"))
q <- dPNrad(c(0,100,Inf),g,diagnostics=TRUE)
stopifnot(identical(attr(q,"rounded_zero"),2L),q$abs_error[2]>0)
z <- dPNrad(1,g,tol="1e-90",diagnostics=TRUE)
stopifnot(z$status=="unresolved",is.na(z$value),is.na(z$abs_error))
for (family in c("gaussian","student","linked","beta","ordinary")) {
    shape <- switch(family,gaussian=NULL,student=c(a=3),linked=c(a=3,k=4),
                    beta=c(a=3,delta=2),ordinary=c(a=3,alpha=.75,delta=.5))
    m <- pn_model(list(mu=c(2e18,0,1),Omega=diag(3),family=family,shape=shape))
    stopifnot(dPNrad(0,m,squared=TRUE)==0,
              max(abs(dPNrad(x,m)-2*x*dPNrad(x*x,m,squared=TRUE)))<1e-12)
    for (sq in c(FALSE,TRUE)) {
        set.seed(89)
        a <- rPNrad(24,m,squared=sq)
        end <- .Random.seed
        set.seed(89)
        b <- c(rPNrad(7,m,squared=sq),rPNrad(17,m,squared=sq))
        stopifnot(identical(a,b),identical(.Random.seed,end),all(a>0),all(is.finite(a)))
    }
}
cat("Radial support, Jacobian, representation, and stream checks passed.\n")
a <- .Random.seed
fw <- function(...) rPNrad(...)
for (e in as.list(expression(dPNrad(1,g,x=,model=),rPNrad(1,g,n=,model=),
                             dPNrad(1,g,log=),fw(1,g,squared=),
                             fw(1,g,n=,model=)))) {
    stopifnot(inherits(tryCatch(eval(e),error=identity),"error"),identical(a,.Random.seed))
}
concentrated <- pn_model(list(mu=c(0,0),Omega=diag(2),family="student",shape=c(a="1e4096")))
stopifnot(dPNrad(0,concentrated,squared=TRUE,log=TRUE)==-log(2),
          abs(dPNrad(1,concentrated)-exp(-.5))<1e-15)
fw0 <- function(...) rPN(...)
for (e in as.list(expression(fw0(1,g,n=,model=), rPN(1,g,return_log_density=),
    dPN(1,g,x=), prabhakar_cm(1,1,1,1,beta=),pn_model(g,spec=),
    momentPN(1,g,target="R",order=),estimatePN(1:100,x=)))) {
    stopifnot(inherits(tryCatch(eval(e),error=identity),"error"),identical(a,.Random.seed))
}
