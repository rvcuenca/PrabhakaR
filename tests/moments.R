library(PrabhakaR)
options(warn=2)
# Independent scalar check for the returned MPFR numbers.
read_scalar <- function(x) {
    stopifnot(methods::is(x,"mpfr"),length(x)==1L,is.finite(x))
    if (x==0L) gmp::as.bigq(0L) else Rmpfr::.mpfr2bigq(x)
}
g <- pn_model(list(mu=0, Omega=1, family="gaussian"))
s <- pn_model(list(mu=c(0,0), Omega=diag(2), family="student",shape=c(a=3)))
stopifnot(all(momentPN(c(-2,-1,0,1,2),s,target="S")==c(.5,.5,1,3,12)),
          all(momentPN(c(-1,0,1),s,target="T")==c(1.5,1,1)),
          all(momentPN(c(0,2,4),s,target="R")==c(1,3,36)),
          all(momentPN(c(-1,0,1,2,3),s,target="R2")==c(Inf,1,3,36,Inf)),
          all(momentPN(c(-.5,0,1,2),g,target="R2")==c(Inf,1,1,3)))
stopifnot(inherits(try(momentPN(0,s), silent=TRUE),"try-error"),
          inherits(try(momentPN(0,s,target="r"), silent=TRUE),"try-error"),
          inherits(try(momentPN(c("1","1/0"),g,target="S"), silent=TRUE),"try-error"))
m <- pn_model(list(mu=0,Omega=1,family="student",shape=c(a=1)))
f <- function(o) momentPN(o,m,target="S",log=TRUE,diagnostics=TRUE)
a <- f(-1+2^-53)
b <- f("-1")
stopifnot(a$status=="certified", b$status=="divergent",is.na(b$abs_error))
for (z in list(rbind(a,b),rbind(b,a))) {
    stopifnot(identical(f(z$order)$status,z$status),is.null(attr(z,"model")))
}
stopifnot(inherits(try(rbind(f(2^-1074),b),silent=TRUE),"try-error"))
for (prec in c("auto","double","mpfr")) {
    y <- momentPN(c(huge=200,zero=0,bad=-1),m,target="S",precision=prec,diagnostics=TRUE)
    stopifnot(y$exists[1], y$value[2]==1, is.infinite(y$value[3]),y$label[2]=="zero",
              y$status[1]==if(prec=="double") "unresolved" else "certified")
    if(prec!="double") {
        err <- abs(read_scalar(y$value[1])-gmp::as.bigq(gmp::factorialZ(200)))
        stopifnot(err<=read_scalar(y$abs_error[1]))
    }
    stopifnot(length(momentPN(numeric(),m,target="R",precision=prec))==0L)
}
cat("Power moments, endpoints, exact order binding and high precision passed.\n")
x <- pn_model(list(mu=0,Omega=1,family="student",shape=c(a=.1)))
eval_m <- function(v,prec="double") momentPN(v,x,target="T",precision=prec,log=TRUE,diagnostics=TRUE)
bin <- eval_m(-.1)
txt <- eval_m("-0.1")
mp <- eval_m(-.05,"mpfr")
for(z in list(rbind(rbind(bin,bin),txt),rbind(bin,rbind(bin,txt)),
              rbind(rbind(bin,mp),txt),rbind(rbind(bin,bin),mp))) {
    stopifnot(identical(eval_m(z$order)$status,z$status),
              is.null(attr(z,"model")),is.null(attr(z,"conversion")),
              !is.list(z$value) || methods::is(z$value,"mpfr"))
}
# Mixed types after a complete RDS roundtrip keep lossless binding.
w <- unserialize(serialize(rbind(bin,bin),NULL))
w1 <- rbind(w,mp)
stopifnot(methods::is(w1$value,"mpfr"), methods::is(w1$abs_error,"mpfr"),
          identical(eval_m(rbind(w,txt)$order)$status,c("divergent","divergent","certified")))
