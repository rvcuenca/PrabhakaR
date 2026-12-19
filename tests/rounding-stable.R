library(PrabhakaR)
options(warn = 2)
student <- function(a) pn_model(list(mu=0,Omega=1,family="student",shape=c(a=a)))
reentry <- function(a, e) {
    z <- summary(student(a), eta=e)$statistical
    stopifnot(z$status=="complete")
    v <- z[c("mu","nu","C_eta","kappa_eta","D_eta","eta")]
    before <- getOption("flint.prec")
    m <- pn_model(v)
    stopifnot(m$family=="student",!m$conversion$snapped,identical(before,getOption("flint.prec")))
    if (e==1) stopifnot(z$kappa_eta==3/(a-2))
    v$kappa_eta <- v$kappa_eta * (1+2^-50)
    stopifnot(inherits(try(pn_model(v),silent=TRUE),"try-error"),
              identical(before,getOption("flint.prec")))
}
for (a in c(2.125,2.25,2.3125,12,17,35)) reentry(a,1)
for (e in c(.5,.1,1e-27,1e-85,1e-150)) reentry(3,e)
# The exact T moment is one at orders 0 and 1. Strict Jensen gives
# the signs on both sides of those orders, even near deterministic T.
b <- pn_model(list(mu=0,Omega=1,family="beta",shape=c(a="1",delta="1e-50")))
for (mode in c("auto","double","mpfr")) {
    z <- momentPN(c(-1,-.5,0,.5,1,2),b,target="T",log=TRUE,
                  precision=mode,diagnostics=TRUE)
    stopifnot(z$status[1]=="divergent",all(z$status[-1]=="certified"),
              all(z$value[c(3L,5L)]==0),all(z$abs_error[c(3L,5L)]==0),
              all(z$value[c(2L,6L)]>z$abs_error[c(2L,6L)]),
              z$value[4L] < -z$abs_error[4L])
}
z <- momentPN(c(.5,0,1), b,target="T",log=TRUE,diagnostics=TRUE,
              control=list(precision_max=128L))
stopifnot(z$status[1]=="unresolved",is.na(z$value[1]),is.na(z$abs_error[1]),
          all(z$status[-1]=="certified"),all(z$value[-1]==0))
cat("Student rounding, inverse rejection, Jensen signs and exact identities passed.\n")
