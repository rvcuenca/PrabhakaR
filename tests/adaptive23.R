library(PrabhakaR)
allocatePN <- utils::getFromNamespace("allocatePN", "PrabhakaR")
options(warn=2L,warnPartialMatchDollar=TRUE)
m <- function(u) list(mu=u,Omega=1,family="student",shape=c(a=2))
x <- -3:3
s <- list(left=m(-1),right=m(2),remote=m(15),best=m(0))
run <- function(b,cap,...) allocatePN(x,m(.5),auto=0L,max_iter=0L,
    starts=s,polish=0L,budget=b,finish=list(calls=cap,steps=0L),...)
for (bad in list(NULL,"a","Adaptive",character(),"",factor("adaptive"),
                 NA_character_,matrix("fixed"),c("adaptive","fixed"),1L)) {
    stopifnot(inherits(tryCatch(run(8L,4L,split=bad),PN_error=identity),"PN_error"))
}
stopifnot(inherits(tryCatch(allocatePN(x,m(1),split="adaptive"),
                PN_error=identity),"PN_error"),
          identical(run(8L,6L),run(8L,6L,split="fixed")))
z <- run(5L,4L,split="adaptive")
stopifnot(z$selected=="best",z$finish$selected=="best",
    z$split$allocated==1L,z$spent==4L,z$split$released==3L,
    run(5L,4L)$selected=="initial",z$protection=="improved",
    identical(z$allocation$start,names(s)))
for (cap in 0:9) {
    y <- run(cap,cap,split="adaptive")
    stopifnot(y$spent<=cap,y$spent+y$remaining==cap,
        y$finish$spent<=y$split$allocated,y$split$allocated+y$split$released==cap,
        y$spent==sum(y$work$units[-1L])+y$finish$spent,
        sum(y$comparison$status=="candidate")==1L+min(4L,cap))
}
a <- allocatePN(x,m(1),auto=0L,max_iter=2L,starts=s,polish=0L,budget=28L,
                split="adaptive",finish=list(calls=12L))
stopifnot(a$allocation$start[5L]=="remote",a$spent<=28L,
          !a$global_optimality_certified,!a$finish$global_optimality_certified)
for (v in a$finish$accepted) stopifnot(gmp::as.bigq(v$upper)<gmp::as.bigq(v$previous_lower))
stopifnot(run(6L,5L,split="adaptive",cpu_seconds=0)$spent==0L)
z <- allocatePN(x,m(1),scope="unrestricted",split="adaptive",finish=list(calls=9L))
stopifnot(z$status=="unbounded",z$spent==0L,is.null(z$finish$model))
cat("Adaptive coverage, protected selection, input guards and accounting passed.\n")
