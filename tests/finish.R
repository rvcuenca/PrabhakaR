library(PrabhakaR)
searchPN <- utils::getFromNamespace("searchPN", "PrabhakaR")
allocatePN <- utils::getFromNamespace("allocatePN", "PrabhakaR")
options(warn=2L,warnPartialMatchDollar=TRUE)
Q <- gmp::as.bigq
x <- -3:3
m <- list(mu=0,Omega=1,family="student",shape=c(a=2))
near <- within(m,mu <- 2^-29)
prodq <- function(t) prod(4L+(Q(x)-Q(t))^2L)
stopifnot(prodq(near$mu)>prodq(0))
run <- function(b,cap=2L,time=NULL) allocatePN(x,near,starts=list(best=m),
    auto=0L,max_iter=0L,polish=0L,budget=b,cpu_seconds=time,
    finish=list(calls=cap,steps=0L))
z <- run(6L)
f <- z$finish
stopifnot(z$selected=="initial",z$ranking=="overlap",
          f$selected=="best",f$ranking=="strict",f$spent==2L,
          f$strict_best_among_returned_points,!f$global_optimality_certified,
          Q(f$bounds$upper[2L])<Q(f$bounds$lower[1L]),
          z$spent==sum(z$allocation$units)+f$spent,z$spent+z$remaining==6L,
          identical(f$model,z$fits$best$model),identical(attr(f$evaluation,"model"),f$model))
stopifnot(run(6L,0L)$finish$selected=="initial",run(6L,time=0)$spent==0L,
          run(2L)$finish$ranking=="partial")
tie <- searchPN(x,m,starts=list(same=m),auto=0L,max_iter=0L,polish=0L,
                finish=list(calls=15L,steps=0L))$finish
stopifnot(tie$ranking=="overlap",tie$spent==6L,length(tie$contenders)==2L)
for (bad in list(TRUE,list(),list(3),list(cal=1),list(calls=1.5),list(calls=-1),
    list(calls=1,calls=1),list(calls=1,target=NA),list(calls=2,steps=33),
    list(calls=1,tar=0),list(calls=1,target=Inf),list(calls=3))) {
    stopifnot(inherits(tryCatch(allocatePN(x,m,budget=2L,finish=bad),
        PN_error=identity),"PN_error"))
}
none <- searchPN(x,m,scope="unrestricted",finish=list(calls=16L))
stopifnot(none$status=="unbounded",none$finish$spent==0L,is.null(none$finish$model))
X <- rbind(diag(2),-diag(2))
a <- list(mu=c(0,0),Omega=diag(2)/2,family="student",shape=c(a=1))
u <- searchPN(X,a,scope="bounded",bounds=list(a=c(1,2)),auto=0L,
    max_iter=0L,polish=0L,finish=list(calls=10L))$finish
stopifnot(u$model$shape[["a"]]==2,u$optimality$shape$condition=="satisfied",
          u$reason=="target",Q(u$optimality$residual_upper)<=Q(u$target))
v <- searchPN(x,within(m,mu <- 1.25),auto=0L,max_iter=0L,polish=0L,
              finish=list(calls=20L,steps=5L))$finish
stopifnot(v$steps>0L,v$spent<=20L,identical(v$model,v$receipts[[v$spent]]$model),
          identical(v$optimality,v$receipts[[v$spent]]$report))
for (s in v$accepted) stopifnot(Q(s$upper)<Q(s$previous_lower))
cat("Precision ranking, budgets, tie, malformed inputs, screen and descent passed.\n")
