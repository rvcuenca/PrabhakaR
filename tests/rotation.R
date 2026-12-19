library(PrabhakaR)
allocatePN <- utils::getFromNamespace("allocatePN", "PrabhakaR")
options(warn=2L,warnPartialMatchDollar=TRUE,warnPartialMatchArgs=TRUE)
Q <- gmp::as.bigq
m <- function(u) list(mu=u,Omega=diag(.5,2L),family="student",shape=c(a=.5))
X <- cbind(c(-4:-1,1:4),c(1,-1,0,2,0,3,-1,2)/4)
base <- m(c(-2,0))
run <- function(n,...) allocatePN(X,base,starts=list(right=m(c(3,0))),auto=0L,
    budget=9L+n,finish=list(calls=6L,steps=2L),split="protected",max_iter=1L,
    polish=0L,rescue=n,...)
old <- run(0L)
stopifnot(is.null(old$rescue))
for (n in c(1L,2L,3L,9L,24L)) {
    z <- run(n)
    u <- z$rescue
    stopifnot(identical(z$finish,old$finish),u$calls==n,u$spent==length(u$receipts),
        u$spent<=n,z$budget==9L+n,z$remaining==z$budget-z$spent,z$remaining>=0L,
        z$spent==z$finish$spent+u$spent+sum(z$work$units[-1L]),
        z$split$required==z$budget,z$split$complete,z$split$shortfall==0L,
        identical(attr(u$evaluation,"model"),u$model),!u$global_optimality_certified)
    winner <- z$finish$model
    for (p in u$receipts) {
        if (p$action=="trial" && p$accepted) {
            stopifnot(Q(p$interval[2L])<Q(p$previous_lower))
            if (p$elected) {
                stopifnot(Q(p$interval[2L])<Q(p$incumbent_lower))
                winner <- p$model
            }
        }
    }
    stopifnot(identical(winner,u$model))
}
stopifnot(u$improved,length(u$seeds)==2L,
          identical(u$receipts[[u$spent]]$action,"assess"),
          identical(u$receipts[[u$spent]]$report,u$optimality))
y <- run(9L,cpu_seconds=0)
stopifnot(y$spent==0L,y$cpu$stopped,y$rescue$reason=="cpu_limit")
for (n in list(-1,NA,Inf,"12",1.5,257,TRUE,NULL,matrix(1))) {
    stopifnot(inherits(tryCatch(allocatePN(X,base,rescue=n,finish=list(calls=1L),
        budget=512L),PN_error=identity),"PN_error"))
}
stopifnot(inherits(tryCatch(allocatePN(X,base,rescue=1L),PN_error=identity),"PN_error"),
    inherits(tryCatch(allocatePN(X,base,rescue=1L,finish=list(calls=12L),budget=12L),
                      PN_error=identity),"PN_error"),
    inherits(tryCatch(run(2L,scope="bounded",bounds=list(a=c(.2,.7))),
                      PN_error=identity),"PN_error"))
z <- allocatePN(X*0,base,rescue=10L,finish=list(calls=4L))
stopifnot(z$status!="candidate",is.null(z$rescue$model),z$spent==0L)
cat("Student rescue reserve, clock, incumbent and receipt checks passed.\n")
