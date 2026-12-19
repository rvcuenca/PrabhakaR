library(PrabhakaR)
allocatePN <- utils::getFromNamespace("allocatePN", "PrabhakaR")
options(warn=2L,warnPartialMatchDollar=TRUE,warnPartialMatchArgs=TRUE)
m <- function(u) list(mu=u,Omega=1,family="student",shape=c(a=2))
x <- -3:3
s <- list(left=m(-1),right=m(2),remote=m(13))
run <- function(b,cap=8L,n=1L,v="sequential",...) allocatePN(
    x,m(.5),auto=1L,max_iter=n,starts=s,polish=1L,budget=b,strategy=v,
    split="protected",finish=list(calls=cap,steps=2L),...)
check <- function(z) {
    f <- z$finish
    g <- z$split
    stopifnot(z$spent==z$exploration_spent+f$spent,
        z$spent==sum(z$work$units[-1L])+f$spent,z$spent+z$remaining==z$budget,
        z$remaining>=0L,f$spent==length(f$receipts),f$spent<=f$calls,
        f$calls==g$allocated,g$allocated>=g$floor,
        g$allocated+g$released==g$maximum,
        g$shortfall==max(0L,g$required-z$budget),
        g$floor_shortfall==max(0L,g$required-g$maximum+g$floor-z$budget),
        !f$global_optimality_certified,!z$global_optimality_certified)
    for (step in f$accepted)
        stopifnot(gmp::as.bigq(step$upper)<gmp::as.bigq(step$previous_lower))
}
stopifnot(inherits(tryCatch(allocatePN(x,m(1),split="protected"),
                            PN_error=identity),"PN_error"))
for (strategy in c("sequential","adaptive","balanced","progress")) {
    z <- run(20L,v=strategy)
    check(z)
    g <- z$split
    stopifnot(g$required==20L,g$allocated==8L,g$floor==6L,g$complete,
        identical(g$coverage$start,c(names(s),"auto1")),
        all(g$coverage$first_turn),all(g$coverage$priced),
        sum(z$allocation$action=="start")==4L,
        sum(z$allocation$action=="iteration")==4L,
        !any(z$allocation$action=="polish"))
    t <- run(18L,v=strategy)
    check(t)
    stopifnot(t$split$complete,t$split$allocated==6L,t$split$released==2L)
}
# The budget below pays for a posterior and geometry but leaves
# insufficient room for both sides of the first shape poll.
z <- allocatePN(x,m(.5),auto=0L,starts=s[1L],max_iter=1L,polish=0L,
    scope="bounded",bounds=list(a=c(1,4)),budget=4L,split="protected",
    finish=list(calls=0L))
check(z)
stopifnot(z$fits$left$iterations==1L,z$split$required==5L,
    !z$split$complete,z$split$coverage$reason=="interrupted")
for (b in c(0L,1L,6L,8L,10L,12L,17L,30L,40L)) {
    z <- run(b,min(b,8L))
    check(z)
    stopifnot(z$split$complete==(b>=18L))
    if (b>20L) stopifnot(which(z$allocation$action=="polish")[1L]==9L)
}
z <- run(12L,n=0L)
check(z)
stopifnot(z$split$complete,z$split$required==12L,
          all(z$split$coverage$priced),!any(z$split$coverage$first_turn))
z <- run(20L,cpu_seconds=0)
check(z)
stopifnot(z$cpu$stopped,z$spent==0L,!z$split$complete,z$split$shortfall==0L,
          !any(z$split$coverage$priced))
z <- run(20L,scope="unrestricted")
check(z)
stopifnot(z$status=="unbounded",z$spent==0L,!z$split$complete,
          all(z$split$coverage$reason=="not_attained"))
z <- allocatePN(x,m(1),auto=0L,split="protected",finish=list(calls=12L))
check(z)
stopifnot(z$split$complete,!nrow(z$split$coverage),z$split$required==12L)
cat("Protected coverage, partial polls, reserve, clock and accounting passed.\n")
