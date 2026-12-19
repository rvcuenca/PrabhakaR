library(PrabhakaR)
searchPN <- utils::getFromNamespace("searchPN", "PrabhakaR")
allocatePN <- utils::getFromNamespace("allocatePN", "PrabhakaR")
options(warn=2L,warnPartialMatchDollar=TRUE)
Q <- gmp::as.bigq
x <- c(-259:-256,256:259)/32
m <- list(mu=0,Omega=64,family="student",shape=c(a=.15))
base <- searchPN(x,m,auto=0L)
set.seed(72016)
saved <- .Random.seed
# A fractional reserve had caused a regression between caps 6 and 7.
for (rule in c("adaptive","balanced","sequential")) {
    old <- NULL
    for (cap in c(0:10,13L,25L,40L,64L,151L,300L)) {
        z <- allocatePN(x,m,strategy=rule,budget=cap)
        r <- z$comparison
        j <- match(z$selected,r$start)
        u <- Q(r$upper[j])
        stopifnot(identical(saved,.Random.seed),identical(z$fits$initial,base$fits$initial),
                  identical(z$model,z$fits[[j]]$model),!z$global_optimality_certified,
                  z$spent<=cap,z$remaining==cap-z$spent,z$spent==sum(z$work$units[-1]),
                  all(z$work$scalar+z$work$derivative+z$work$posterior==z$work$units),
                  sum(z$allocation$units)==z$spent,all(cumsum(z$allocation$units)==z$allocation$used),
                  is.null(old) || u<=old)
        if (!cap) stopifnot(z$selected=="initial",all(r$status[-1]=="unvisited"),
                            z$ranking=="partial",!z$strict_best_among_returned_points)
        else stopifnot(z$protection=="improved",u<Q(r$lower[1]))
        if (cap>1L) stopifnot(!is.null(z$optimality))
        old <- u
    }
    stopifnot(u<Q("23104/1000"),z$remaining>0L)
}
# Full capacity must recover every completed polished path.
ref <- searchPN(x,m)
stopifnot(all(vapply(names(z$fits),function(k)
    identical(z$fits[[k]]$trace,ref$fits[[k]]$trace) &&
    identical(z$fits[[k]]$model,ref$fits[[k]]$model),TRUE)))
# Incomplete signed shape polls are exercised at every cutoff.
m <- list(mu=1,Omega=2,family="linked",shape=c(a=1,c=1/4))
b <- list(a=c(3/4,5/4),c=c(1/8,1/2))
previous <- NULL
for (cap in 0:15) {
    z <- allocatePN(-3:3,m,scope="bounded",bounds=b,max_iter=2L,
                    auto=1L,polish=1L,budget=cap)
    u <- Q(z$comparison$upper[match(z$selected,z$comparison$start)])
    stopifnot(z$spent<=cap,is.null(previous)||u<=previous)
    previous <- u
}
cat("Protected allocation, request accounting and continuation checks passed.\n")
