library(PrabhakaR)
searchPN <- utils::getFromNamespace("searchPN", "PrabhakaR")
allocatePN <- utils::getFromNamespace("allocatePN", "PrabhakaR")
options(warn=2L,warnPartialMatchDollar=TRUE)
x <- c(-259:-256,256:259)/32
p <- list(mu=0,Omega=64,family="student",shape=c(a=.15))
Q <- gmp::as.bigq
base <- searchPN(x,p,auto=0L,max_iter=4L,polish=1L)
last <- Q(base$comparison$upper)
for (k in c(0L,1L,3L,12L,21L,24L,29L,32L,35L,40L,43L,50L,61L,90L)) {
    run <- function(...) allocatePN(x,p,auto=4L,max_iter=4L,polish=1L,budget=k,
                                     strategy="progress",...)
    z <- run()
    t <- run(cpu_seconds=3600)
    stopifnot(!t$cpu$stopped,t$cpu$used>=0,!is.null(t$cpu$limit))
    t$cpu <- NULL
    current <- Q(z$comparison$upper[z$comparison$start==z$selected])
    stopifnot(identical(t,z),identical(z$fits$initial,base$fits$initial),
              current<=last,z$spent<=k,z$spent==sum(z$allocation$units),
              z$spent==sum(z$work$units[-1L]),!z$global_optimality_certified)
    last <- current
}
zero <- allocatePN(x,p,cpu_seconds=0,budget=10000L)
stopifnot(zero$cpu$stopped,zero$spent==0L,zero$remaining==10000L,
          identical(zero$selected,"initial"),!nrow(zero$allocation))
for (v in list(NA_real_,-.1,Inf,"5",TRUE,c(0,1),matrix(1))) {
    e <- tryCatch(allocatePN(x,p,cpu_seconds=v),PN_error=identity)
    stopifnot(inherits(e,"PN_error"),e$status=="INVALID_INPUT")
}
cat("CPU gate and 13 progress cap comparisons passed.\n")
