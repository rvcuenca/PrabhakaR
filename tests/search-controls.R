library(PrabhakaR)
searchPN <- utils::getFromNamespace("searchPN", "PrabhakaR")
options(warn=2L,warnPartialMatchDollar=TRUE)
m <- list(mu=0,Omega=2,family="linked",shape=c(a=1,c=1/4))
other <- list(mu=1,Omega=1,family="linked",shape=list(k="4",a="1"))
z <- searchPN(data.frame(Y=-3:3),m,auto=0L,starts=list(copy=m,other=other),
              max_iter=0L,polish=0L)
stopifnot(z$status=="candidate",!z$global_optimality_certified,
          identical(z$fits$initial$model$variables,"Y"),
          identical(z$comparison$upper[1L],z$comparison$upper[2L]))
# A partial ranking cannot produce a strict winner.
bad <- list(status="unresolved",reason="construction_limit")
ranker <- getFromNamespace(".sp_rank","PrabhakaR")
r <- ranker(list(a=z$fits$initial,b=bad))
stopifnot(r$ranking=="partial",r$selected=="a",!r$strict_best_among_returned_points,
          r$comparison$comparison[2L]=="unresolved",is.na(r$comparison$lower[2L]))
r <- ranker(list(a=bad,b=bad))
stopifnot(is.null(r$selected),r$ranking=="no_candidate",!r$strict_best_among_returned_points)
reject <- function(expr) stopifnot(inherits(tryCatch(force(expr),PN_error=identity),"PN_error"))
reject(searchPN(1:6,m,auto=64L))
reject(searchPN(1:6,m,starts=list(x=m),auto=63L))
reject(searchPN(1:6,m,starts=list(auto12=m)))
reject(searchPN(1:6,m,polish=21L))
reject(searchPN(1:6,m,starts=list(named=within(other,names(mu)<-"Y"))))
reject(searchPN(1:6,m,starts=list(test=other),scope="bounded",bounds=list(a=c(1,2))))
reject(searchPN(1:6,list(mu=0,Omega=1,family="gaussian")))
reject(searchPN(1:6,m,scope="bounded",bounds=list(a=c(1,4))))
reject(searchPN(1:6,m,starts=structure(list(m),names=" ")))
reject(searchPN(1:6,m,auto=1.2))
reject(searchPN(1:6,m,aut=1L))
# No inference after rank failure, equality or an unrestricted screen.
s <- list(mu=0,Omega=1,family="student",shape=c(a=0.5))
for (x in list(rep(0,4L),c(0,0,1,2))) {
    z <- searchPN(x,s)
    stopifnot(is.null(z$model),!length(z$fits),is.null(z$optimality),
              z$status==if (max(x)==0) "unbounded" else "undetermined")
}
stopifnot(searchPN(-2:2,m,scope="unrestricted")$status=="unbounded")
cat("Search input, suppression and incomplete ranking checks passed.\n")
