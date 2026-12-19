library(PrabhakaR)
searchPN <- utils::getFromNamespace("searchPN", "PrabhakaR")
allocatePN <- utils::getFromNamespace("allocatePN", "PrabhakaR")
options(warn=2L,warnPartialMatchDollar=TRUE)
reject <- function(expr) stopifnot(inherits(tryCatch(force(expr),PN_error=identity),"PN_error"))
m <- list(mu=0,Omega=1,family="student",shape=c(a=2))
x <- -3:3
for (b in list(-1L,NA_real_,Inf,NaN,1.2,TRUE,"1",c(0,1),1e6+1,matrix(1)))
    reject(allocatePN(x,m,budget=b))
for (s in list("a","random",c("adaptive","balanced"),NA_character_,1L))
    reject(allocatePN(x,m,strategy=s))
reject(allocatePN(x,m,bud=2))
reject(allocatePN(x,m,auto=64L))
reject(allocatePN(x,m,starts=list(initial=m),budget=0))
reject(allocatePN(x,m,starts=list(bad=within(m,shape<-c(a=1))),budget=0))
reject(allocatePN(x,m,scope="bounded",bounds=list(a=c(.5,1))))
reject(allocatePN(x,list(mu=0,Omega=1,family="gaussian")))
z <- allocatePN(x,m,auto=0L,budget=1e6)
stopifnot(z$spent==0L,z$remaining==1e6,z$protection=="retained",z$ranking=="single",
          !nrow(z$allocation),identical(z$fits,searchPN(x,m,auto=0L)$fits))
for (s in list(allocatePN(x,m,scope="unrestricted"),allocatePN(1:1,m),
               allocatePN(c(-1,0,0,1),within(m,shape<-c(a=.5))))) {
    stopifnot(s$status %in% c("unbounded","undetermined"),!length(s$fits),
              !nrow(s$work),s$spent==0L,is.null(s$evaluation),is.null(s$model),
              s$protection=="unavailable",!s$global_optimality_certified)
}
# Two nearly indistinguishable points, with exact rational product ordering.
q <- within(m,mu<-2^-26)
Q <- gmp::as.bigq
P <- function(t) prod(4L+(Q(x)-Q(t))^2L)
stopifnot(P(q$mu)>P(m$mu))
z <- allocatePN(x,m,starts=list(nearby=q),auto=0L,max_iter=0L,polish=0L)
stopifnot(z$protection=="retained",z$selected=="initial",
          !z$strict_best_among_returned_points,z$ranking=="overlap")
cat("Allocation input guards, suppression and strict replacement checks passed.\n")
