library(PrabhakaR)
options(warn=2L,warnPartialMatchDollar=TRUE)
Q <- gmp::as.bigq
set.seed(210367L)
before <- .Random.seed
g <- list(mu=0,Omega=1,family="gaussian")
f <- fitPN(-6:6,g)
stopifnot(f$status=="exact_mle",f$global_optimality_certified,
          f$exact$mu=="0",f$exact$Omega=="14",f$evaluation$status=="certified")
f <- fitPN(c(1:11,100),g)
stopifnot(f$status=="rounded_mle",!f$global_optimality_certified,
          f$exact$Omega=="24629/36",abs(f$evaluation$value-56.1962281041022)<1e-10)
f <- fitPN(c(0,2^-1074),g)
stopifnot(f$status=="exact_only",is.null(f$model),!f$global_optimality_certified)
stopifnot(fitPN(rep(1,25L),g)$status=="unbounded")
s <- list(mu=0,Omega=1,family="student",shape=c(a=2))
f <- fitPN(1:5,s,max_iter=0L)
stopifnot(f$iterations==0L,identical(f$iterations,0L),nrow(f$trace)==1L,
          identical(f$model,pn_model(s)),f$reason=="iteration_limit")
f <- fitPN(1:5,s,max_iter=2L,tol="1e-35")
t <- f$trace
stopifnot(nrow(t)==3L,all(Q(t$nll)-Q(t$abs_error)<=Q(t$lower)),
          all(Q(t$nll)+Q(t$abs_error)>=Q(t$upper)),
          all(Q(t$upper[-1L])<Q(t$lower[-3L])),
          methods::is(f$evaluation$value,"mpfr"),
          f$evaluation$abs_error<=1e-35, !f$global_optimality_certified)
for (fam in c("student","linked","beta","ordinary")) {
    sh <- switch(fam,student=c(a="3/2"),linked=c(a="3/2",c="1/3"),
                 beta=c(a="3/2",delta="1"),
                 ordinary=c(a="3/2",alpha="1/2",delta="1"))
    m <- list(mu=0,Omega=1,family=fam,shape=sh)
    X <- data.frame(u=(-3:3)/2)
    z <- fitPN(X,m,scope="unrestricted")
    stopifnot(z$status=="unbounded",is.null(z$model),z$evaluations==0L,
              !z$global_optimality_certified)
    w <- pn_model(list(mu=0,Omega=1,family=fam,shape=z$existence$witness$shape))
    stopifnot(fitPN(X,w)$status=="unbounded")
    z <- fitPN(X,m,scope="bounded",bounds=list(a=c(1,2)),max_iter=2L)
    stopifnot(z$existence$status=="attained",z$evaluation$status=="certified",
              identical(z$model$variables,"u"),z$iterations<=2L,
              !z$global_optimality_certified)
    fixed <- fitPN(X,m,max_iter=1L)
    stopifnot(identical(fixed$model$shape,sh),fixed$evaluation$status=="certified")
}
# No equality shortcut, no tracing across an unbounded subproblem.
x <- c(0,0,1,2)
for (a in c("499999999999999999999/1000000000000000000000","1/2",
            "500000000000000000001/1000000000000000000000")) {
    m <- s
    m$shape <- c(a=a)
    z <- fitPN(x,m,max_iter=1L)
    if (a=="1/2") stopifnot(z$status=="undetermined",is.null(z$model))
    else if (startsWith(a,"4")) stopifnot(z$status=="unbounded")
    else stopifnot(z$existence$status=="attained")
}
reject <- function(expr) stopifnot(inherits(tryCatch(force(expr),PN_error=identity),"PN_error"))
reject(fitPN(1:5,s,max_iter=NA_real_))
reject(fitPN(1:5,s,max_flats=1.5))
reject(fitPN(1:5,s,scope="bounded",bounds=list(a=c(1,2),a=c(1,4))))
reject(fitPN(1:5,s,scope="bounded",bounds=list(a=c(3,4))))
reject(fitPN(1:5,s,bounds=list(a=c(1,4))))
reject(fitPN(1:5,g,scope="bounded",bounds=list(a=c(1,2))))
reject(fitPN(1:5,s,scope="unrestricted",tol=0))
reject(fitPN(c(1,NA),s))
reject(fitPN(matrix(1:4,2),s))
reject(fitPN(1:5,s,scope="f"))
reject(fitPN(1:5,s,max_i=2L))
stopifnot(identical(.Random.seed,before))
cat("Public likelihood fitting checks passed.\n")
