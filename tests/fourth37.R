library(PrabhakaR)
completeJointPN <- utils::getFromNamespace("completeJointPN", "PrabhakaR")
q <- gmp::as.bigq
native <- utils::getFromNamespace("native_complete32","PrabhakaR")
R <- q(2L)^(-34L)
M <- 4L*q(2L)^42L
r <- list(n=4L,d=1L,bits=256L,level=0L,cubic35=TRUE,quartic37=TRUE,
          critical37=FALSE,family=1L,chart33=FALSE,count=rep(1L,4L),
          Y35=c("-2","-1/2","1/2","2"),jac="1",radius35=as.character(R),
          lip35=as.character(M),norm35="1",lo=c("1/2","0","1"),
          hi=c("1/2",as.character(R/2L),"1"))
a <- native(r)
stopifnot(identical(a$exclude,FALSE),a$passes>0L,q(a$ub)>=q(a$lb),
          q(a$ub)-q(a$lb)<300000L*M*R^4L)
r$lo <- r$hi <- c("1/2","1","1")
stopifnot(isTRUE(native(r)$exclude))
r$critical37 <- r$chart33 <- TRUE
r$count <- c(2L,2L)
r$Y35 <- c("-1","1")
a <- native(r)
stopifnot(identical(a$exclude,FALSE),a$passes>0L,q(a$ub)>=q(a$lb))
X <- c(0,0,1,20)
z <- completeJointPN(X,steps=12L)
stopifnot(verifyCompletePN(X,z),z$work["packets"]>0L,z$work["geometry"]==0L,
          z$path_limit==min(z$chart_limits37))
