library(PrabhakaR)
completeJointPN <- utils::getFromNamespace("completeJointPN", "PrabhakaR")
pointCompletePN <- utils::getFromNamespace("pointCompletePN", "PrabhakaR")
Q <- gmp::as.bigq
reject <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
X <- rbind(diag(2),-diag(2))
colnames(X) <- c("u","v")
e <- paste0("1/1",strrep("0",100))
g <- fitJointPN(X,steps=0L,epsilon=e,reprice=TRUE)
z <- g$checkpoint
stopifnot(identical(g$point,pointCompletePN(z)),g$replay,g$global_optimality_certified,
          !g$global_value_certified,identical(g$status,"open_gap"),
          identical(g$display$Omega,structure(diag(2)/2,dimnames=list(colnames(X),colnames(X)))),
          identical(summary(g),g$summary),identical(z,completeJointPN(X,steps=0L,epsilon=e)),
          verifyCompletePN(X,z,epsilon=e),!verifyCompletePN(X,z,epsilon="1/100"),
          identical(z$target,completeJointPN(X,checkpoint=z,steps=0L)$target))
c1 <- fitJointPN(X,checkpoint=z,steps=0L)
c2 <- fitJointPN(X,checkpoint=z,steps=0L,epsilon="0.0100",reprice=TRUE)
stopifnot(c1$target==e,!c1$target_changed,!c1$global_value_certified,
          c2$target_changed,identical(c2$previous_target,e),c2$target=="1/100",
          c2$rounded$target_proved,c2$global_value_certified,
          identical(c1$gap,c2$gap),identical(c1$point,c2$point))
deferred <- fitJointPN(X,steps=0L,verify=FALSE)
b <- fitJointPN(X,checkpoint=deferred$checkpoint,inspect=TRUE,epsilon="1/100")
stopifnot(is.na(deferred$replay),is.null(deferred$point),deferred$status=="unverified",
          is.na(deferred$global_value_certified),b$replay,
          identical(deferred$checkpoint,b$checkpoint),b$global_value_certified)
reject(fitJointPN(X,checkpoint=z,inspect=TRUE,epsilon="1/10"))
reject(fitJointPN(X,checkpoint=z,steps=0L,inspect=TRUE))
reject(fitJointPN(X,verify=FALSE,reprice=TRUE))
reject(fitJointPN(X,checkpoint=g))
reject(fitJointPN(X[4:1,],checkpoint=z))
reject(fitJointPN(X,steps=matrix(0L)))
reject(fitJointPN(X,steps=quote(2+2)))
reject(fitJointPN(X,adaptive=NULL))
reject(fitJointPN(X,stationary=NULL))
reject(fitJointPN(X,epsilon=.01))
reject(fitJointPN(X,epsilon="0"))
reject(fitJointPN(X,epsilon="1e-2"))
reject(fitJointPN(X,epsilon="1/0"))
reject(fitJointPN(X,verify=matrix(TRUE)))
reject(fitJointPN(X,replay_seconds=Inf))
reject(fitJointPN(X,fast_seconds=matrix(1)))
reject(verifyCompletePN(X,z,epsilon="1/0"))
edited <- g
edited$claim <- "changed"
reject(summary(edited))
reject(print(edited))
damage <- z
damage$status <- "value_certified"
v <- fitJointPN(X,checkpoint=damage,inspect=TRUE)
stopifnot(!v$replay,v$status=="unverified",is.null(v$point),is.na(v$global_value_certified),
          identical(v$checkpoint,damage),is.na(v$summary$events))
# A matching checksum cannot validate a malformed schedule.
digest <- utils::getFromNamespace(".tree_digest","PrabhakaR")
bad <- function(a) {
    a$checksum <- digest(a)
    stopifnot(!verifyCompletePN(X,a))
    reject(completeJointPN(X,checkpoint=a,steps=0L))
}
a <- z
a$target <- "1/100"
bad(a)
for(k in list(-1L,NA_integer_,0.5,NULL,Inf,matrix(0L),TRUE,"1")) {
    a <- z
    a$batches[[1]]$steps <- k
    bad(a)
}
for(t in c("0","-1","1/0","0/0","01/10")) {
    a <- z
    a$batches[[1]]$target <- a$target <- t
    bad(a)
}
x <- c(0,0,1,20)
a <- fitJointPN(x,steps=0L,reprice=TRUE,epsilon="1/1000")
stopifnot(a$replay,a$attainment=="undetermined",a$summary$repeated_rows_after_first==1L,
          a$geometry=="critical",a$point$family=="student",a$status=="open_gap",
          Q(a$upper)-Q(a$lower)==Q(a$gap),a$rounded$status=="point_evaluated")
u <- fitJointPN(c(0,0,0,1),steps=0L)
stopifnot(u$replay,u$status=="unbounded",is.null(u$point),is.null(u$gap),
          !u$global_value_certified,!u$global_optimality_certified)
k <- fitJointPN(c(0,1),steps=0L)
stopifnot(k$replay,k$geometry=="critical",k$global_optimality_certified,
          k$attainment=="attained")
extreme <- fitJointPN(c(0,2^-600),steps=0L,reprice=TRUE)
stopifnot(extreme$replay,extreme$global_optimality_certified,!is.null(extreme$point),
          !is.null(extreme$display_warning),extreme$rounded$status=="conversion_failed")
