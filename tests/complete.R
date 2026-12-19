library(PrabhakaR)
completeJointPN <- utils::getFromNamespace("completeJointPN", "PrabhakaR")
pointCompletePN <- utils::getFromNamespace("pointCompletePN", "PrabhakaR")
q <- gmp::as.bigq
X <- rbind(diag(2),-diag(2))
e <- paste0("1/1",strrep("0",100L))
z <- completeJointPN(X,epsilon=e,steps=16L)
stopifnot(z$global_optimality_certified,z$global_value_certified,
          q(z$gap)<=q(e),q(z$upper)-q(z$lower)==q(z$gap),
          verifyCompletePN(X,z),pointCompletePN(z)$Omega[1,1]=="1/2")
X[1,1] <- 1+1/16
v <- completeJointPN(X,steps=0L)
stopifnot(!v$global_optimality_certified,v$global_value_certified,
          !verifyCompletePN(X,z),verifyCompletePN(X,v))
x <- c(0,0,1,2)
w <- completeJointPN(x,steps=6L)
u <- completeJointPN(x,steps=8L,checkpoint=w)
stopifnot(u$geometry$status=="critical",verifyCompletePN(x,u),
          q(u$gap)<=q(w$gap),!verifyCompletePN(rev(x),u))
u$lower <- "0"
stopifnot(!verifyCompletePN(x,u))
x <- c(0,0,0,1)
v <- completeJointPN(x)
stopifnot(v$status=="unbounded",is.null(pointCompletePN(v)),verifyCompletePN(x,v))
x <- c(-2,-1,0,1,14)
v <- completeJointPN(x,steps=32L)
stopifnot(verifyCompletePN(x,v),v$priced!="0")
