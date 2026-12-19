library(PrabhakaR)
completeJointPN <- utils::getFromNamespace("completeJointPN", "PrabhakaR")
pointCompletePN <- utils::getFromNamespace("pointCompletePN", "PrabhakaR")
q <- gmp::as.bigq
set.seed(49855L)
x <- matrix(rnorm(40),20L)
z <- completeJointPN(x,steps=12L,epsilon="1/10000",accelerate=TRUE,fast_seconds=1e-10)
stopifnot(verifyCompletePN(x,z),is.null(z$seed),z$dimensions[2L]==5L,
          z$chart=="cholesky",z$allowance=="0")
y <- matrix(rnorm(35),7L)
w <- completeJointPN(y,steps=8L)
stopifnot(w$chart=="group",w$dimensions[2L]==7L,verifyCompletePN(y,w))
x <- c(0,0,1,2)
a <- completeJointPN(x,steps=5L)
stopifnot(a$global_optimality_certified,verifyCompletePN(x,a))
# This additional case retains the original two-stage restart challenge.
x <- c(0,0,1,20)
a <- completeJointPN(x,steps=5L)
b <- completeJointPN(x,checkpoint=a,steps=9L,epsilon="1/1000000000")
stopifnot(verifyCompletePN(x,b),b$stages==2L,q(b$allowance)<=q(b$target)/8L,
          q(b$lower)>=q(a$lower),q(b$upper)<=q(a$upper),q(b$gap)==q(b$upper)-q(b$lower))
x <- c(0,0,1,1.01)
a <- completeJointPN(x,steps=1L)
stopifnot(a$geometry$status=="critical",verifyCompletePN(x,a),a$global_value_certified)
X <- rbind(diag(2),-diag(2))
X[1,1] <- X[1,1]+1/512
e <- paste0("1/1",strrep("0",100L))
a <- completeJointPN(X,epsilon=e)
stopifnot(!a$geometry$balanced,a$global_optimality_certified,verifyCompletePN(X,a),
          a$global_value_certified,q(a$gap)<=q(e))
x <- c(-2,-1,0,1,14)
z <- completeJointPN(x,steps=8L)
stopifnot(verifyCompletePN(x,z),is.list(pointCompletePN(z)))
