library(PrabhakaR)
completeJointPN <- utils::getFromNamespace("completeJointPN", "PrabhakaR")
pointCompletePN <- utils::getFromNamespace("pointCompletePN", "PrabhakaR")
q <- gmp::as.bigq
for(x in list(c(0,0,1,2),c(0,0,1,1.5),0:3)){
    z <- completeJointPN(x,steps=0L)
    stopifnot(z$global_optimality_certified, z$global_value_certified,
              z$events=="0",verifyCompletePN(x,z),pointCompletePN(z)$family=="gaussian")
}
set.seed(99051)
for(X in list(matrix(rnorm(27L),9L),matrix(rnorm(150L),30L),c(0,0,1,20))){
    a <- completeJointPN(X,steps=7L)
    b <- completeJointPN(X,checkpoint=unserialize(serialize(a,NULL)),steps=26L)
    c <- completeJointPN(X,steps=33L)
    stopifnot(identical(b$engine,"adaptive-9037-v1"),verifyCompletePN(X,b),
              q(b$upper)<=q(a$upper),q(b$lower)>=q(a$lower),
              identical(b$gap,c$gap),identical(b$work,c$work),
              b$path_used<=b$path_limit,length(b$queue)<=2048L)
    b$work[1L] <- b$work[1L]+1
    stopifnot(!verifyCompletePN(X,b))
}
# A wide target may close on the initial envelope without a live cover.
x <- c(-2,-1,0,1,14)
a <- completeJointPN(x,epsilon="1000",steps=0L)
stopifnot(a$chart=="pending",a$global_value_certified,verifyCompletePN(x,a),
          q(a$lower)<q(a$gaussian_lower),!a$global_optimality_certified)
b <- completeJointPN(x,checkpoint=a,epsilon="1/10000",steps=6L)
stopifnot(b$chart!="pending",verifyCompletePN(x,b))
