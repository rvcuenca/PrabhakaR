library(PrabhakaR)
certifyJointPN <- utils::getFromNamespace("certifyJointPN", "PrabhakaR")
refineJointPN <- utils::getFromNamespace("refineJointPN", "PrabhakaR")
verifyTreePN <- utils::getFromNamespace("verifyTreePN", "PrabhakaR")
x <- c(-5,-2,-1,0,1,2,5)
bad <- function(expr) inherits(try(expr,silent=TRUE),"try-error")
t <- certifyJointPN(x,keep_tree=TRUE,max_steps=24L,gap_cap=.01)
a <- refineJointPN(x,t,steps=3L,family="beta",fair=FALSE,sharpen_beta=TRUE)
b <- refineJointPN(x,a,steps=4L,family="beta",fair=FALSE,sharpen_beta=TRUE)
c7 <- refineJointPN(x,t,steps=7L,family="beta",fair=FALSE,sharpen_beta=TRUE)
stopifnot(verifyTreePN(x,b),identical(b$proof,c7$proof,num.eq=FALSE),
          b$lower>=a$lower,a$lower>=t$lower,b$upper<=a$upper,a$upper<=t$upper,
          all(b$proof$family_lower>=a$proof$family_lower),
          bad(refineJointPN(x,t,sharpen_beta=1)),
          bad(refineJointPN(x,t,sharpen_beta=NA)),
          bad(refineJointPN(x,t,family="student",sharpen_beta=TRUE)),
          bad(refineJointPN(x,t,family="beta",sharpen_beta=TRUE,seconds=1e-12)))
f <- refineJointPN(x,b,steps=1L,family="all",sharpen_beta=TRUE)
f <- refineJointPN(x,f,steps=1L,family="all")
stopifnot(verifyTreePN(x,f),!verifyTreePN(rev(x),f))
