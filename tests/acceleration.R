library(PrabhakaR)
certifyJointPN <- utils::getFromNamespace("certifyJointPN", "PrabhakaR")
regionsJointPN <- utils::getFromNamespace("regionsJointPN", "PrabhakaR")
refineJointPN <- utils::getFromNamespace("refineJointPN", "PrabhakaR")
verifyTreePN <- utils::getFromNamespace("verifyTreePN", "PrabhakaR")
accelerateJointPN <- utils::getFromNamespace("accelerateJointPN", "PrabhakaR")
x <- c(-8,-4,-2,-1,0,1,2,3,12)
z <- certifyJointPN(x,keep_tree=TRUE,max_steps=36L,gap_cap=.01)
bad <- function(v) inherits(try(v,silent=TRUE),"try-error")
stopifnot(z$schema==3L,bad(accelerateJointPN(x,z,gap_cap=.03)),
    bad(accelerateJointPN(x,z,steps=0,polish=FALSE)),
    bad(accelerateJointPN(x,z,trials=-1)),bad(accelerateJointPN(x,z,steps=NA)),
    bad(accelerateJointPN(x,z,gap_cap=0)),bad(accelerateJointPN(rev(x),z)),
    bad(accelerateJointPN(x,z,seconds=1e-11)))
for (fair in c(TRUE,FALSE)){
    a <- accelerateJointPN(x,z,steps=11L,trials=1L,fair=fair)
    b <- accelerateJointPN(x,a,steps=12L,polish=FALSE,fair=fair)
    c1 <- accelerateJointPN(x,z,steps=23L,trials=1L,fair=fair)
    stopifnot(identical(b$proof,c1$proof,num.eq=FALSE),b$upper<=a$upper,
        a$upper<=z$upper,b$lower>=a$lower,a$lower>=z$lower,verifyTreePN(x,b),
        !b$global_optimality_certified)
    d <- refineJointPN(x,b,steps=2L)
    stopifnot(verifyTreePN(x,d))
}
# No acceleration record can originate in the predecessor.
legacy <- accelerateJointPN(x,z,steps=1L,polish=FALSE)
legacy$engine <- "PrabhakaR-0.2.0.9029"
legacy$model$engine <- legacy$model$check$engine <- legacy$engine
for (f in c("student","linked","beta")){
    legacy$proof[[f]]$model$engine <- legacy$engine
    legacy$proof[[f]]$model$check$engine <- legacy$engine
}
legacy$checksum <- utils::getFromNamespace(".tree_digest","PrabhakaR")(legacy)
stopifnot(bad(regionsJointPN(legacy)),!verifyTreePN(x,legacy))
