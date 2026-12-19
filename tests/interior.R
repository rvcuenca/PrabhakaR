library(PrabhakaR)
certifyJointPN <- utils::getFromNamespace("certifyJointPN", "PrabhakaR")
regionsJointPN <- utils::getFromNamespace("regionsJointPN", "PrabhakaR")
refineJointPN <- utils::getFromNamespace("refineJointPN", "PrabhakaR")
verifyTreePN <- utils::getFromNamespace("verifyTreePN", "PrabhakaR")
accelerateJointPN <- utils::getFromNamespace("accelerateJointPN", "PrabhakaR")
interiorJointPN <- utils::getFromNamespace("interiorJointPN", "PrabhakaR")
x <- c(-13,-4,-2,-1,0,1,3,4,10)
z <- certifyJointPN(x,keep_tree=TRUE,max_steps=25L,gap_cap=.01)
bad <- function(v) inherits(try(v,silent=TRUE),"try-error")
stopifnot(z$schema==3L,bad(interiorJointPN(x,z,gap_cap=.03)),
          bad(interiorJointPN(x,z,steps=0L)),bad(interiorJointPN(x,z,steps=-1L)),
          bad(interiorJointPN(x,z,steps=3.2)),bad(interiorJointPN(x,z,steps=NA)),
          bad(interiorJointPN(x,z,fair=NA)),bad(interiorJointPN(x,z,gap_cap=0)),
          bad(interiorJointPN(rev(x),z)),bad(interiorJointPN(x,z,seconds=1e-11)))
z <- accelerateJointPN(x,z,steps=5L,trials=1L)
for (fair in c(TRUE,FALSE)){
    a <- interiorJointPN(x,z,steps=15L,fair=fair)
    b <- interiorJointPN(x,a,steps=12L,fair=fair)
    w <- interiorJointPN(x,z,steps=27L,fair=fair)
    stopifnot(identical(b$proof,w$proof,num.eq=FALSE),b$lower>=a$lower,
              a$lower>=z$lower,b$upper==z$upper,verifyTreePN(x,b),
              identical(b$model,z$model),!b$global_optimality_certified)
    v <- refineJointPN(x,b,steps=3L)
    y <- accelerateJointPN(x,v,steps=2L,polish=FALSE)
    stopifnot(verifyTreePN(x,y))
}
z <- w
z$engine <- "PrabhakaR-0.2.0.9030"
z$checksum <- utils::getFromNamespace(".tree_digest","PrabhakaR")(z)
stopifnot(bad(regionsJointPN(z)),!verifyTreePN(x,z))
