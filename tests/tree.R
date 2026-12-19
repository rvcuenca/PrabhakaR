library(PrabhakaR)
certifyJointPN <- utils::getFromNamespace("certifyJointPN", "PrabhakaR")
verifyJointPN <- utils::getFromNamespace("verifyJointPN", "PrabhakaR")
regionsJointPN <- utils::getFromNamespace("regionsJointPN", "PrabhakaR")
refineJointPN <- utils::getFromNamespace("refineJointPN", "PrabhakaR")
verifyTreePN <- utils::getFromNamespace("verifyTreePN", "PrabhakaR")
x <- c(-5,-2,-1,0,1,2,5)
bad <- function(expr) inherits(try(expr,silent=TRUE),"try-error")
z <- certifyJointPN(x,keep_tree=TRUE,max_steps=42L,gap_cap=.01)
stopifnot(identical(z$schema,3L), verifyTreePN(x,z), !z$global_optimality_certified,
          isTRUE(z$global_value_certified)==verifyJointPN(x,z),
          bad(certifyJointPN(x,keep_tree=1)),
          bad(certifyJointPN(x,"linked",keep_tree=TRUE)),
          certifyJointPN(x,keep_tree=TRUE,max_steps=12L)$status=="resource_limit")
f <- tempfile()
saveRDS(z,f)
a <- refineJointPN(x,readRDS(f),steps=3L)
unlink(f)
b <- refineJointPN(x,a,steps=5L)
v <- refineJointPN(x,z,steps=8L)
stopifnot(identical(v$proof,b$proof,num.eq=FALSE),
          z$lower<=a$lower,a$lower<=b$lower,z$upper>=a$upper,a$upper>=b$upper,
          verifyTreePN(x,b),!verifyTreePN(rev(x),b),
          bad(refineJointPN(x,b,steps=0L)),bad(refineJointPN(x,b,gap_cap=.1)),
          bad(refineJointPN(x,b,seconds=1e-12)),bad(refineJointPN(rev(x),b)))
r <- regionsJointPN(b)
stopifnot(any(r$families$retain),sum(r$families$leaves)==nrow(r$ledger),
          identical(regionsJointPN(b,gap="0.01"),regionsJointPN(b,gap="1/100")),
          !any(regionsJointPN(b,gap="100")$families$retain),
          bad(regionsJointPN(b,gap=NA)),bad(regionsJointPN(b,gap="1/0")),
          bad(regionsJointPN(b,gap="-1")))
edited <- z
edited$proof$trees$ordinary$nodes[1L,"lower"] <- 999
stopifnot(!verifyTreePN(x,edited),bad(regionsJointPN(edited)),
          bad(refineJointPN(x,edited,steps=1L)))
