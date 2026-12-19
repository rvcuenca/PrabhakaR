library(PrabhakaR)
certifyJointPN <- utils::getFromNamespace("certifyJointPN", "PrabhakaR")
verifyTreePN <- utils::getFromNamespace("verifyTreePN", "PrabhakaR")
interiorJointPN <- utils::getFromNamespace("interiorJointPN", "PrabhakaR")
x <- c(-13,-4,-2,-1,0,1,3,4,10)
advance <- utils::getFromNamespace(".c36_interior","PrabhakaR")
digest <- utils::getFromNamespace(".tree_digest","PrabhakaR")
z <- certifyJointPN(x,keep_tree=TRUE,max_steps=13L,gap_cap=.01)
a <- advance(x,z,steps=11L)
b <- advance(x,a,steps=9L)
w <- interiorJointPN(x,z,steps=20L,reciprocal=TRUE)
stopifnot(identical(w$proof,b$proof,num.eq=FALSE),
          b$proof$ordinary[["lower"]]>=a$proof$ordinary[["lower"]],
          a$proof$ordinary[["lower"]]>=z$proof$ordinary[["lower"]],
          b$upper==z$upper,identical(b$model,z$model),
          identical(b$control$batches[[1L]]$method,"interior36"),
          verifyTreePN(x,b))
# A legacy continuation still replays from the mixed proof.
v <- interiorJointPN(x,b,steps=2L)
stopifnot(verifyTreePN(x,v))
# Re-sign an altered proof. Replay must still reject the changed record.
b$proof$trees$ordinary$knots[1L,"lower"] <- b$proof$trees$ordinary$knots[1L,"lower"]+1
b$checksum <- digest(b)
stopifnot(!verifyTreePN(x,b))
