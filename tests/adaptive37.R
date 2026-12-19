library(PrabhakaR)
certifyJointPN <- utils::getFromNamespace("certifyJointPN", "PrabhakaR")
verifyTreePN <- utils::getFromNamespace("verifyTreePN", "PrabhakaR")
completeJointPN <- utils::getFromNamespace("completeJointPN", "PrabhakaR")
pointCompletePN <- utils::getFromNamespace("pointCompletePN", "PrabhakaR")
q <- gmp::as.bigq
x <- c(-3,-1,0,1,5)
s <- certifyJointPN(x,keep_tree=TRUE,max_steps=13L,gap_cap=.01)
z <- completeJointPN(x,steps=0L,seed=s)
stopifnot(z$allocation$ordinary==0,identical(z$seed,s),verifyCompletePN(x,z))
for(i in 1:8){
    v <- completeJointPN(x,steps=1L,checkpoint=unserialize(serialize(z,NULL)))
    stopifnot(q(v$gap)<=q(z$gap),q(v$lower)>=q(z$lower),q(v$upper)<=q(z$upper))
    z <- v
}
w <- completeJointPN(x,steps=8L,seed=s)
stopifnot(z$allocation$ordinary>0L,z$allocation$lifted>0L,
          z$allocation$ordinary==z$seed$proof$trees$ordinary$meta[["iterations"]]-
              s$proof$trees$ordinary$meta[["iterations"]],
          identical(z$initial_seed,s),identical(z$allocation,w$allocation),
          identical(z$gap,w$gap),identical(z$work,w$work),
          identical(z$seed$proof,w$seed$proof),
          identical(z$queue,w$queue),verifyCompletePN(x,z),
          verifyTreePN(x,z$seed),is.list(pointCompletePN(z)))
v <- completeJointPN(x,steps=2L,checkpoint=z,epsilon="1/10000")
stopifnot(verifyCompletePN(x,v),q(v$gap)<=q(z$gap))
off <- completeJointPN(x,steps=8L,seed=s,adaptive=FALSE)
stopifnot(identical(off$seed,s),off$allocation$ordinary==0L,
          verifyCompletePN(x,off),
          inherits(try(completeJointPN(x,checkpoint=off,adaptive=TRUE),silent=TRUE),"try-error"),
          inherits(try(completeJointPN(x,adaptive=1L),silent=TRUE),"try-error"))
digest <- utils::getFromNamespace(".tree_digest","PrabhakaR")
z$allocation$history[[1]]$before <- "0"
z$checksum <- digest(z)
stopifnot(!verifyCompletePN(x,z))
# A voluntary upgrade retains the 9036 prefix and its live cells. An
# omitted option keeps the older engine, even for a tighter target.
init36 <- utils::getFromNamespace(".c36_init","PrabhakaR")
batch36 <- utils::getFromNamespace(".c35_batch","PrabhakaR")
for(x in list(c(0,0,0,2),c(0,0,1,20),c(-3,-1,0,1,5))){
    X <- matrix(as.double(x),ncol=1L)
    old <- batch36(init36(X,NULL,3600,"1/100"),"1/100",6L)
    stay <- completeJointPN(X,checkpoint=old,steps=1L,epsilon="1/1000")
    up <- completeJointPN(X,checkpoint=old,steps=0L,adaptive=TRUE)
    stopifnot(identical(stay$engine,"profile-9036-v1"),
              identical(up$engine,"adaptive-9037-v1"),
              identical(up$queue,old$queue),identical(up$stack,old$stack),
              identical(up$events,old$events),up$allocation$legacy_batches==1L,
              identical(old$work,up$work[names(old$work)]),
              verifyCompletePN(X,stay),verifyCompletePN(X,up))
    w <- completeJointPN(X,checkpoint=up,steps=3L,epsilon="1/10000")
    stopifnot(verifyCompletePN(X,w),w$path_used<=w$path_limit)
}
