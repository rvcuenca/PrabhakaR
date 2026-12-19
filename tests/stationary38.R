library(PrabhakaR)
certifyJointPN <- utils::getFromNamespace("certifyJointPN", "PrabhakaR")
completeJointPN <- utils::getFromNamespace("completeJointPN", "PrabhakaR")
boundGeometryPN <- utils::getFromNamespace("boundGeometryPN", "PrabhakaR")
verifyGeometryPN <- utils::getFromNamespace("verifyGeometryPN", "PrabhakaR")
q <- gmp::as.bigq
set.seed(641202L)
X <- matrix(rnorm(24L),12L)*sqrt(.5/rchisq(12L,.5))
theta <- c("1/2","166027094319768833/576460752303423488","31/32")
a <- boundGeometryPN(X,"ordinary",theta,splits=0L,stationary=FALSE)
b <- boundGeometryPN(X,"ordinary",theta,splits=0L)
stopifnot(verifyGeometryPN(X,a),verifyGeometryPN(X,b),
          q(a$lower)<=q(b$lower),q(a$upper)>=q(b$upper),
          q(b$gap)==q(b$upper)-q(b$lower),q(b$gap)<q("1/1000000"),
          q(b$lower)>109L,q(b$upper)<110L)
v <- b$diagnostics$cover
stopifnot(v[["initial_rho"]]>.9,v[["rho"]]<1.e-4,
          v[["boxes"]]==2*(v[["leaves"]]+v[["empty"]])-1L,
          v[["coupled"]]>0,v[["sweeps"]]>0)
b$diagnostics$cover[["boxes"]] <- 0
stopifnot(!verifyGeometryPN(X,b))
x <- c(-3,-1,0,1,5)
seed <- certifyJointPN(x,keep_tree=TRUE,max_steps=13L,gap_cap=.01)
old <- completeJointPN(x,steps=1L,seed=seed,stationary=FALSE)
z <- completeJointPN(x,steps=1L,checkpoint=old,stationary=TRUE)
stopifnot(verifyCompletePN(x,old),verifyCompletePN(x,z),
          z$stationary38==length(old$batches),q(z$gap)<=q(old$gap),
          inherits(try(completeJointPN(x,checkpoint=z,stationary=FALSE),
                       silent=TRUE),"try-error"))
# A large leverage ratio can obscure otherwise positive LDL pivots.
set.seed(938504L)
Y <- matrix(rnorm(96L),24L)
Y[1,] <- Y[1,]*2^21
g <- PrabhakaR:::.c33_geometry(Y)
pins <- PrabhakaR:::.c34_pin(Y,g)
u <- PrabhakaR:::native_complete32(list(n=24L,d=4L,level=0L,bits=192L,
     physical36=TRUE,recover37=TRUE,stationary38=TRUE,pin=pins,X=Y,
     points=list(c("8","1/8","31/32"))))[[1L]]
stopifnot(q(u$ub)-q(u$lb)<q("1/1000000"),q(u$lb)>400L,q(u$ub)<401L,
          length(u$weights)==24L,u$rho<1.e-4)
