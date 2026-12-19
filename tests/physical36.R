library(PrabhakaR)
boundGeometryPN <- utils::getFromNamespace("boundGeometryPN", "PrabhakaR")
verifyGeometryPN <- utils::getFromNamespace("verifyGeometryPN", "PrabhakaR")
q <- gmp::as.bigq
set.seed(9031L)
X <- matrix(rnorm(40),20L)
X[1,] <- c(7,-6)
lo <- c(a="2",delta="1/2",alpha="1/2")
hi <- as.character(q(lo)+q("1/32"))
a <- boundGeometryPN(X,"ordinary",lo,hi,splits=0L)
b <- boundGeometryPN(X,"ordinary",lo,hi,splits=12L)
stopifnot(a$method=="physical",b$method=="physical",
          verifyGeometryPN(X,a),verifyGeometryPN(X,b),
          b$diagnostics$subdivisions>0L,q(b$gap)<=q("1/100"),
          q(b$upper)<=q(a$upper),q(b$lower)>=q(a$lower),
          q(b$upper)-q(b$lower)==q(b$gap),
          all(q(b$point$shape)>=q(lo)),all(q(b$point$shape)<=q(hi)))
for(k in list(-1,4097,NA,0.1,Inf,"1"))
    stopifnot(inherits(try(boundGeometryPN(X,"ordinary",lo,splits=k),silent=TRUE),"try-error"))
b$diagnostics$subdivisions <- 0L
stopifnot(!verifyGeometryPN(X,b))
