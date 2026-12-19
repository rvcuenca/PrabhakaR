library(PrabhakaR)
boundGeometryPN <- utils::getFromNamespace("boundGeometryPN", "PrabhakaR")
verifyGeometryPN <- utils::getFromNamespace("verifyGeometryPN", "PrabhakaR")
q <- gmp::as.bigq
set.seed(436203)
X <- matrix(rnorm(54),18)*sqrt(.5/rchisq(18,.5))
v <- boundGeometryPN(X,"linked",c("1/2","1/20"),bits=192L,splits=0L)
stopifnot(v$status=="bounded",q(v$gap)<q("1/1000000000"),verifyGeometryPN(X,v))
w <- boundGeometryPN(X,"linked",c("1/2","1/128"),c("9/16","1/2"),splits=2L)
stopifnot(w$status=="bounded",q(w$upper)-q(w$lower)==q(w$gap),verifyGeometryPN(X,w))
w$upper <- w$lower
stopifnot(!verifyGeometryPN(X,w))
