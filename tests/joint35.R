library(PrabhakaR)
completeJointPN <- utils::getFromNamespace("completeJointPN", "PrabhakaR")
boundGeometryPN <- utils::getFromNamespace("boundGeometryPN", "PrabhakaR")
verifyGeometryPN <- utils::getFromNamespace("verifyGeometryPN", "PrabhakaR")
q <- gmp::as.bigq
x <- c(-3,-1,0,1,5)
for(family in c("student","linked","ordinary")){
    b <- switch(family,student=c(a="2"),linked=c(a="2",v="1/2"),
                ordinary=c(a="2",delta="1/2",alpha="1/2"))
    t <- as.character(q(b)+q("1/10000000"))
    z <- boundGeometryPN(x,family,b,t,bits=160L)
    stopifnot(verifyGeometryPN(x,z),q(z$upper)-q(z$lower)==q(z$gap),q(z$gap)>=0,
              q(z$gap)<q(1L)/100000L,identical(z$point$family,family))
    z$upper <- "0"
    stopifnot(!verifyGeometryPN(x,z))
}
a <- boundGeometryPN(c(0,0,1,2),"student",2)
stopifnot(identical(a$status,"inconclusive"),!verifyGeometryPN(x,a))
for(arg in list(-1,Inf,NA_real_,c(a=.5,b=.8),c(a=1,v=0),list(1,1/2))){
    stopifnot(inherits(try(boundGeometryPN(x,"linked",arg),silent=TRUE),"try-error"))
}
v <- completeJointPN(x,epsilon=paste0("1/1",strrep("0",100)),steps=4L)
stopifnot(verifyCompletePN(x,v),identical(v$engine,"adaptive-9037-v1"))
