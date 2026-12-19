library(PrabhakaR)
estimatePN <- utils::getFromNamespace("estimatePN", "PrabhakaR")
rPNrad <- utils::getFromNamespace("rPNrad", "PrabhakaR")
qPNrad <- utils::getFromNamespace("qPNrad", "PrabhakaR")
pPN1 <- utils::getFromNamespace("pPN1", "PrabhakaR")
qPN1 <- utils::getFromNamespace("qPN1", "PrabhakaR")
certifyBoxPN <- utils::getFromNamespace("certifyBoxPN", "PrabhakaR")
certifyJointPN <- utils::getFromNamespace("certifyJointPN", "PrabhakaR")
completeJointPN <- utils::getFromNamespace("completeJointPN", "PrabhakaR")
pointCompletePN <- utils::getFromNamespace("pointCompletePN", "PrabhakaR")
reject <- function(expr) {
    before <- .Random.seed
    err <- tryCatch(force(expr), error=identity)
    stopifnot(inherits(err,"PN_error"),identical(err$status,"INVALID_INPUT"),
              identical(before,.Random.seed))
}
set.seed(9040)
m <- pn_model(list(mu=0,Omega=1,family="gaussian"))
for (bad in list(NULL,0,list(),list(status=NA_character_),list(statuses="native"),
                 list(status=matrix("native")),list(status="native",status="native"),
                 list(status=c("native","projected")),list(status="unsupported"))) {
    b <- m
    b["conversion"] <- b$check["conversion"] <- list(bad)
    reject(pn_model(b))
    reject(rPN(3,b))
    reject(rPNrad(2,b))
    reject(dPN(2,b))
}
reject(dPN(,m))
reject(dPN(0,model=))
reject(rPN(,m))
reject(rPN(1,model=))
reject(estimatePN(x=))
reject(completeJointPN(x=))
reject(certifyJointPN(x=))
reject(certifyBoxPN(,"beta",1,2))
pilot <- estimatePN(rnorm(60),family="gaussian")
for (obj in list(m,pilot)) {
    reject(summary(obj,eta=))
    reject(summary(obj,eta=matrix(1)))
    reject(summary(obj=obj))
    stopifnot(identical(summary(obj),summary(object=obj,eta=NULL)))
}
for (n in list(NA_real_,NaN,1.5,-1,TRUE,Inf,1e6+1,matrix(1))) {
    reject(rPN(n,m))
    reject(rPNrad(n,m))
}
g <- completeJointPN(c(-1,1),steps=0L)
b <- g
b$batches[[1L]]$target <- "1/2"
b$checksum <- utils::getFromNamespace(".tree_digest","PrabhakaR")(b)
reject(pointCompletePN(b))
stopifnot(!verifyCompletePN(b$data,b), identical(pointCompletePN(g)$family,"gaussian"))
# Optional fields and labels must survive a zero-length request and MPFR promotion.
x <- c(u=0,v=1)
for (f in list(dPNrad,pPNrad,qPNrad,pPN1,qPN1,radiusPN,posteriorPN,
               function(x,m,...) momentPN(x,m,target="T",...))) {
    z <- f(x,m,precision="mpfr",diagnostics=TRUE)
    stopifnot(identical(z$label,names(x)),all(z$status=="certified"),
              identical(attr(z,"model"),m),inherits(z$value,"mpfr"),
              identical(names(f(x,m)),names(x)))
    zero <- f(numeric(),m,diagnostics=TRUE)
    stopifnot(nrow(zero)==0L,identical(attr(zero,"model"),m))
}
