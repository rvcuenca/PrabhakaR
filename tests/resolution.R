library(PrabhakaR)
estimatePN <- utils::getFromNamespace("estimatePN", "PrabhakaR")
set.seed(321422L)
before <- .Random.seed
for (x in c("+-1/-1","-1/+-1","+-0/1","1/++2","1/--1","1//1","1/-0"))
    for (p in c("double","mpfr","auto")) {
        e <- tryCatch(prabhakar_cm(x,1,1,1,precision=p),error=identity)
        stopifnot(inherits(e,"error"),identical(before,.Random.seed))
    }
for (k in 24:26) {
    h <- 2^k
    U <- rbind(c(h,1),c(h+1,1))
    law <- list(mu=c(0,0),Omega=tcrossprod(U),family="gaussian")
    e <- tryCatch(rPN(30,law),error=identity)
    stopifnot(inherits(e,"PN_error"),e$status=="REPRESENTATION_LIMIT",
              identical(before,.Random.seed))
    # The underlying law is valid, even when coordinates cannot preserve it.
    stopifnot(abs(dPN(c(0,0),law,log=TRUE)+log(2*pi))<1e-12)
}
# Check both inward-facing and outward-facing statistical displays.
s <- list(mu=c(0,0),nu=6,eta=1,kappa_eta=3,D_eta=1)
b <- 1+1034687979474093*2^-52
s$C_eta <- matrix(c(1,b,b,b*b+3*2^-52),2)
e <- tryCatch(dPN(c(0,0),s),error=identity)
stopifnot(inherits(e,"error"),grepl("Exact whitened geometry residual",conditionMessage(e)))
set.seed(7753)
Y <- matrix(rnorm(240),120,2)
X <- cbind(x=Y[,1],y=Y[,1]+Y[,2]*2^-14)
fit <- estimatePN(X,family="student")
st <- summary(fit,eta=1)$statistical
stopifnot(fit$replayable, identical(coef(fit),fit$model))
a <- flint::fmpq(fit$model$shape[["a"]])
if (st$status=="complete") {
    # Evaluate (1,-1) M (1,-1)' exactly without rectangular products.
    proj <- function(M) {
        u <- flint::fmpq(unname(M))
        u[1,1]-u[1,2]-u[2,1]+u[2,2]
    }
    stopifnot(abs(proj(st$C_eta)/proj(fit$model$Omega)*(a-1L)/a-1L) <=
              flint::fmpq("1/10000000000"))
} else stopifnot(st$status=="unresolved",is.null(st$C_eta),
                 grepl("geometry",st$reason,fixed=TRUE))
# R's matching of partial names before ... must not bypass validation.
relay <- function(...) dPN(...)
m <- list(mu=0,Omega=1,family="gaussian")
stopifnot(identical(relay(x=1,model=m),dPN(1,m)))
bad <- tryCatch(relay(x=1,mo=m),error=identity)
stopifnot(inherits(bad,"PN_error"))

# For every active chart compare compiled reduction with exact mixed inputs.
for (s in list(c(a=2,alpha=.5,delta=.25),c(b=1.25,a=2,alpha=.5),
               c(k=4,a=2),c(a=2,c=.25),c(a=2,delta=.25),c(a=2))) {
    law <- list(mu=0,Omega=1,shape=s,
        family=if ("alpha" %in% names(s)) "ordinary" else if ("delta" %in% names(s))
            "beta" else if (length(s)==1) "student" else "linked")
    slow <- law
    slow$shape <- as.list(s)
    x <- c(-1,0,1)
    a <- dPN(x,law,log=TRUE,diagnostics=TRUE)
    b <- dPN(x,slow,log=TRUE,diagnostics=TRUE)
    stopifnot(all(abs(a$value-b$value)<=a$abs_error+b$abs_error))
    set.seed(611)
    y <- rPN(12L,law)
    end <- .Random.seed
    set.seed(611)
    stopifnot(identical(y,rPN(12L,slow),num.eq=FALSE),identical(end,.Random.seed))
}
