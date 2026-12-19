library(PrabhakaR)
estimatePN <- utils::getFromNamespace("estimatePN", "PrabhakaR")
options(warn=2, warnPartialMatchArgs=TRUE, warnPartialMatchDollar=TRUE)

reject <- function(expr, pattern) {
    err <- tryCatch({ force(expr); NULL },error=identity)
    stopifnot(inherits(err,"error"),grepl(pattern,conditionMessage(err),fixed=TRUE))
}
set.seed(76304)
x <- data.frame(blue=rnorm(96),yellow=rnorm(96))
state <- .Random.seed
for (family in c("auto","ordinary","student","beta","linked","gaussian")) {
    f <- estimatePN(x,family=family)
    stopifnot(identical(f,estimatePN(as.matrix(x),family=family)),
              identical(.Random.seed,state),identical(f$rule,"E"),
              f$status=="point",f$replayable,identical(f$assumed,family),
              f$inference=="not assessed",f$global_optimality=="not assessed",
              f$identification==if(family=="auto") "unconfirmed" else "specified",
              f$route==if(family=="gaussian") "mellin" else "calibrated",
              family=="auto" || f$family==family,
              identical(f$score_status,"projected_step"))
    m <- coef(unserialize(serialize(f,NULL)))
    stopifnot(identical(m,f$model),identical(m$variables,names(x)),
              identical(names(m$mu),names(x)),identical(colnames(m$Omega),names(x)))
    # Positive powers of two preserve standardized data exactly.
    rescaled <- x
    rescaled$blue <- x$blue*2^24
    rescaled$yellow <- x$yellow*2^-24
    g <- estimatePN(rescaled,family=family)
    unit <- c(2^24,2^-24)
    stopifnot(identical(g$family,f$family),identical(coef(g)$shape,m$shape),
              identical(coef(g)$mu,m$mu*unit),
              identical(coef(g)$Omega,m$Omega*tcrossprod(unit)))
    if (f$family!="gaussian") {
        a <- m$shape[["a"]]
        # Exactly on the fourth- and second-moment boundaries.
        stopifnot(summary(f,eta=a/2)$statistical$status=="partial",
                  summary(f,eta=a)$statistical$status=="unavailable",
                  summary(f,eta=a/4)$statistical$status=="complete",
                  identical(coef(f),m))
    }
    for (field in c("assumed","identification","route","rule","inference","global_optimality")) {
        changed <- f
        changed[[field]] <- "edited"
        reject(coef(changed),"Inconsistent")
        reject(summary(changed),"Inconsistent")
        reject(print(changed),"Inconsistent")
    }
    changed <- f
    changed$model <- g$model
    reject(coef(changed),"Inconsistent")
}
cat("All restrictions and auto. Checked unit changes, interpretation, moments and model replacement.\n")
reject(estimatePN(cbind(first=x$blue,second=2*x$blue+16)),"rank")
reject(estimatePN(cbind(first=x$blue,second=x$blue,third=x$yellow)),"rank")
reject(estimatePN(data.frame(a=rnorm(96),b=as.factor(1:96))),"numeric")
reject(estimatePN(x,family="ord"),"family")
reject(estimatePN(x,bogus=TRUE),"documented")
reject(summary(f,eta=NA_real_),"fractional order")
# Distinct measured values can still give a fitted law whose translation
# erases simulated variation. Preserve the result as a nonreplayable point.
rounded <- 2^52 + rep(c(-.5,0,1),times=c(21L,68L,7L))
state <- .Random.seed
fit <- suppressWarnings(estimatePN(rounded,family="gaussian"))
stopifnot(identical(state,.Random.seed),fit$status=="model_unavailable",
          !fit$replayable,is.null(fit$model),nchar(fit$replay_issue)>0,
          !is.null(fit$point),fit$point$Omega[1,1]<1,
          identical(summary(fit)$statistical$status,"unavailable"))
reject(coef(fit),"Model unavailable")
cat("Affine rank and unreplayable translated law rejected correctly.\n")
