library(PrabhakaR)
options(warn=2)
m <- pn_model(list(mu=0,Omega=1,family="student",shape=c(a=.5)))
e <- posteriorPN(c(0,1,2),m,log=TRUE,diagnostics=TRUE)
clean <- function(x) {
    stopifnot(!inherits(x,"prabhakar_evaluation"))
    for (key in c("rounded_zero","log_zero_indices","model","conversion","method","fallback"))
        stopifnot(is.null(attr(x,key,exact=TRUE)))
}
for (expr in as.list(expression(
    names(z)[5:6] <- names(z)[6:5],
    colnames(z)[5:6] <- names(z)[6:5],
    dimnames(z)[[2L]][5:6] <- names(z)[6:5],
    rownames(z) <- letters[1:3],
    row.names(z) <- letters[1:3],
    z[[5L]] <- 0, z$value[1L] <- 0, z[1L,5L] <- 0
))) {
    z <- e
    eval(expr)
    clean(unserialize(serialize(z,NULL)))
    clean(rbind(e,z))
}
clean(e[2L,,drop=TRUE])
clean(as.data.frame(e))
clean(e[NA_integer_,,drop=FALSE])
clean(e[4L,])
clean(e[,c("value","abs_error")])
clean(e[rev(names(e))])
stopifnot(all(e$abs_error>=0),identical(attr(e,"model"),m))
good <- function(x,idx) {
    stopifnot(inherits(x,"prabhakar_evaluation"),identical(attr(x,"model"),m),
        identical(attr(x,"conversion"),attr(e,"conversion")),
        identical(x$index,idx),identical(x$value,e$value[idx]),
        identical(attr(x,"log_zero_indices"),if(any(idx==2L))which(idx==2L)else NULL))
}
good(e[names(e)],1:3)
good(e[,names(e)],1:3)
good(e[c(3L,2L,2L),],c(3L,2L,2L))
good(e[c("2","3","1"),names(e)],c(2L,3L,1L))
good(e[c(TRUE,FALSE,TRUE),,drop=FALSE],c(1L,3L))
good(e[integer(),],integer())
good(subset(e,index==2),2L)
x <- dPN(c(0,1,2),m,log=TRUE,diagnostics=TRUE)
attr(x,"fallback") <- data.frame(index=c(1L,3L),reason=c("a","b"))
y <- x[c(3L,3L,2L,1L),names(x)]
fb <- attr(y,"fallback")
stopifnot(identical(fb$index,c(1L,2L,4L)),identical(fb$reason,c("b","b","a")),
          is.null(attr(x[2,],"fallback")))
clean(rbind(x,x))
clean(as.data.frame(x))
cat("Diagnostic edits, row selection and mixed binding protected.\n")
