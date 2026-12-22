library(PrabhakaR)
options(warn=2)
make_law <- function(a, alpha, delta) {
    list(mu=0, Omega=1, family="ordinary", shape=c(a=a,alpha=alpha,delta=delta))
}
# The old primary case (a=2) now certifies directly. Keep testing
# actual transfers at a=19, outside the new gamma <= 16 contour.
direct <- make_law(2,.75,1000)
large <- make_law(19,.75,1000)
tail_model <- make_law(19,.5,.5)
Q <- gmp::as.bigq
set.seed(917)
before <- .Random.seed
dx <- c(a=0,b=1,c=Inf,b=-1,e=0)
dz <- dPN(dx,direct,log=TRUE,diagnostics=TRUE)
dr <- dPN(dx[c(2L,4L)],direct,log=TRUE,method="row_nll",diagnostics=TRUE)
stopifnot(is.null(attr(dz,"fallback")), is.null(attr(dr,"fallback")),
          identical(dz$label,names(dx)),identical(attr(dz,"model"),pn_model(direct)),
          all(Q(dz$abs_error)>=0),all(Q(dz$abs_error)<=Q("1/1000000000000")),
          dz$value[3]==-Inf,dz$abs_error[3]==0,
          identical(unname(dPN(dx,direct,log=TRUE)),dz$value),
          all(abs(Q(dz$value[c(2L,4L)])-Q(dr$value))<=Q(dz$abs_error[c(2L,4L)])+Q(dr$abs_error)))
for (method in c("density","row_nll")) {
    primary <- method=="density"
    m <- if (primary) large else tail_model
    x <- if (primary) c(a=0,b=1,c=Inf,b=-1,e=0) else c(a=0,b=15,c=1,b=-15,e=0)
    at <- c(2L,4L)
    alt <- if (primary) "row_nll" else "density"
    z <- dPN(x,m,log=TRUE,method=method,diagnostics=TRUE)
    receipt <- attr(z,"fallback")
    stopifnot(identical(z$label,names(x)), identical(attr(z,"model"),pn_model(m)),
              identical(receipt$index,at), all(receipt$requested==method),
              all(receipt$used==alt), all(receipt$status=="RESOURCE_EXHAUSTED"),
              all(nzchar(receipt$reason)), all(z$abs_error>=0),
              all(Q(z$abs_error)<=Q("1/1000000000000")))
    if (primary) stopifnot(z$value[3]==-Inf,z$abs_error[3]==0)
    plain <- dPN(x,m,log=TRUE,method=method)
    stopifnot(identical(names(plain),names(x)),is.null(attr(plain,"fallback")),
              all(plain==z$value))
    ref <- dPN(x[at],m,log=TRUE,method=alt,diagnostics=TRUE)
    stopifnot(is.null(attr(ref,"fallback")),
              all(abs(Q(z$value[at])-Q(ref$value))<=Q(z$abs_error[at])+Q(ref$abs_error)))
}
# One radius needs the row likelihood, another needs the native density.
# Neither full-batch engine alone covers both. A successful native replay is
# still the requested density route, so only the other radius gets a receipt.
mixed <- make_law(19,.5,1000)
for (method in c("density","row_nll")) {
    x <- c(first=1,second=24)
    z <- dPN(x,mixed,log=TRUE,method=method,diagnostics=TRUE)
    plain <- dPN(x,mixed,log=TRUE,method=method)
    at <- if (method=="density") 1L else 2L
    stopifnot(identical(attr(z,"fallback")$index,at),
              identical(z$label,names(x)), identical(names(plain),names(x)),
              all(plain==z$value),all(is.finite(plain)),
              all(Q(z$abs_error)<=Q("1/1000000000000")))
    for (i in seq_along(x)) {
        single <- dPN(x[i],mixed,log=TRUE,method=method,diagnostics=TRUE)
        stopifnot(identical(z$value[i],single$value),
                  identical(z$abs_error[i],single$abs_error),
                  identical(i==at,!is.null(attr(single,"fallback"))))
    }
}
# An inadequate second interval must not be returned. Retain the original
# position and both reasons when the alternate route refuses as well.
for (law in list(direct,large)) {
    e <- tryCatch(dPN(c(Inf,1),law,log=TRUE,tol="1e-80"),error=identity)
    stopifnot(inherits(e,"prabhakar_error"), e$index==2L,
              e$detail$primary$status=="RESOURCE_EXHAUSTED",
              e$detail$alternate$status=="REPRESENTATION_LIMIT")
}
invalid <- tryCatch(dPN(c(1,Inf),tail_model,log=TRUE,method="row_nll"),error=identity)
stopifnot(inherits(invalid,"error"),invalid$status=="INVALID_INPUT",
          identical(before,.Random.seed))
# Decimal leading zeros do not use the 180 significant digits. Rational
# components have a separate encoding cap. Keep both routes consistent.
padded <- paste0(strrep("0",180L),"1")
for (law in list(direct,large)) for (method in c("density","row_nll")) {
    stopifnot(identical(dPN(1,law,log=TRUE,method=method,tol=padded),
                        dPN(1,law,log=TRUE,method=method,tol="1")))
    for (token in c("1e-4097",paste0(padded,"/1"))) {
        err <- tryCatch(dPN(1,law,log=TRUE,method=method,tol=token),error=identity)
        stopifnot(inherits(err,"prabhakar_error"),err$status=="RESOURCE_EXHAUSTED")
    }
}
cat("Both certified log-density routes recovered selected arithmetic refusals.\n")
