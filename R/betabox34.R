# Share only the strict-data gate, pin lookup and exact point encoding.
# The box enclosure and the four vertex evaluations have separate budgets
# and refusal paths. A missing box does not rule out a vertex bound.
.c34_beta_pin <- function(z,node) {
    if(!identical(z$geometry$status,"strict") || node$f!=3L)return(NULL)
    pin <- if(is.null(z$seed)) z[["pin"]] else
        as.character(gmp::as.bigq(z$seed$proof$weights[,1L]))
    if(length(pin)==nrow(z$data))pin
}

.c34_beta_point <- function(shape,weights) {
    q <- gmp::as.bigq
    w <- q(weights)*(sum(q(shape))/q(shape[1L]))
    list(source="vertex",family="beta",theta=c(shape,as.character(w)))
}

# Optional joint beta certificate for a narrow, strict-data rectangle.
.c34_betabox <- function(z,node,bits) {
    pin <- .c34_beta_pin(z,node)
    if(is.null(pin))return(NULL)
    X <- z$data
    n <- nrow(X)
    d <- ncol(X)
    if(n>128L || d>4L)return(NULL)
    v <- native_complete32(list(n=n,d=d,bits=as.integer(bits),level=0L,betabox34=TRUE,
               beta37=identical(z[["engine"]],"adaptive-9037-v1"),
               pin=pin,X=X,lo=node$l[1:2],hi=node$h[1:2]))
    if(!length(v))return(NULL)
    list(lb=v$lb,ub=v$ub,axis=v$axis,
         point=.c34_beta_point(v$shape,v$weights))
}
