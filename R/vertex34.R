# Optional strict-case beta profile. A missing enclosure never excludes a cell.
# Cache only individual fixed-shape evaluations within a single batch.
.c34_vertex <- function(z,node,bits,cache=NULL) {
    pin <- .c34_beta_pin(z,node)
    if(is.null(pin))return(NULL)
    X <- z$data
    n <- nrow(X)
    d <- ncol(X)
    q <- gmp::as.bigq
    common <- list(n=n,d=d,bits=as.integer(bits),level=0L,vertex34=TRUE)
    l <- node$l[1:2]
    h <- node$h[1:2]
    lb <- character(4L)
    best <- NULL
    for(j in 1:4) {
        x <- c(if(j<=2L)l[1L] else h[1L],if(j%%2L)l[2L] else h[2L])
        key <- paste(c(bits,x),collapse=":")
        v <- if(is.environment(cache))cache[[key]]
        if(is.null(v)){
            v <- native_complete32(c(common,list(X=X,pin=pin,shape=x)))
            if(is.environment(cache))cache[[key]] <- v
        }
        if(!length(v))return(NULL)
        lb[j] <- v$lb
        if(is.null(best)||q(v$ub)<q(best$ub)){
            best <- v
            theta <- x
        }
    }
    g <- native_complete32(c(common,list(lo=l,hi=h,bounds=lb)))
    if(!length(g))return(NULL)
    g$ub <- best$ub
    g$point <- .c34_beta_point(theta,best$weights)
    g
}
