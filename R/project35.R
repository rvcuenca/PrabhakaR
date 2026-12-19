# Common geometry bounds for every surviving shape and family. If the
# spectral projection declines, the 9034 rectangles and floor still hold.
.c35_project <- function(z) {
    z$metric35 <- NULL
    if(!length(z$queue) || z$chart!="cholesky" ||
       !identical(z$geometry$status,"strict") || is.null(z[["pin"]]))return(z)
    q <- gmp::as.bigq
    r <- z$request
    p <- z[["pin"]][.c33_groups(z$data)$id]
    amin <- min(q(vapply(z$queue,function(node)node$l[1L],"")))
    v <- tryCatch(native_complete32(list(n=r$n,d=r$d,bits=128L,level=0L,
        project35=TRUE,design=r$design,variance=z$variance,count=r$count,
        pin=p,normalized=is.null(z[["seed"]]),a=as.character(amin))),
        error=function(e)NULL)
    if(!length(v)||any(q(v$metric)<=0))return(z)
    nodes <- z$queue
    for(i in seq_along(nodes)){
        node <- nodes[[i]]
        ix <- seq_along(node$l)[-seq_len(.c34_axes(node$f))]
        lo <- ix[q(node$l[ix])<q(v$lo)]
        hi <- ix[q(node$h[ix])>q(v$hi)]
        node$l[lo] <- v$lo[match(lo,ix)]
        node$h[hi] <- v$hi[match(hi,ix)]
        if(any(q(node$l)>q(node$h)))return(z)
        nodes[[i]] <- node
    }
    z$queue <- nodes
    if(amin>q("1/2")){
        s <- .c34_covfloor(r$design,r$count,v$weight,r$d)
        if(!is.null(s))z$geometry_floor <- as.character(max(q(z$geometry_floor),q(s)))
    }
    # The row-sum certificate and scalar floor are separate majorants.
    # Choose one whole metric, without mixing their individual axes.
    z$metric35 <- v$metric
    old <- z
    old$metric35 <- NULL
    if(prod(q(v$metric))>prod(.c35_metric(old)))z$metric35 <- NULL
    z
}

.c35_metric <- function(z) {
    q <- gmp::as.bigq
    if(!is.null(z[["metric35"]]))return(q(z[["metric35"]]))
    d <- ncol(z$data)
    t <- rep(1L,(d*(d+3L))%/%2L)
    t[seq_len(d)] <- d+1L
    j <- seq_len(d)
    t[d+(j*(j+1L))%/%2L] <- 2L
    q(t)/(2L*q(z$geometry_floor))
}

# The metric includes half the squared norm and half the diagonal
# correction. At T<=1/512, ||L^{-1} Delta L||_2 <= 1/16.
.c35_gate <- function(z,node,eps,n,d) {
    h <- .c34_axes(node$f)
    ix <- seq_along(node$l)[-seq_len(h)]
    fast <- native_complete32(list(n=n,d=d,bits=128L,level=0L,project35=TRUE,
        gate35=TRUE,chart33=z$chart=="group",lo=node$l[ix],hi=node$h[ix],
        metric=z[["metric35"]],lambda=z[["geometry_floor"]],target=as.character(eps)))
    if(length(fast)){
        fast$axis <- h+fast$axis
        return(fast)
    }
    if(z$chart=="group")return(.c34_gate(z,node,eps,n,d))
    q <- gmp::as.bigq
    lo <- node$l[ix]
    hi <- node$h[ix]
    w <- (q(hi)-q(lo))^2L*.c35_metric(z)
    j <- which(w==max(w))[1L]
    t <- sum(w)/4L
    cost <- if(512L*t<=1L)256L*n*t/225L
    if(is.null(cost)||cost>eps/4L){
        old <- .c34_gate(z,node,eps,n,d)
        if(!is.na(old$cost))cost <- if(is.null(cost))q(old$cost) else min(cost,q(old$cost))
    }
    list(fixed=!is.null(cost)&&cost<=eps/4L,axis=ix[j],
         cost=if(!is.null(cost))as.character(cost) else NA_character_)
}

# Exact greedy upper count. Quartering the maximum squared width is
# monotone on sorted lists. Inward contractions can only shorten a path.
.c35_limit <- function(z,eps){
    if(!length(z$queue))return(0)
    q <- gmp::as.bigq
    n <- nrow(z$data)
    if(z$chart=="group"){
        # A logarithmic split halves the integer exponent span up to
        # rounding. Afterward the width relative to the low end is <=3.
        b <- q(9L*n*(ncol(z$data)+1L))/eps
        j <- max(0L,.c34_log(b)%/%2L-1L)
        u <- q(2L)^(j+1L)
        while(u*(u+3L)<b){
            u <- 2L*u
            j <- j+1L
        }
        if(length(z[["cubic35"]])){
            R <- q(z$cubic35$radius35)
            j <- min(j,max(0L,1L+.c34_exponent(12L*(ncol(z$data)+1L)/R)))
        }
        return(max(vapply(z$queue,function(node) {
            ix <- seq_along(node$l)[-seq_len(.c34_axes(node$f))]
            lo <- q(node$l[ix])
            hi <- q(node$h[ix])
            sum(vapply(seq_along(ix),function(i){
                span <- .c34_exponent(hi[i])-.c34_exponent(lo[i])
                if(span>1L)span <- gmp::sizeinbase(gmp::as.bigz(span-1L),2L)
                else span <- 0L
                j+span
            },numeric(1L)))
        },numeric(1L))))
    }
    goal <- min(q(1L)/512L,225L*eps/(1024L*n))
    if(length(z[["cubic35"]]))goal <- max(goal,q(z$cubic35$radius35)^2L/2L)
    metric <- .c35_metric(z)
    m <- length(metric)
    max(vapply(z$queue,function(node) {
        ix <- seq_along(node$l)[-seq_len(.c34_axes(node$f))]
        w <- (q(node$h[ix])-q(node$l[ix]))^2L*metric/4L
        if(sum(w)<=goal)return(0)
        # Skip the common high-width segment even for subnormal targets.
        y <- w*m/(4L*goal)
        big <- which(y>1L)
        steps <- 0
        if(length(big)){
            t <- y[big]
            k <- .c34_log(t)%/%2L
            k <- k+as.integer(q(4L)^k<t)
            w[big] <- w[big]/(q(4L)^k)
            steps <- sum(as.numeric(k))
        }
        while(sum(w)>goal){
            i <- which(w==max(w))[1L]
            w[i] <- w[i]/4L
            steps <- steps+1
        }
        steps
    },numeric(1L)))
}
