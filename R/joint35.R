# Joint enclosures over physical shape rectangles. The native API exports
# mean-one weights as exact dyadics, including for the ordinary family.
.c35_native <- function(z,node,bits,cheap=FALSE,tight=FALSE){
    f <- node$f
    h <- .c34_axes(f)
    X <- z$data
    need <- seq_len(h)
    a <- list(n=nrow(X),d=ncol(X),family=f,bits=as.integer(bits),level=0L,
              joint35=TRUE,pin=z[["pin"]],X=X,lo=node$l[need],hi=node$h[need])
    if(f==2L && identical(z[["engine"]],"adaptive-9037-v1"))a$linked37 <- TRUE
    if(cheap)a$tangent <- TRUE
    if(tight)a$tight36 <- TRUE
    v <- native_complete32(a)
    if(!length(v))return(NULL)
    v$point <- list(source="vertex",family=.families[f+1L],theta=c(v$shape,v$weights))
    v$weights <- v$shape <- NULL
    v$method <- if(cheap)"tangent" else "joint"
    v
}

.c35_chord <- function(z,node,bits,cache=NULL,strong=FALSE){
    f <- node$f
    X <- z$data
    if(!f%in%1:2)return(NULL)
    q <- gmp::as.bigq
    l <- node$l[seq_len(f)]
    u <- node$h[seq_len(f)]
    L <- character(2^f)
    best <- NULL
    for(j in seq_along(L)){
        theta <- if(f==1L)c(l,u)[j] else
            c(if(j<=2L)l[1L] else u[1L],if(j%%2L)l[2L] else u[2L])
        key <- paste(c("V",f,bits,strong,theta),collapse=":")
        v <- if(is.environment(cache) && nchar(key,type="bytes")<=9500L)cache[[key]]
        if(is.null(v)){
            point <- list(f=f,l=theta,h=theta)
            v <- .c35_native(z,point,bits,TRUE)
            if(strong && (is.null(v) || q(v$ub)-q(v$lb)>q("1/1000000000000"))){
                a <- .c35_native(z,point,bits)
                if(is.null(a) && f==2L && isTRUE(z[["engine"]] %in% c("profile-9036-v1","adaptive-9037-v1")))
                    a <- .c35_native(z,point,bits,TRUE,TRUE)
                if(!is.null(a) && (is.null(v)||q(a$lb)>q(v$lb)))v <- a
            }
            if(is.null(v))return(NULL)
            if(is.environment(cache) && nchar(key,type="bytes")<=9500L)cache[[key]] <- v
        }
        L[j] <- v$lb
        if(is.null(best)||q(v$ub)<q(best$ub))best <- v
    }
    a <- native_complete32(list(n=nrow(X),d=ncol(X),family=f,bits=as.integer(bits),
                       level=0L,joint35=TRUE,lo=l,hi=u,bounds=L,
                       trace36=isTRUE(z[["engine"]] %in% c("profile-9036-v1","adaptive-9037-v1"))))
    if(!length(a))return(NULL)
    a$ub <- best$ub
    a$point <- best$point
    a$method <- "chord"
    a
}

.c35_test <- function(z,node,bits,cache=NULL){
    f <- node$f
    if(is.null(z[["pin"]])||z$geometry$status!="strict"||f==3L)return(NULL)
    q <- gmp::as.bigq
    X <- z$data
    n <- nrow(X)
    h <- .c34_axes(f)
    ix <- seq_len(h)
    wide <- max(q(node$h[ix])-q(node$l[ix]))
    if(f==4L){
        if(wide<=q("1/500") && n<=128L && node$sd<256L &&
           (node$gd==0L || node$sd%%3L==0L))
            return(.c35_native(z,node,bits))
        return(NULL)
    }
    if(node$gd>0L||node$sd>=160L)return(NULL)
    if(wide<=q("1/128") && (n<=128L || wide<=q("1/100000"))){
        a <- .c35_native(z,node,bits)
        if(!is.null(a))return(a)
    }
    if(is.null(z$seed) && n>128L && node$sd>6L)return(NULL)
    .c35_chord(z,node,bits,cache,strong=(n<=64L && wide<=q("1/2")))
}

.c35_check <- function(z){
    if(!is.list(z)||!identical(z[["engine"]],"joint-9035-v1")||
       !identical(.tree_digest(z),z[["checksum"]]))
        .bad("Supply an intact 9035 completion checkpoint.")
}
.c35_init <- function(...) {
    z <- .c34_init(...)
    z$engine <- "joint-9035-v1"
    z$work <- c(z$work,student=0,linked=0,ordinary=0,chord=0,miss=0,pieces=0,cubic=0,modeled=0)
    z
}
.c35_stage <- function(z,eps) {
    z <- .c34_stage(z,eps)
    if(!length(z$queue))return(z)
    z$support35 <- .c35_support(z)
    z <- .c35_project(z)
    z$roots34 <- lapply(z$queue,function(v)
            list(family=.families[v$f+1L],l=v$l,h=v$h,lb=v$lb))
    names(z$roots34) <- vapply(z$roots34,function(v)v$family,"")
    z$cubic35 <- .c35_cubic(z,eps)
    z$path_limit <- .c35_limit(z,eps)
    z
}
.c35_batch <- function(z,target,steps).c34_batch(z,target,steps)

# The restricted-region interface uses the same mathematical kernel as
# the full search. No user-supplied stationarity information is trusted.
boundGeometryPN <- function(x,family,lower,upper=lower,...,bits=192L,splits=96L,
                            stationary=TRUE){
    if(...length()).bad("Supply full argument names.")
    splits <- .fitpn_count(splits,"splits",4096L)
    .flag(stationary,"stationary")
    .region36(x,family,lower,upper,bits=bits,splits=splits,linked37=TRUE,
              stationary38=stationary)
}
.region36 <- function(x,family,lower,upper=lower,...,bits=192L,splits=NULL,
                      linked37=FALSE,stationary38=FALSE){
    if(...length()).bad("Supply full argument names.")
    X <- .c32_data(x)
    if(!is.character(family)||length(family)!=1L||is.na(family)||
       !family%in%.families[2:5]).bad("Use student, linked, beta or ordinary.")
    f <- match(family,.families)-1L
    shape <- switch(f,"a",c("a","v"),c("a","delta"),c("a","delta","alpha"))
    h <- length(shape)
    parse <- function(y){
        if(length(y)!=h||!is.null(dim(y))||is.object(y)||!typeof(y)%in%c("character","integer","double")||
           (!is.null(names(y))&&!identical(names(y),shape)))
            .bad("Use the documented coordinate order and names.")
        unname(vapply(seq_len(h),function(i).c32_target(y[[i]]),""))
    }
    bits <- .fitpn_count(bits,"bits",2048L)
    if(bits<128L).bad("Use at least 128 bits.")
    lo <- parse(lower)
    hi <- parse(upper)
    full <- .c32_roots(0L,"0")[[f]]
    q <- gmp::as.bigq
    if(any(q(lo)>q(hi))||any(q(lo)<q(full$l))||any(q(hi)>q(full$h)))
        .bad("Shape rectangle outside the bounded family.")
    g <- .c33_geometry(X)
    z <- list(data=X,geometry=g,status=g$status)
    node <- list(f=f,l=lo,h=hi)
    a <- list(family=family,shape_lower=setNames(lo,shape),shape_upper=setNames(hi,shape),
              bits=bits,dispersion=g$status,status="inconclusive")
    if(f==2L && linked37){
        z$engine <- "adaptive-9037-v1"
        a$linked37 <- TRUE
        a$splits <- .fitpn_count(splits,"splits",4096L)
    }
    if(f>=3L && linked37){
        z$engine <- "adaptive-9037-v1"
        a$recovery37 <- TRUE
    }
    physical <- f==4L && !is.null(splits)
    if(physical && stationary38){
        z$stationary38 <- 0L
        a$stationary38 <- TRUE
    }
    if(physical)a$splits <- .fitpn_count(splits,"splits",4096L)
    if(g$status!="strict")return(a)
    z$pin <- .c34_pin(X,g)
    if(is.null(z$pin))return(a)
    broad <- physical && (max(q(hi)-q(lo))>q("1/2000") ||
                          (nrow(X)>128L && max(q(hi)-q(lo))>q("1/100000")))
    v <- if(broad).c36_region(z,node,bits,splits)
    if(is.null(v))v <- if(f==3L).c34_betabox(z,node,bits) else .c35_native(z,node,bits)
    if(is.null(v) && physical && !broad)v <- .c36_region(z,node,bits,splits)
    if(f==2L && linked37 && is.null(v))v <- .c35_chord(z,node,bits,strong=nrow(X)<=64L)
    if(f==2L && linked37 && a$splits>0L &&
       (is.null(v) || q(v$ub)-q(v$lb)>q("1/100"))){
        y <- .c37_region(z,node,bits,a$splits)
        if(!is.null(y)){
            if(!is.null(v)){
                y$lb <- as.character(max(q(y$lb),q(v$lb)))
                if(q(v$ub)<q(y$ub)){y$ub <- v$ub; y$point <- v$point}
            }
            v <- y
        }
    }
    method <- if(identical(v$method,"physical"))"physical" else if(f==2L && linked37 && !is.null(v))v$method else "joint"
    if(is.null(v)){
        v <- if(f==3L).c34_vertex(z,node,bits) else
            .c35_chord(z,node,bits,strong=nrow(X)<=64L)
        method <- "chord"
    }
    if(is.null(v))return(a)
    stopifnot(q(v$lb)<=q(v$ub))
    a$status <- "bounded"
    a$method <- method
    a$lower <- v$lb
    a$upper <- v$ub
    a$gap <- as.character(q(a$upper)-q(a$lower))
    a$diagnostics <- v[intersect(c("mask","rho","box_steps","subdivisions","evaluations","cover"),names(v))]
    z$point <- v$point
    z$upper <- v$ub
    z$gap <- a$gap
    a$point <- .c33_point(z,checked=TRUE)
    a
}
verifyGeometryPN <- function(x,certificate,...){
    if(...length()).bad("Supply full argument names.")
    tryCatch({
        is.list(certificate)&&identical(certificate$status,"bounded")&&
        identical(certificate,.region36(x,certificate$family,certificate$shape_lower,
            certificate$shape_upper,bits=certificate$bits,splits=certificate[["splits"]],
            linked37=isTRUE(certificate[["linked37"]])||isTRUE(certificate[["recovery37"]]),
            stationary38=isTRUE(certificate[["stationary38"]])),num.eq=FALSE)
    },error=function(e)FALSE)
}
