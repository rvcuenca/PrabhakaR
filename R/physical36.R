# Price each distinct physical vertex once per batch. Only proven spectral
# pins for normalized weights may enter this kernel.
.c36_box <- function(z,node,bits=160L,cache=NULL,single=FALSE){
    f <- node$f
    if(!f%in%3:4 || z$geometry$status!="strict")return(NULL)
    q <- gmp::as.bigq
    X <- z$data
    h <- .c34_axes(f)
    pin <- z[["pin36"]]
    if(is.null(pin))return(NULL)
    lo <- node$l[seq_len(h)]
    hi <- node$h[seq_len(h)]
    if(h==2L){lo <- c(lo,"1");hi <- c(hi,"1")}
    common <- list(n=nrow(X),d=ncol(X),level=0L,bits=as.integer(min(1024,bits)),
                   physical36=TRUE)
    if(identical(z[["engine"]],"adaptive-9037-v1"))common$recover37 <- TRUE
    # A single distant corner gives a weak bound on a broad rectangle.
    # Reserve quadratic sweeps for narrower cells on this large-data path.
    # Explicit fixed shapes and full vertex batches keep the stronger method.
    advanced <- !is.null(z[["stationary38"]]) &&
                !(single && nrow(X)>128L && max(q(hi)/q(lo))>q("5/4"))
    if(advanced)common$stationary38 <- TRUE
    pts <- lapply(0:7,function(i)ifelse(bitwAnd(i,c(4L,2L,1L))>0L,hi,lo))
    if(single)pts <- pts[3L]
    ids <- vapply(pts,function(t)paste(c(if(advanced)"p38" else "p36",common$bits,t),collapse=":"),"")
    if(any(nchar(ids,type="bytes")>9500L))return(NULL)
    if(is.null(cache))cache <- new.env(parent=emptyenv())
    fresh <- which(!duplicated(ids)&!vapply(ids,exists,logical(1L),envir=cache,inherits=FALSE))
    if(length(fresh)){
        y <- native_complete32(c(common,list(X=X,pin=pin,points=pts[fresh])))
        if(length(y)!=length(fresh))return(NULL)
        for(k in seq_along(y))cache[[ids[fresh[k]]]] <- y[[k]]
    }
    vals <- lapply(ids,function(i)cache[[i]])
    if(!all(lengths(vals))){
        if(single || !length(vals[[3L]]))return(NULL)
        single <- TRUE
        vals <- vals[3L]
        pts <- pts[3L]
    }
    L <- vapply(vals,function(v)v$lb,"")
    U <- q(vapply(vals,function(v)v$ub,""))
    w <- which(U==min(U))[1L]
    if(single){
        out <- native_complete32(c(common,list(lo=lo,hi=hi,single=L)))
        if(!length(out))return(NULL)
        ratio <- q(hi)/q(lo)
        out$axis <- which(ratio==max(ratio))[1L]
    }else out <- native_complete32(c(common,list(lo=lo,hi=hi,bounds=L)))
    if(!length(out))return(NULL)
    out$method <- "physical"
    out$ub <- vals[[w]]$ub
    # The weight search diagnostics belong to the selected feasible
    # vertex, not to the interpolated bound over the entire rectangle.
    if(isTRUE(common[["stationary38"]]) && !is.null(vals[[w]][["cover"]]))
        out$cover <- c(iterations=vals[[w]]$iterations,rho=vals[[w]]$rho,
                       vals[[w]]$cover)
    out$point <- list(source="vertex",family=.families[f+1L],
                     theta=c(pts[[w]][seq_len(h)],vals[[w]]$weights))
    out$corners <- if(single)1L else length(unique(ids))
    out$fresh <- length(fresh)
    out$axis <- min(out$axis,h)
    if(q(out$lb)>q(out$ub))return(NULL)
    out
}

.c36_check <- function(z){
    if(!is.list(z)||!identical(z[["engine"]],"profile-9036-v1")||
       !identical(.tree_digest(z),z[["checksum"]]))
        .bad("Supply an intact 9036 completion checkpoint.")
}
.c36_init <- function(...) {
    z <- .c35_init(...,ord36=TRUE)
    z$engine <- "profile-9036-v1"
    z$work <- c(z$work,profile_ordinary=0,profile_beta=0,profile_miss=0,support=0)
    z
}
.c36_stage <- function(z,eps){
    z <- .c35_stage(z,eps)
    z$pin36 <- NULL
    if(length(z$queue) && z$geometry$status=="strict" &&
       !(is.null(z$seed) && ncol(z$data)>=4L && nrow(z$data)<=ncol(z$data)+2L) &&
       any(vapply(z$queue,function(x)x$f>=3L,logical(1L))))
        z$pin36 <- if(is.null(z$seed))z[["pin"]] else .c34_pin(z$data,z$geometry)
    z
}
.c36_worth <- function(node,n,seeded){
    if(n>128L && !seeded)return(node$sd<32L)
    if(node$f==3L)return(TRUE)
    q <- gmp::as.bigq
    max(q(node$h[1:3])/q(node$l[1:3]))<=4
}

# Restricted ordinary rectangle. The incumbent may come from any earlier
# cell. No split is committed until both closed children have valid floors.
.c36_region <- function(z,node,bits,splits){
    q <- gmp::as.bigq
    cache <- new.env(parent=emptyenv())
    z$pin36 <- z$pin
    table <- NULL
    if(max(q(node$h)/q(node$l))>4L)
        table <- tryCatch(.c34_floors(z$data,z$geometry,"0","0"),error=function(e)NULL)
    price <- function(cell){
        if(length(cache)>4000L)cache <<- new.env(parent=emptyenv())
        r <- tryCatch(.c36_box(z,cell,bits,cache),error=function(e)NULL)
        if(!is.null(table)){
            if(is.null(cell$lb))cell$lb <- table$envelope[1L]
            floor <- .c34_floor(table,cell)
            if(is.null(r)){
                # A point gives an upper price only. Its lower price
                # cannot serve as a bound for the rest of the cell.
                t <- cell
                t$l <- t$h <- vapply(1:3,function(i)
                    as.character(max(q(cell$l[i]),min(q(cell$h[i]),q(c(.5,.25,.5)[i])))),"")
                r <- tryCatch(.c36_box(z,t,bits,cache),error=function(e)NULL)
                if(is.null(r))return(NULL)
                r$lb <- as.character(floor)
                ratio <- q(cell$h)/q(cell$l)
                r$axis <- which(ratio==max(ratio))[1L]
            }else r$lb <- as.character(max(floor,q(r$lb)))
        }
        if(is.null(r))return(NULL)
        if(!is.null(cell$lb))r$lb <- as.character(max(q(r$lb),q(cell$lb)))
        if(q(r$lb)>q(r$ub))return(NULL)
        cell$lb <- r$lb
        cell$axis <- r$axis
        list(cell=cell,record=r)
    }
    root <- price(node)
    if(is.null(root))return(NULL)
    live <- list(root$cell)
    best <- root$record
    vertices <- best$fresh
    k <- 0L
    repeat{
        b <- q(vapply(live,function(x)x$lb,""))
        l <- min(b)
        if(k>=splits || q(best$ub)-l<=q("1/100"))break
        j <- which(b==l)[1L]
        a <- live[[j]]
        i <- a$axis
        if(a$l[i]==a$h[i] || k%%8L==7L){
            width <- q(a$h)/q(a$l)
            if(max(width)==1L)break
            i <- which(width==max(width))[1L]
        }
        mid <- .c34_mid(a$l[i],a$h[i],TRUE)
        x <- y <- a
        x$h[i] <- y$l[i] <- mid
        left <- price(x)
        right <- price(y)
        if(is.null(left)||is.null(right))break
        for(r in list(left$record,right$record)){
            vertices <- vertices+r$fresh
            if(q(r$ub)<q(best$ub))best <- r
        }
        live[[j]] <- left$cell
        live[[length(live)+1L]] <- right$cell
        k <- k+1L
    }
    best$lb <- as.character(l)
    best$subdivisions <- k
    best$evaluations <- vertices
    best
}

.c36_anchor <- function(tab,node,n,d){
    q <- gmp::as.bigq
    g <- q(tab$grid)
    w <- q(tab$envelope)
    bound <- function(t){
        u <- q(t)
        j <- max(which(g<=u))
        if(u==g[j])return(as.character(w[j]))
        k <- j+1L
        as.character(w[j]+(u-g[j])*(w[k]-w[j])/(g[k]-g[j]))
    }
    l <- node$l[1:3]
    h <- node$h[1:3]
    if(node$f==3L)l[3] <- h[3] <- "1"
    v <- native_complete32(list(n=n,d=d,level=0L,bits=160L,physical36=TRUE,
                       lo=l,hi=h,anchor=c(bound(l[1]),bound(h[1]))))
    v$lb
}
