# d+2 distinct sites. The extra site in the exact basis coordinates
# determines all omitted-minor masses, including multiplicities.
.c37_setup_packet <- function(z){
    X <- z$data
    d <- ncol(X)
    n <- nrow(X)
    if(n>16L || !length(z$queue))return(NULL)
    g <- .c33_groups(X)
    if(length(g$id)!=d+2L)return(NULL)
    q <- gmp::as.bigq
    basis <- g$group[z$geometry$basis]
    j <- setdiff(seq_len(d+2L),basis)
    stopifnot(length(j)==1L)
    mass <- q(rep(1L,d+2L))
    mass[basis] <- q(z$geometry$coord[,g$id[j]])^2L
    mass <- mass/g$count
    if(is.null(z$seed)){
        floor <- if(is.null(z[["pin"]]))q(z$cutoff) else min(q(z[["pin"]]))
    }else{
        # Neither the seed pin nor a seed-augmented cutoff can be used
        # at arbitrary vertices. Require a fresh shape-independent test.
        pin <- .c34_pin(X,z$geometry)
        if(is.null(pin))return(NULL)
        floor <- min(q(pin))
    }
    cap <- (d+1L)/floor
    if(cap>q(10L)^30L)return(NULL)
    list(n=n,d=d,level=0L,bits=160L,packet37=TRUE,
         mass=as.character(mass/sum(mass)),count=g$count,cap=as.character(cap))
}
.c37_packet <- function(z,node,cache){
    setup <- z[["packet37"]]
    if(is.null(setup) || node$gd>0L || node$sd>=32L)return(NULL)
    f <- node$f
    n <- setup$n
    d <- setup$d
    q <- gmp::as.bigq
    h <- .c34_axes(f)
    l <- node$l[seq_len(h)]
    u <- node$h[seq_len(h)]
    if(f>=3L){
        if(f==3L){l <- c(l,"1");u <- c(u,"1")}
        pts <- lapply(0:7,function(i)ifelse(bitwAnd(i,c(4L,2L,1L))>0L,u,l))
    }else pts <- lapply(0:(2^h-1L),function(i)
        c(ifelse(bitwAnd(i,rev(2^(seq_len(h)-1L)))>0L,u,l),rep("1",3L-h)))
    price <- function(theta){
        key <- paste(c("D37",f,theta),collapse=":")
        if(nchar(key,type="bytes")>9500L)return(NA_character_)
        if(is.null(cache[[key]])){
            fine <- z$geometry$status=="critical" && theta[1L]=="1/2" &&
                    (f<=2L || (f==4L && q(theta[2L])>=q("1/2")))
            ev <- native_complete32(c(setup,list(point=theta,family=f,fine=fine)))
            cache[[key]] <- if(is.null(ev$margin))NA_character_ else
                as.character(q(z$gaussian_lower)+q(ev$margin)-q(z$allowance))
        }
        cache[[key]]
    }
    L <- vapply(pts,price,"")
    if(anyNA(L))return(NULL)
    op <- if(f>=3L)list(physical36=TRUE) else list(joint35=TRUE,trace36=FALSE)
    out <- native_complete32(c(list(n=n,d=d,bits=160L,level=0L,family=f,
                               lo=l,hi=u,bounds=L),op))
    if(!length(out))return(NULL)
    list(lb=out$lb,axis=min(h,out$axis),method="packet")
}
# Small-scale Student trial at a half-mass equality in one dimension.
.c37_boundary_trial <- function(z){
    X <- z$data
    if(ncol(X)!=1L || z$geometry$status!="critical")return(NULL)
    g <- .c33_groups(X)
    n <- nrow(X)
    j <- which(g$count*2L==n)
    if(!length(j))return(NULL)
    q <- gmp::as.bigq
    r <- (q(X[g$id,1L])-q(X[g$id[j[1L]],1L]))^2L
    t <- min(r[r>0L])/q(2L)^48L
    theta <- c("1/2",as.character(2L*t/(r+t)))
    v <- native_complete32(list(n=n,d=1L,count=g$count,chart33=TRUE,
             design=as.vector(z$geometry$coord[,g$id,drop=FALSE]),jac=z$geometry$det2,
             family=1L,level=0L,bits=192L,lo=theta,hi=theta,price=TRUE))
    if(is.na(v$ub))return(NULL)
    list(upper=v$ub,point=list(family="student",source="trial",
                               theta=c(theta[1L],theta[1L+g$group])))
}
