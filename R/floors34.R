# Slabs of the Student comparison envelope. Only the non-Gaussian base
# from .c33_init or .c33_stage, with its explicit improvement removed,
# is used at a=1/2. Neither a strict frame nor a tree seed is needed.
.c34_floors <- function(X,g,cutoff,allowance,base=NULL) {
    n <- nrow(X)
    d <- ncol(X)
    q <- gmp::as.bigq
    if(is.null(base)){
        # For separate use, rebuild the balance bound with a cutoff
        # independent of any seed-specific stationary weight enclosure.
        D <- d+1L
        C <- q(n)*(q(g$R)+D*(64L+d))
        u <- if(g$status=="strict") 1L/(1L+C) else
             min(q(1L),2L*q(allowance)/C)
        if(u<=0L)return(NULL)
        v <- u^D/D
        M <- as.integer(5L+gmp::sizeinbase(gmp::denominator(v),2L)-
                              gmp::sizeinbase(gmp::numerator(v),2L))
        a <- native_complete32(list(n=n,d=d,detS=g$detS,R=g$R,M=M,
              balance=.c33_balance(X,g),bits=160L,level=0L,family=0L))
        H0 <- q(a$floor)-q(allowance)
    } else H0 <- q(base)-q(n)/970326L
    grid <- as.character(q(c(1/2,17/32,9/16,5/8,3/4,7/8,
            as.vector(outer(4:7/4,2^(0:4))),32)))
    cuts <- c("1/32","1/31",as.character(q(2^(-4:8))))
    mix <- as.character(q(c(1:15/16,127/128)))
    tab <- native_complete32(list(n=n,d=d,floors34=TRUE,level=0L,bits=160L,
              design=as.vector(g$coord),det2=g$det2,H0=as.character(H0),
              grid=grid,cuts=cuts,mix=mix))
    tab$mix <- mix
    tab$grid <- grid
    tab$cuts <- cuts
    tab
}
.c34_floor <- function(tab,node) {
    q <- gmp::as.bigq
    parent <- q(node$lb)
    if(is.null(tab))return(parent)
    l <- q(node$l[1L])
    h <- q(node$h[1L])
    grid <- q(tab$grid)
    a <- max(which(grid<=l))
    b <- min(which(grid>=h))
    a <- min(a,length(grid)-1L)
    b <- max(a,b-1L)
    ix <- a:b
    if(node$f==1L)bound <- tab$student[ix]
    else if(node$f==2L){
        j <- min(which(q(tab$mix)>=q(node$h[2L])))
        bound <- tab$linked[ix,j]
    } else {
        r <- q(node$l[2L])
        if(node$f==4L)r <- r/q(node$h[3L])
        j <- max(which(q(tab$cuts)<=r))
        bound <- tab$beta[ix,j]
    }
    max(parent,min(q(bound)))
}
# Optional root tightening. The linked lower cut follows monotonicity
# in v; beta and ordinary use monotonic admissibility of factors in r.
.c34_clip <- function(tab,node,upper) {
    if(is.null(tab))return(node)
    q <- gmp::as.bigq
    u <- q(upper)
    if(q(node$lb)>u)return(NULL)
    grid <- q(tab$grid)
    if(node$f>=3L)cut <- q(tab$cuts)
    if(node$f==2L)mix <- q(tab$mix)
    a <- min(max(which(grid<=q(node$l[1L]))),length(grid)-1L)
    b <- max(a,min(which(grid>=q(node$h[1L])))-1L)
    ix <- a:b
    if(node$f==1L)bounds <- tab$student[ix]
    else if(node$f==2L) {
        j <- min(which(mix>=q(node$h[2L])))
        bounds <- tab$linked[ix,j]
    } else {
        alpha <- if(node$f==4L)q(node$h[3L]) else q(1)
        r <- q(node$l[2L])/alpha
        j <- max(which(cut<=r))
        bounds <- tab$beta[ix,j]
    }
    ix <- ix[q(bounds)<=u]
    if(!length(ix))return(NULL)
    node$l[1L] <- as.character(max(q(node$l[1L]),grid[ix[1L]]))
    node$h[1L] <- as.character(min(q(node$h[1L]),grid[max(ix)+1L]))
    if(node$f==2L){
        for(k in rev(seq_len(j-1L)))if(min(q(tab$linked[ix,k]))>u){
            node$l[2L] <- as.character(max(q(node$l[2L]),mix[k]))
            break
        }
    } else if(node$f>=3L && j<length(cut)){
        for(k in (j+1L):length(cut))if(min(q(tab$beta[ix,k]))>u) {
            node$h[2L] <- as.character(min(q(node$h[2L]),alpha*cut[k]))
            if(node$f==4L)
                node$l[3L] <- as.character(max(q(node$l[3L]),q(node$l[2L])/cut[k]))
            break
        }
    }
    if(any(q(node$l)>q(node$h)))return(NULL)
    node$lb <- as.character(.c34_floor(tab,node))
    if(q(node$lb)>u)return(NULL)
    node
}
