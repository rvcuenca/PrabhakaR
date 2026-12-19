# Keep the individual certified shape-piece bounds available after hull
# construction. The full seed is replayed separately. Store only strings.
.c35_support <- function(z){
    if(is.null(z$seed)||!length(z$queue))return(NULL)
    q <- gmp::as.bigq
    parts <- .tree_regions(z$seed,0)
    lapply(1:4,function(f){
        v <- parts[[.families[f+1L]]]
        if(!nrow(v)||nrow(v)>32768L)return(NULL)
        l <- list(q(v$a_lo))
        h <- list(q(v$a_hi))
        if(f==2L){
            l[[2L]] <- q(v$ac_lo)
            h[[2L]] <- q(v$ac_hi)
        }
        if(f==3L){
            l[[2L]] <- q(v$delta_lo)
            h[[2L]] <- q(v$delta_hi)
        }
        if(f==4L){
            l[[2L]] <- q(v$r_lo)*q(v$alpha_lo)
            h[[2L]] <- q(v$r_hi)*q(v$alpha_hi)
            l[[3L]] <- q(v$alpha_lo)
            h[[3L]] <- q(v$alpha_hi)
        }
        list(l=lapply(l,as.character),h=lapply(h,as.character),
             b=as.character(q(v$lower)))
    })
}
.c35_trim <- function(node,parts,upper){
    s <- parts[[node$f]]
    if(is.null(s))return(node)
    q <- gmp::as.bigq
    ix <- seq_along(s$l)
    low <- q(node$l[ix])
    high <- q(node$h[ix])
    alive <- which(q(s$b)<=upper)
    for(i in ix){
        if(!length(alive))return(NULL)
        alive <- alive[q(s$l[[i]][alive])<=high[i] & q(s$h[[i]][alive])>=low[i]]
    }
    if(!length(alive))return(NULL)
    for(i in ix){
        node$l[i] <- as.character(max(low[i],min(q(s$l[[i]][alive]))))
        node$h[i] <- as.character(min(high[i],max(q(s$h[[i]][alive]))))
    }
    node$lb <- as.character(max(q(node$lb),min(q(s$b[alive]))))
    node
}
