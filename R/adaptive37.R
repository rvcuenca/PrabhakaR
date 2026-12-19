# The original seed is replayed once. Later ordinary extensions are
# deterministic proof operations, never new searches over the other families.
.c37_check <- function(z) {
    if(!is.list(z)||!identical(z[["engine"]],"adaptive-9037-v1")||
       !identical(.tree_digest(z),z[["checksum"]]))
        .bad("Supply an intact 9037 completion checkpoint.")
}
.c37_init <- function(...,adaptive=TRUE,stationary=FALSE) {
    z <- .c37_promote(.c36_init(...,ord38=stationary),adaptive,0L)
    if(stationary).c38_promote(z) else z
}

# Preserve the adaptive engine and all accumulated costs. The marker is
# the number of completed batches before enabling the new ordinary kernel.
# Reopen a stalled allocator once, within its original request limit.
.c38_promote <- function(z) {
    z$stationary38 <- length(z$batches)
    a <- z$allocation
    if(a$enabled && a$requested<a$limit){
        a$stopped <- FALSE
        a$weak <- a$wait <- 0L
        z$allocation <- a
    }
    z
}
.c37_promote <- function(z,adaptive,legacy_batches) {
    z$engine <- "adaptive-9037-v1"
    z$work <- c(z$work,quartic=0,packets=0)
    if(legacy_batches==0L && !z$global_optimality_certified &&
       z$geometry$status=="critical"){
        v <- tryCatch(.c37_boundary_trial(z),error=function(e)NULL)
        q <- gmp::as.bigq
        if(!is.null(v) && q(v$upper)<q(z$upper)){
            z$point <- v$point
            z$upper <- v$upper
        }
    }
    if(legacy_batches>0L && length(z$roots34) && length(z$queue)){
        # Do not change coordinate systems or split an inherited box.
        # A looser freeze test only shortens the original depth bound.
        z$packet37 <- tryCatch(.c37_setup_packet(z),error=function(e)NULL)
        eps <- gmp::as.bigq(z$mesh_target)
        z$cubic35 <- .c35_cubic(z,eps)
    }
    scale <- min(8L,1L+(nrow(z$data)-1L)%/%64L)
    z$allocation <- list(enabled=unname(adaptive),legacy_batches=legacy_batches,
        ordinary=0L,requested=0L,
        rounds=0L,lifted=0,quantum=256L%/%scale,maximum=2048L%/%scale,
        limit=16384L%/%scale,weak=0L,wait=0L,stopped=FALSE,history=list())
    z
}

.c37_verify <- function(X,certificate,seconds) {
    .c37_check(certificate)
    if(!identical(X,certificate$data,num.eq=FALSE))return(FALSE)
    first <- certificate[["initial_seed"]]
    if(is.null(first))first <- certificate$seed
    .flag(certificate$allocation$enabled,"adaptive")
    batches <- certificate$batches
    prefix <- certificate$allocation$legacy_batches
    if(!is.integer(prefix)||length(prefix)!=1L||prefix<0L||prefix>=length(batches)||
       (prefix>0L && !certificate$allocation$enabled))return(FALSE)
    before38 <- certificate[["stationary38"]]
    if(!is.null(before38) && (!is.integer(before38)||length(before38)!=1L||
       is.na(before38)||before38<prefix||before38>=length(batches)))return(FALSE)
    z <- .c36_init(X,first,seconds,batches[[1L]]$target,replay=TRUE)
    for(i in seq_along(batches)){
        if(i==prefix+1L)z <- .c37_promote(z,certificate$allocation$enabled,prefix)
        if(!is.null(before38) && i==before38+1L)z <- .c38_promote(z)
        b <- batches[[i]]
        z <- .c35_batch(z,b$target,b$steps)
    }
    if(!is.null(z[["initial_seed"]])){
        # As in verifyTreePN, compare every proof field, excluding timing.
        # Only the last extension's elapsed time can differ after replay.
        .tree_guard(certificate$seed,X)
        z$seed$elapsed <- certificate$seed$elapsed
        z$seed$checksum <- .tree_digest(z$seed)
        z$checksum <- .tree_digest(z)
    }
    identical(z,certificate,num.eq=FALSE)
}

# Only a live ordinary cell at the joint bottleneck can request service.
# At capacity the least key is sometimes a deferred sibling, not the top.
.c37_binding <- function(size,heap,stack,l) {
    q <- gmp::as.bigq
    if(size && heap[["1"]]$f==4L && q(heap[["1"]]$lb)<=l)return(TRUE)
    if(length(stack) && q(stack[[length(stack)]]$least)<=l)
        for(v in stack)if(v$f==4L && q(v$lb)<=l)return(TRUE)
    FALSE
}

.c37_extend <- function(z,done,u,l,eps) {
    q <- gmp::as.bigq
    a <- z$allocation
    s <- z$seed
    old <- q(s$proof$family_lower[["ordinary"]])
    gap <- u-l
    # Avoid chasing a family floor when the physical cover already cuts
    # its deficit by more than half. The floating cap schedules work only.
    if(u-old<=eps || u-old>2L*gap)return(z)
    cap <- min(s$control$gap_cap,max(1e-13,as.numeric(
             min(q(s$control$gap_cap),q(s$upper)-u+eps))))
    if(q(s$upper)-old<=q(cap))return(z)
    asked <- min(a$quantum,a$limit-a$requested)
    # No wall-clock decisions in the allocator. One finite quantum per
    # completion turn, then mandatory completion if the gap is still open.
    advance <- if(is.null(z[["stationary38"]])).c36_interior else .c38_interior
    v <- tryCatch(advance(z$data,s,steps=asked,gap_cap=cap,
                          seconds=1e8),error=function(e)NULL)
    used <- 0L
    fresh <- old
    if(!is.null(v)){
        used <- as.integer(v$proof$trees$ordinary$meta[["iterations"]]-
                           s$proof$trees$ordinary$meta[["iterations"]])
        fresh <- q(v$proof$family_lower[["ordinary"]])
        if(is.na(used)||used<0L||used>asked||fresh<old||v$upper!=s$upper)
            .bad("Invalid ordinary extension.","internal_error")
        if(used>0L){
            if(is.null(z[["initial_seed"]]))z$initial_seed <- s
            z$seed <- v
        }
    }
    a$ordinary <- a$ordinary+used
    a$requested <- a$requested+asked
    a$rounds <- a$rounds+1L
    a$history[[a$rounds]] <- list(event=as.character(gmp::as.bigz(z$events)+done),
        target=z$target,upper=as.character(u),lower=as.character(l),
        asked=asked,used=used,before=as.character(old),after=as.character(fresh),
        refused=is.null(v))
    if(256L*(fresh-old)>=gap){
        a$quantum <- min(a$maximum,2L*a$quantum)
        a$weak <- 0L
    }else{
        a$quantum <- max(a$maximum%/%8L,a$quantum%/%2L)
        a$weak <- a$weak+1L
        a$wait <- bitwShiftL(1L,a$weak)-1L
    }
    a$stopped <- used==0L || a$weak>=4L || a$requested>=a$limit
    z$allocation <- a
    z
}

# Intersection with a family-wide lower bound does not require a new
# shape hull. Ancestor supports and all geometry bounds remain valid.
.c37_lift <- function(cells,floor,family=4L) {
    q <- gmp::as.bigq
    j <- which(vapply(cells,function(v)v$f==family,logical(1L)))
    if(length(j)){
        key <- q(vapply(cells[j],function(v)v$lb,""))
        j <- j[key<floor]
        b <- as.character(floor)
        for(i in j)cells[[i]]$lb <- b
    }
    list(cells=cells,lifted=length(j))
}

.c37_stage <- function(z,eps){
    # On critical data the triangular metric can deteriorate with the
    # clipping cutoff. Compare both certified path counts at initial staging.
    # Lock the chart thereafter so any inherited witness retains its map.
    x <- .c36_stage(z,eps)
    if(z$geometry$status=="critical" && z$stages==0L &&
       x$chart=="cholesky" && length(x$queue)){
        z$group37 <- TRUE
        y <- tryCatch(.c36_stage(z,eps),error=function(e)NULL)
        if(!is.null(y) && y$chart=="group" && length(y$queue)){
            caps <- c(cholesky=x$path_limit,group=y$path_limit)
            if(y$path_limit<x$path_limit)x <- y
            x$chart_limits37 <- caps
            x$dimensions["reduced"] <- length(x$request$count)
            if(x$chart=="cholesky")x$dimensions["reduced"] <- (ncol(x$data)*(ncol(x$data)+3L))%/%2L
        }
    }
    z <- x
    z$packet37 <- tryCatch(.c37_setup_packet(z),error=function(e)NULL)
    z
}

.c37_first_turn <- function(z){
    i <- z$allocation$legacy_batches+1L
    while(i<length(z$batches)){
        if(z$batches[[i]]$steps>0L)return(FALSE)
        i <- i+1L
    }
    TRUE
}
