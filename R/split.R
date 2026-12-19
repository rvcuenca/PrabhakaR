# Scheduling only. No extrapolated objective can displace a measured point.
# Called near the end of the request budget and after terminal base turns.
.ap_reserve <- function(first,paths,finished,depth,alive,gain,opt) {
    cap <- opt$calls
    decision <- function(why,n=cap) list(reason=why,hold=as.integer(min(cap,n)))
    if (any(depth<0L)) return(decision("unvisited",0L))
    Q <- gmp::as.bigq
    # A completed path may have been polished since its last base iteration.
    ok <- vapply(paths,function(z) identical(z$status,"candidate"),TRUE)
    ids <- c(if (first$status=="candidate") 0L,unname(which(ok)))
    if (!length(ids)) return(decision("no_candidate",0L))
    endpoint <- function(i) {
        if (i>0L && is.null(finished[[i]])) {
            b <- paths[[i]]$best
            return(c(b$lo,b$hi))
        }
        z <- if (i==0L) first else finished[[i]]
        k <- nrow(z$trace)
        Q(c(z$trace$lower[k],z$trace$upper[k]))
    }
    boxes <- lapply(ids,endpoint)
    lo <- do.call(c,lapply(boxes,"[",1L))
    hi <- do.call(c,lapply(boxes,"[",2L))
    u <- min(hi)
    if (sum(lo<=u)>1L) return(decision("overlap"))
    if (!opt$steps) return(decision("rank_separated",0L))
    winner <- ids[which(hi==u)[1L]]
    # Four requests can cover an anchor, a derivative, a trial and its check.
    # Keep this margin in case a new winner appears on the next turn.
    z <- if (winner==0L) first else finished[[winner]]
    r <- z$optimality
    if (!is.null(r) && r$first_order!="unavailable" &&
        is.null(r$negative_curvature) && Q(r$residual_upper)<=Q(opt$target))
        return(decision("target_met",4L))
    # Protect up to four undamped steps for a newly leading challenger.
    # The initial path has already had a full opportunity to polish.
    margin <- if (winner==0L) min(6L,2L+2L*opt$steps) else
        2L+2L*min(4L,opt$steps)
    # Multiple bounded coordinates can require a geometry trial and a
    # separate shape poll at every step, even without backtracking.
    if (length(first$bounds)>1L) margin <- 2L+3L*min(4L,opt$steps)
    if (any(alive & depth<2L)) return(decision("pilot",margin))
    for (j in which(alive)) {
        if (j!=winner && !is.null(gain[[j]]) &&
            paths[[j]]$best$hi-2L*gain[[j]]<u)
            return(decision("closing_gap",margin))
    }
    decision("refine")
}

# Give the first pilot iteration to a distinct location. Scaling before
# subtraction avoids overflow. Distances never enter an NLL comparison.
.ap_remote <- function(first,paths,eligible) {
    m <- first$model
    s <- sqrt(diag(m$Omega))
    dist <- vapply(eligible,function(j) {
        z <- paths[[j]]$best$model
        t <- sqrt(diag(z$Omega))
        u <- pmax(abs(m$mu),abs(z$mu),s,t)
        delta <- abs(m$mu/u-z$mu/u)
        sum(delta/pmax(.Machine$double.xmin,delta+s/u+t/u))
    },0)
    eligible[which.max(dist)]
}
