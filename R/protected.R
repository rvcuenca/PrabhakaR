# The floor protects a number of requests, not a time interval. It allows
# an anchor, an assessment and up to four steps without rejected trials
# or competing prices. A shape poll can add one price per step.
.ap_guard <- function(ctx,auto,opt,budget) {
    ids <- c(as.character(names(ctx$plans)[-1L]),
             if (auto>0L) paste0("auto",seq_len(auto)))
    m <- length(ctx$out$bounds)
    cost <- if (ctx$max_iter) 3L+2L*m else 1L
    floor <- if (opt$steps) min(opt$calls,
        2L+(2L+as.integer(m>0L))*min(4L,opt$steps)) else 0L
    price <- length(ids)*cost
    coverage <- data.frame(start=ids,priced=rep(FALSE,length(ids)),
        first_turn=rep(FALSE,length(ids)),reason=rep(
            if (ctx$out$existence$status=="attained") "unvisited" else "not_attained",
            length(ids)),stringsAsFactors=FALSE)
    list(floor=floor,required=price+opt$calls,
         shortfall=max(0L,price+opt$calls-budget),
         floor_shortfall=max(0L,price+floor-budget),
         coverage=coverage)
}

# Rank a single pilot by separation from the incumbent, attenuated
# outside the data range. Each coordinate contributes
# log((s+t+abs(mu-current))/(s+t+dist(mu,[min X,max X]))).
# Halving prevents overflow for large opposite-signed inputs. The score
# is a scheduling heuristic only, never an objective or an elimination.
.ap_pilot <- function(X,first,plans) {
    ok <- which(!vapply(plans,is.null,TRUE))
    if (!length(ok) || first$status!="candidate") return(0L)
    m <- first$model
    s <- sqrt(diag(m$Omega))
    low <- apply(X,2L,min)
    high <- apply(X,2L,max)
    score <- vapply(ok,function(k) {
        p <- plans[[k]]
        mu <- p$mu
        side <- pmin(high,pmax(low,mu))
        h <- (s+sqrt(diag(p$Omega)))/2
        sum(log(h+abs(mu/2-m$mu/2))-log(h+abs(mu/2-side/2)))
    },0)
    if (any(!is.finite(score))) return(0L)
    unname(ok[which.max(score)])
}

# Capture the first iteration before a later cutoff or refusal can
# overwrite its reason. A posterior request alone is not a full turn.
.ap_coverage <- function(tab,k,z,start,iterate) {
    if (start) tab$priced[k] <- z$status=="candidate"
    if (!start)
        tab$first_turn[k] <- z$status=="candidate" && z$iterations==1L &&
            z$refusals==0L && z$reason!="budget_limit"
    tab$reason[k] <- if (tab$first_turn[k]) "complete" else
        if (start && tab$priced[k]) {
            if (iterate) "price_only" else "iteration_disabled"
        } else if (z$reason=="budget_limit") "interrupted" else
            if (z$reason=="construction_limit") z$reason else "refusal"
    tab
}
