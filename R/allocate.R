# Every scheduling turn uses the same stateful search as fitPN. A call
# counts even on numerical refusal. Failed construction uses no evaluator.
.ap_units <- function(z) {
    if (is.null(z)) return(0L)
    z$evaluations+z$iterations+
        if (is.null(z$derivative_evaluations)) 0L else z$derivative_evaluations
}

.ap_blank <- function(status) {
    skipped <- status=="unvisited"
    list(status=status,reason=if (skipped) "budget_limit" else "construction_limit",
         model=NULL,evaluation=NULL,trace=NULL,iterations=0L,evaluations=0L,
         refusals=as.integer(!skipped))
}

.ap_work <- function(fits) {
    scalar <- unname(vapply(fits,function(z) z$evaluations,0L))
    posterior <- unname(vapply(fits,function(z) z$iterations,0L))
    units <- unname(vapply(fits,.ap_units,0L))
    data.frame(start=as.character(names(fits)),scalar=scalar,posterior=posterior,
               derivative=units-scalar-posterior,units=units,stringsAsFactors=FALSE)
}

# More than one point can overlap the reference. Minimizing the upper
# endpoint alone cannot then justify replacing the reference.
.ap_protect <- function(fits) {
    r <- .sp_rank(fits)
    r$protection <- "unavailable"
    if (!identical(fits$initial$status,"candidate")) return(r)
    tab <- r$comparison
    Q <- gmp::as.bigq
    j <- match(r$selected,tab$start)
    if (j!=1L && Q(tab$upper[j])<Q(tab$lower[1L])) {
        r$protection <- "improved"
        return(r)
    }
    r$protection <- "retained"
    if (j!=1L) {
        ok <- tab$status=="candidate"
        tab$comparison[ok] <- ifelse(Q(tab$lower[ok])>Q(tab$upper[1L]),
                                     "strictly_worse","overlap")
        tab$comparison[1L] <- "selected"
        r$selected <- "initial"
        r$comparison <- tab
        r$ranking <- if (all(ok)) "overlap" else "partial"
        r$strict_best_among_returned_points <- FALSE
    }
    r
}

# Process CPU excludes child processes. A closed gate never reopens.
.ap_cpu_now <- function() {
    t <- proc.time()
    t[[1L]]+t[[2L]]
}

.ap_timer <- function(limit,read=.ap_cpu_now) {
    start <- read()
    last <- start
    stopped <- FALSE
    used <- function() {
        now <- read()
        if (!is.finite(now) || !is.finite(last) || now<last)
            .bad("Process CPU time is unavailable or decreased.","RESOURCE_EXHAUSTED")
        last <<- now
        now-start
    }
    expired <- function() {
        if (!stopped && used()>=limit) stopped <<- TRUE
        stopped
    }
    list(expired=expired,report=function() list(limit=limit,used=used(),stopped=stopped))
}

.ap_pick <- function(index,depth,paths,strategy,turn) {
    if (length(index)==1L || strategy=="sequential") return(index[1L])
    # Unseen paths have depth -1. Give each live challenger a short
    # pilot before concentrating, retaining a periodic exploration turn.
    k <- index[which.min(depth[index])]
    if (strategy=="balanced" || depth[k]<2L || turn%%4L==3L) return(k)
    hi <- do.call(c,unname(lapply(paths[index],function(p) p$best$hi)))
    if (strategy=="progress" && turn%%4L<2L) {
        # Project the last full iteration twice. Never use this score
        # to accept a step, eliminate a path or rank the returned points.
        old <- do.call(c,unname(lapply(paths[index],function(p) p$previous_upper)))
        hi <- hi-2L*(old-hi)
    }
    index[which(hi==min(hi))[1L]]
}

.ap_extra <- function(ctx,plans,strategy,budget,polish,rel_tol,expired=NULL,
                      flex=NULL,first=NULL,guard=NULL) {
    out <- ctx$out
    X <- ctx$X
    n <- length(plans)
    paths <- setNames(vector("list",n),names(plans))
    alive <- rep(TRUE,n)
    depth <- rep(-1L,n)
    # The fixed policy retains its diagnostic reserve. The dynamic one
    # can spend this unit on coverage and checks for a surplus at the end.
    dynamic <- !is.null(flex)
    protected <- !is.null(guard)
    pilot <- 0L
    pending <- rep(FALSE,n)
    if (protected && budget>guard$floor && n && ctx$max_iter &&
        strategy %in% c("adaptive","progress") &&
        (is.null(expired) || !expired())) pilot <- .ap_pilot(X,first,plans)
    reserve <- as.integer(!dynamic && n>0L && budget>=2L)
    decisions <- list()
    gain <- vector("list",n)
    # A posterior, up to two geometry trials and both sides per shape.
    block <- 3L+2L*length(out$bounds)
    free <- function(stage) {
        if (!dynamic || (stage=="base" && left>=flex$calls+block)) return(left)
        if (protected) {
            a <- if (any(alive & depth<1L)) list(reason="coverage",hold=guard$floor) else
                list(reason="reserve",hold=flex$calls)
        } else a <- .ap_reserve(first,paths,finished,depth,alive,gain,flex)
        # Polishing cannot consume the one request per unseen path.
        hold <- if (stage=="polish") max(a$hold,if (any(depth<0L)) sum(depth<0L)+flex$calls else 0L) else a$hold
        decisions[[length(decisions)+1L]] <<- list(stage=stage,spent=budget-reserve-left,
            available=left,reason=a$reason,held=as.integer(min(hold,left)))
        max(0L,left-hold)
    }
    finished <- vector("list",n)
    left <- budget-reserve
    turn <- 0L
    # At most one initialization and max_iter turns per path, plus one polish block per path and a final assessment.
    ix <- cost <- integer(n*(ctx$max_iter+2L)+1L)
    action <- character(length(ix))
    j <- 0L
    while (left>0L && any(alive)) {
        eligible <- which(alive)
        room <- free("base")
        if (room<=0L) break
        k <- if (protected && pilot>0L && alive[pilot] && depth[pilot]<1L &&
            (depth[pilot]<0L || room>=2L)) pilot else
            if (dynamic && any(depth<0L)) which(depth<0L)[1L] else
            if (protected && any(alive & depth==0L)) which(alive & depth==0L)[1L] else
            if (!protected && dynamic && first$status=="candidate" && all(depth==0L) &&
                strategy %in% c("adaptive","progress")) .ap_remote(first,paths,eligible)
            else .ap_pick(eligible,depth,paths,strategy,turn)
        # A partial posterior step cannot improve a fit. Do not skip
        # ahead to another seed, which would change the task sequence.
        if (room<2L && depth[k]>=0L) break
        if (strategy %in% c("adaptive","progress") && min(depth[eligible])>=2L)
            turn <- turn+1L
        prior <- paths[[k]]
        start <- is.null(prior)
        p <- plans[[k]]
        if (start && !is.null(p)) p <- .fitpn_labels(p,X)
        # A staged call starts exactly one scalar or one posterior.
        # Subsequent scalar trials check the same gate internally.
        if (!is.null(expired) && expired()) break
        if (is.null(p)) z <- .ap_blank("unresolved")
        else {
            z <- .fitpn_search(X,p,out$bounds,depth[k]+1L,rel_tol,ctx$batch,
                               staged=TRUE,resume=prior,allowance=room,expired=expired)
            if (dynamic && !protected && !start) gain[[k]] <- prior$best$hi-z$best$hi
            if (strategy=="progress" && !start) z$previous_upper <- prior$best$hi
        }
        j <- j+1L
        ix[j] <- k
        action[j] <- if (start) "start" else "iteration"
        cost[j] <- .ap_units(z)-.ap_units(prior)
        stopifnot(cost[j]>=0L,cost[j]<=room)
        left <- left-cost[j]
        if (protected && depth[k]<1L)
            guard$coverage <- .ap_coverage(guard$coverage,k,z,start,ctx$max_iter>0L)
        paths[[k]] <- z
        depth[k] <- z$iterations
        alive[k] <- z$status=="candidate" && z$reason=="iteration_limit" &&
                    z$iterations<ctx$max_iter
        stopifnot(cost[j]>0L || !alive[k])
        if (!alive[k] && polish>0L && z$status=="candidate" &&
            z$reason!="budget_limit") pending[k] <- TRUE
        # In protected mode even an early terminating challenger waits
        # until all other eligible paths have had a first turn.
        if (protected && any(alive & depth<1L)) next
        for (k in which(pending)) {
            pending[k] <- FALSE
            if (left<=0L) break
            z <- paths[[k]]
            room <- free("polish")
            if (room<=0L) next
            f <- .sp_refine(X,.fitpn_result(z),out$bounds,ctx$batch,polish,allowance=room,expired=expired)
            if (!is.null(expired) && f$derivative_evaluations==0L) break
            j <- j+1L
            ix[j] <- k
            action[j] <- "polish"
            cost[j] <- .ap_units(f)-.ap_units(z)
            stopifnot(cost[j]>0L,cost[j]<=room)
            left <- left-cost[j]
            finished[[k]] <- f
        }
    }
    for (k in seq_along(paths)) {
        z <- paths[[k]]
        if (is.null(z)) z <- .ap_blank("unvisited")
        if (alive[k] && z$status=="candidate") z$reason <- "budget_limit"
        z <- if (is.null(finished[[k]])) .fitpn_result(z) else finished[[k]]
        if (z$status=="candidate" && is.null(z$polish_steps)) {
            z$polish_steps <- 0L
            z$polish_reason <- if (polish>0L) "budget_limit" else "disabled"
            z$derivative_evaluations <- 0L
            z$negative_steps <- list()
        }
        info <- out
        info["start"] <- plans[k]
        paths[[k]] <- c(info,z)
    }
    left <- left+reserve
    # A truncated polish may have ended directly after an accepted
    # trial. A fresh assessment, if affordable, is always for that point.
    winner <- .sp_rank(paths)$selected
    if (!is.null(winner) && left>0L && (!dynamic || left>flex$calls) &&
        is.null(paths[[winner]]$optimality) &&
        (is.null(expired) || !expired())) {
        k <- match(winner,names(paths))
        z <- paths[[k]]
        z$optimality <- .sp_assess(X,z$model,out$bounds,ctx$batch)$report
        z$derivative_evaluations <- z$derivative_evaluations+1L
        j <- j+1L
        ix[j] <- k
        action[j] <- "refine"
        cost[j] <- 1L
        left <- left-1L
        paths[[k]] <- z
    }
    rows <- seq_len(j)
    log <- data.frame(start=as.character(names(plans)[ix[rows]]),
                      action=action[rows],units=cost[rows],used=cumsum(cost[rows]),
                      stringsAsFactors=FALSE)
    list(fits=paths,allocation=log,spent=budget-left,decisions=decisions,guard=guard)
}

allocatePN <- function(x,model,...,scope="fixed",bounds=NULL,starts=NULL,
                       auto=4L,max_iter=50L,max_flats=10000L,rel_tol=1e-8,
                       tol="1e-10",polish=3L,budget=64L,strategy="adaptive",
                       cpu_seconds=NULL,finish=NULL,split="fixed",rescue=0L) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
        names(formals(allocatePN)),...length(),2L,
        c(scope=missing(scope),bounds=missing(bounds),starts=missing(starts),
          auto=missing(auto),max_iter=missing(max_iter),max_flats=missing(max_flats),
          rel_tol=missing(rel_tol),tol=missing(tol),polish=missing(polish),
          budget=missing(budget),strategy=missing(strategy),cpu_seconds=missing(cpu_seconds),
          finish=missing(finish),split=missing(split),rescue=missing(rescue)))
    if (missing(x) || missing(model)) .bad("Supply x and model.")
    budget <- .fitpn_count(budget,"budget",1000000L)
    total <- budget
    rescue <- .fitpn_count(rescue,"rescue",min(256L,budget))
    budget <- budget-rescue
    opt <- .fn_options(finish,budget)
    if (rescue>0L && is.null(opt)) .bad("Positive rescue requires finish.")
    split <- .choice(split,c("fixed","adaptive","protected"),"split")
    adaptive <- split!="fixed"
    protected <- split=="protected"
    if (adaptive && is.null(opt)) .bad(paste("The",split,"split requires finish."))
    flex <- if (adaptive && (protected || opt$calls>0L)) opt
    decisions <- list()
    explore <- if (is.null(opt) || adaptive) budget else budget-opt$calls
    timer <- NULL
    strategy <- .choice(strategy,c("adaptive","balanced","sequential","progress"),"strategy")
    timed <- !is.null(cpu_seconds)
    if (timed) {
        if (!.finite_scalar(cpu_seconds) || cpu_seconds<0)
            .bad("cpu_seconds must be NULL or one finite nonnegative number.")
        cpu_seconds <- as.double(cpu_seconds)
        cpu <- list(limit=cpu_seconds,used=0,stopped=FALSE)
    }
    ctx <- .sp_setup(x,model,scope,bounds,max_iter,max_flats,rel_tol,tol,starts,auto,polish)
    auto <- ctx$auto
    polish <- ctx$polish
    out <- ctx$out
    if (rescue>0L && (out$scope!="fixed" || out$family!="student" || out$d>8L))
        .bad("Positive rescue requires fixed Student shape and d <= 8.")
    guard <- if (protected) .ap_guard(ctx,auto,opt,budget)
    .fitpn_cached(ctx,{
        state <- out$existence$status
        fits <- list()
        allocation <- data.frame(start=character(),action=character(),units=integer(),
                                 used=integer(),stringsAsFactors=FALSE)
        spent <- 0L
        if (state=="attained") {
            X <- ctx$X
            first <- .fitpn_single(ctx,rel_tol,tol)
            if (first$status=="candidate")
                first <- .sp_refine(X,first,out$bounds,ctx$batch,polish)
            timer <- if (timed) .ap_timer(cpu_seconds)
            plans <- ctx$plans[-1L]
            if (auto>0L) {
                more <- if (explore>0L && (!protected || explore>guard$floor) &&
                            (!timed || !timer$expired()))
                    .sp_generate(X,out$start,out$bounds,auto,timer$expired) else
                    setNames(vector("list",auto),paste0("auto",seq_len(auto)))
                plans <- c(plans,more)
            }
            extra <- .ap_extra(ctx,plans,strategy,explore,polish,rel_tol,timer$expired,flex,first,guard)
            guard <- extra$guard
            decisions <- extra$decisions
            if (timed) cpu <- timer$report()
            fits <- c(list(initial=first),extra$fits)
            allocation <- extra$allocation
            spent <- extra$spent
        }
        work <- .ap_work(fits)
        stopifnot(spent>=0L,spent<=budget,spent==sum(work$units[-1L]),
                  spent==sum(allocation$units))
        rank <- .ap_protect(fits)
        result <- c(.sp_result(out,rank,fits),list(strategy=strategy,budget=budget,
            spent=spent,remaining=budget-spent,work=work,allocation=allocation))
        if (!is.null(opt)) {
            if (adaptive) {
                n <- min(opt$calls,budget-spent)
                result$split <- list(policy=split,maximum=opt$calls,allocated=n,
                                     released=opt$calls-n,decisions=decisions)
                if (protected) {
                    tab <- guard$coverage
                    guard$complete <- state=="attained" &&
                        all(if (ctx$max_iter) tab$first_turn else tab$priced)
                    stopifnot(n>=guard$floor)
                    result$split <- c(result$split,guard)
                }
                opt$calls <- n
            }
            result$finish <- .fn_finish(ctx,result,opt,timer$expired)
            result$exploration_spent <- spent
            result$spent <- spent+result$finish$spent
            result$remaining <- budget-result$spent
            stopifnot(result$spent<=budget,spent<=explore)
            if (rescue>0L) {
                result$rescue <- .rs_run(ctx,result,rescue,timer$expired)
                result$spent <- result$spent+result$rescue$spent
                result$budget <- total
                result$remaining <- total-result$spent
                if (protected) result$split$required <- result$split$required+rescue
                stopifnot(result$spent<=total)
            }
            if (!is.null(timer)) cpu <- timer$report()
        }
        if (timed) result$cpu <- cpu
        result
    })
}
