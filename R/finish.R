# Post-search comparison and descent. All starting intervals come from this
# call. No user-supplied trace, model identifier or optimizer state is trusted.
.fn_options <- function(x,cap=4096L) {
    if (is.null(x)) return(NULL)
    if (!is.list(x)) .bad("finish must be NULL or a named list.")
    fields <- .fields(x)
    if (!"calls" %in% fields || !all(fields %in% c("calls","steps","target","joint","backtrack")))
        .bad("Supply calls and optionally steps, target, joint and backtrack in finish.")
    calls <- .fitpn_count(x[["calls"]],"finish calls",min(4096L,cap))
    steps <- if ("steps" %in% fields) .fitpn_count(x[["steps"]],"finish steps",32L) else 4L
    target <- if ("target" %in% fields) x[["target"]] else 1e-9
    if (!.finite_scalar(target) || target<0) .bad("Invalid finish target.")
    joint <- if ("joint" %in% fields) x[["joint"]] else FALSE
    .flag(joint,"finish joint")
    backtrack <- if ("backtrack" %in% fields) x[["backtrack"]] else FALSE
    .flag(backtrack,"finish backtrack")
    if (backtrack && !joint) .bad("finish backtrack requires joint = TRUE.")
    list(calls=calls,steps=steps,target=as.double(target),joint=unname(joint),
         backtrack=unname(backtrack))
}

.fn_interval <- function(z,m) {
    if (!identical(z$status,"certified") || !identical(attr(z,"model"),m))
        .bad("Mismatched finish evaluation.","INTERNAL_ERROR")
    v <- .sp_q(z$value)
    e <- .sp_q(z$abs_error)
    stopifnot(length(v)==1L,length(e)==1L,e>=0L)
    c(v-e,v+e)
}

.fn_intersect <- function(a,b) {
    lo <- max(a[1L],b[1L])
    hi <- min(a[2L],b[2L])
    if (!isTRUE(lo<=hi)) .bad("Disjoint endpoint enclosures.","INTERNAL_ERROR")
    c(lo,hi)
}

# Protect the incumbent until strictly dominated. An unresolved path is
# never a witness for a strict win. The candidate set can shrink on repricing.
.fn_rank <- function(box,incumbent,complete) {
    lo <- do.call(c,unname(lapply(box,"[",1L)))
    hi <- do.call(c,unname(lapply(box,"[",2L)))
    best <- which(hi==min(hi))[1L]
    keep <- which(lo<=hi[best])
    if (!incumbent %in% keep) incumbent <- best
    ids <- names(box)
    strict <- complete && length(box)>1L && length(keep)==1L
    list(index=incumbent,selected=ids[incumbent],contenders=ids[keep],
         ranking=if (!complete) "partial" else if (length(box)==1L) "single" else
            if (strict) "strict" else "overlap",
         strict_best_among_returned_points=strict,
         bounds=data.frame(start=ids,lower=as.character(lo),upper=as.character(hi),
                           stringsAsFactors=FALSE))
}

# A certified KKT sign chooses the side of a shape poll. Retain all other
# (possibly rational) shape entries. Geometry remains in log-Cholesky coordinates.
.fn_shape <- function(m,score,bounds,fraction) {
    idx <- which(score$condition=="violated")
    if (!length(idx)) return(NULL)
    Q <- gmp::as.bigq
    lo <- Q(score$lower[idx])
    hi <- Q(score$upper[idx])
    gain <- abs(lo)
    gain[hi<0L] <- -hi[hi<0L]
    k <- idx[which(gain==max(gain))[1L]]
    key <- score$coordinate[k]
    ab <- bounds[[key]]
    s <- as.list(m$shape)
    x <- s[[key]]
    if (!.num(x)) x <- as.numeric(.fg_gmp_q(pcm_pnd_scalar(x,"shape")))
    edge <- if (Q(score$lower[k])>0L) ab[1L] else ab[2L]
    s[[key]] <- max(ab[1L],min(ab[2L],x+(edge-x)*fraction))
    .fitpn_spec(m,m$mu,m$Omega,s,TRUE)
}

# Student only. For a positive definite numerical Hessian, eliminate
# geometry, clip the single free shape coordinate and solve again with
# that increment fixed. This is a proposal, never a curvature certificate.
.fn_joint <- function(m,a,ab) {
    rho <- 1/as.numeric(.sp_values(.resolve(m,compact=TRUE)$law)$a)
    if (!is.finite(rho) || rho<=0) return(NULL)
    d <- c(rho,a$dir$scale)
    k <- length(d)
    H <- matrix(as.numeric(a$jet$value$hessian),k,k)
    A <- d*t(d*H)
    g <- d*as.numeric(a$jet$value$gradient)
    if (any(!is.finite(A)) || any(!is.finite(g))) return(NULL)
    solvePD <- function(M,u) {
        U <- chol(M)
        backsolve(U,forwardsolve(t(U),u))
    }
    z <- tryCatch(solvePD(A,-g),error=function(e) NULL)
    if (is.null(z) || any(!is.finite(z))) return(NULL)
    low <- 1/ab[2L]
    high <- 1/ab[1L]
    r <- max(low,min(high,rho*(1+z[1L])))
    if (!is.finite(r) || r<=0 || r==rho) return(NULL)
    delta <- (r-rho)/rho
    if (!is.finite(delta)) return(NULL)
    step <- tryCatch(solvePD(A[-1L,-1L],-g[-1L]-A[-1L,1L]*delta),
                     error=function(e) NULL)
    if (is.null(step) || any(!is.finite(step))) return(NULL)
    dir <- a$dir
    dir$step <- d[-1L]*step
    if (any(!is.finite(dir$step))) return(NULL)
    list(dir=dir,rho=rho,to=r,ab=ab,cap=1/max(1,max(abs(step))))
}

.fn_joint_trial <- function(m,z,t) {
    w <- t*z$cap
    r <- if (w==1) z$to else z$rho+w*(z$to-z$rho)
    ab <- z$ab
    value <- if (r<=1/ab[2L]) ab[2L] else if (r>=1/ab[1L]) ab[1L] else
        max(ab[1L],min(ab[2L],1/r))
    m$shape <- list(a=value)
    .sp_trial(m,z$dir,w)
}

.fn_finish <- function(ctx,result,opt,expired=NULL) {
    ids <- names(result$fits)[vapply(result$fits,function(f) f$status=="candidate",TRUE)]
    ledger <- list()
    accepted <- list()
    if (!length(ids)) return(list(status=result$status,selected=NULL,model=NULL,
        evaluation=NULL,optimality=NULL,spent=0L,calls=opt$calls,steps=0L,
        ranking="no_candidate",reason="no_candidate",receipts=list(),accepted=list(),
        strict_best_among_returned_points=FALSE,global_optimality_certified=FALSE))
    fits <- result$fits[ids]
    box <- lapply(fits,function(f) {
        a <- .fn_interval(f$evaluation,f$model)
        k <- nrow(f$trace)
        stopifnot(a[1L]==gmp::as.bigq(f$trace$lower[k]),a[2L]==gmp::as.bigq(f$trace$upper[k]))
        a
    })
    complete <- length(ids)==length(result$fits)
    rank <- .fn_rank(box,match(result$selected,ids),complete)
    X <- ctx$X
    bounds <- ctx$out$bounds
    used <- 0L
    timed <- FALSE
    available <- function(n=1L) {
        if (used+n>opt$calls || timed) return(FALSE)
        if (!is.null(expired) && expired()) timed <<- TRUE
        !timed
    }
    # All accepted trial prices must also meet the caller's original tolerance.
    batch <- function(digits) {
        b <- ctx$batch
        eps <- gmp::as.bigq(10L)^(-digits)
        if (eps<b$eps) {
            b$eps <- eps
            b$tol <- paste0("1e-",digits)
        }
        b$finish_scalar <- TRUE
        b
    }
    price <- function(i,p,b,action) {
        used <<- used+1L
        z <- .fitpn_numeric(.fitpn_measure(b,p))
        a <- if (!is.null(z)) .fn_interval(z$evaluation,p$record)
        if (!is.null(z) && (!identical(z$model,p$record) ||
            !isTRUE(a[1L]==z$lo) || !isTRUE(a[2L]==z$hi)))
            .bad("Mismatched trial bounds.","INTERNAL_ERROR")
        ledger[[used]] <<- list(start=ids[i],action=action,tol=b$tol,
            model=p$record,ok=!is.null(z),interval=as.character(a))
        z
    }
    for (digits in c(26L,42L,60L)) {
        if (length(rank$contenders)<2L || !available()) break
        b <- batch(digits)
        if (b$eps>=ctx$batch$eps) next
        for (id in rank$contenders) {
            if (!id %in% rank$contenders) next
            i <- match(id,ids)
            p <- .resolve(fits[[i]]$model,compact=TRUE)
            if (!available()) break
            z <- price(i,p,b,"reprice")
            if (is.null(z)) next
            box[[i]] <- .fn_intersect(box[[i]],c(z$lo,z$hi))
            fits[[i]]$evaluation <- z$evaluation
            rank <- .fn_rank(box,rank$index,complete)
        }
    }
    i <- rank$index
    f <- fits[[i]]
    reason <- if (opt$steps) "call_limit" else "ranking_only"
    target <- gmp::as.bigq(opt$target)
    b <- batch(26L)
    # Reprice the incumbent if its original uncertainty can mask a Newton
    # decrease. Leave room for the new derivative and a trial plus its check.
    if (opt$steps && box[[i]][2L]-box[[i]][1L]>2L*b$eps && available(4L)) {
        p <- .resolve(f$model,compact=TRUE)
        if (available(4L)) {
            z <- price(i,p,b,"anchor")
            if (!is.null(z)) {
                box[[i]] <- .fn_intersect(box[[i]],c(z$lo,z$hi))
                fits[[i]]$evaluation <- z$evaluation
                rank <- .fn_rank(box,i,complete)
                i <- rank$index
                f <- fits[[i]]
            }
        }
    }
    before <- rank
    while (opt$steps>0L && available()) {
        used <- used+1L
        a <- .sp_assess(X,f$model,bounds,ctx$batch)
        ok <- a$report$first_order!="unavailable"
        ledger[[used]] <- list(start=ids[i],action="assess",tol=ctx$batch$tol,
            model=f$model,ok=ok,report=a$report)
        f$optimality <- a$report
        if (!ok) { reason <- "unavailable"; break }
        neg <- !is.null(a$dir$proof)
        if (!neg && gmp::as.bigq(a$report$residual_upper)<=target) {
            reason <- "target"; break
        }
        if (length(accepted)>=opt$steps) { reason <- "step_limit"; break }
        shape <- any(a$report$shape$condition=="violated")
        large <- NULL
        if (a$report$curvature=="size_limit") {
            if (!available(2L)) { reason <- "call_limit"; break }
            large <- .fn_large(X,f$model,a$jet,bounds,available)
            if (!is.null(large)) {
                ledger[[used]]$proposal <- list(move=large$move,products=large$products,
                    solve=large$solve,shape_solve=large$shape_solve,joint=!is.null(large$joint))
            }
            if (timed) break
        }
        if (!shape && is.null(a$dir) && is.null(large$move) && is.null(large$joint)) {
            reason <- "direction_unavailable"; break
        }
        joint <- if (!neg && !is.null(a$dir) && f$model$family=="student" &&
                     length(bounds)) .fn_joint(f$model,a,bounds$a)
        bounded <- NULL
        if (isTRUE(opt[["joint"]]) && !neg && length(bounds) && !is.null(a$dir) &&
            f$model$family %in% c("linked","beta","ordinary")) {
            if (!available(2L)) { reason <- "call_limit"; break }
            bounded <- .fn_bounded(f$model,bounds,a)
            ledger[[used]]$bounded_joint <- !is.null(bounded)
        }
        chosen <- NULL
        reason <- "no_verified_step"
        moves <- c(if (!is.null(bounded)) "bounded_joint",
                   if (!is.null(joint)) "joint",if (!is.null(a$dir)) a$dir$move,
                   if (!is.null(large$joint)) "student_cg_joint",large$move,
                   if (neg) "reverse",if (shape) "shape")
        # A full geometry fallback may preempt a better joint half-step.
        # Advance the bounded sequence by one tier only when there is
        # room for both joint prices, all full fallbacks and reassessment.
        # Keep the last fallback tier, without a 1/128 joint trial.
        advance <- !is.null(bounded) && isTRUE(opt[["backtrack"]])
        early <- advance && opt$calls-used>=length(moves)+2L
        for (depth in (if (early) -1:6 else 0:6)) {
            if (!available(2L)) { reason <- "call_limit"; break }
            tier <- if (depth<0L) "bounded_joint" else
                if (early && depth==6L) moves[-1L] else moves
            for (move in tier) {
                t <- 2^-(depth+as.integer(early && move=="bounded_joint"))
                p <- if (move=="bounded_joint") .fn_bounded_trial(f$model,bounded,t) else
                    if (move=="joint") .fn_joint_trial(f$model,joint,t) else
                    if (move=="shape") .fn_shape(f$model,a$report$shape,bounds,t) else
                    if (!is.null(large)) .fn_large_trial(f$model,large,t,move=="student_cg_joint") else
                    .sp_trial(f$model,a$dir,if (move=="reverse") -t else t)
                if (is.null(p) || identical(p$record,f$model)) next
                if (!available(2L)) { reason <- "call_limit"; break }
                z <- price(i,p,b,move)
                if (advance && move=="bounded_joint") ledger[[used]]$fraction <- t
                if (!is.null(z) && z$hi<box[[i]][1L] &&
                    (is.null(chosen) || z$hi<chosen$hi)) {
                    chosen <- z
                    pick <- used
                    if (move %in% c("joint","student_cg_joint","bounded_joint")) break
                }
            }
            if (!is.null(chosen) || reason=="call_limit") break
        }
        if (is.null(chosen)) break
        accepted[[length(accepted)+1L]] <- list(call=pick,
            previous_lower=as.character(box[[i]][1L]),upper=as.character(chosen$hi))
        f$model <- chosen$model
        f$evaluation <- chosen$evaluation
        f$optimality <- NULL
        box[[i]] <- c(chosen$lo,chosen$hi)
        reason <- "call_limit"
    }
    rank <- .fn_rank(box,i,complete)
    stopifnot(rank$index==i,used==length(ledger),used<=opt$calls,
              identical(attr(f$evaluation,"model"),f$model))
    c(rank,list(status="candidate",model=f$model,evaluation=f$evaluation,
        optimality=f$optimality,reason=if (timed) "cpu_limit" else reason,
        before=before,calls=opt$calls,spent=used,steps=length(accepted),
        target=opt$target,accepted=accepted,receipts=ledger,
        global_optimality_certified=FALSE))
}
