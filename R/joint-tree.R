# Checkpoints are ordinary R values. Every extension is a transaction. The
# checksum catches accidental edits, while verification reruns the proof.
.tree_digest <- function(z) {
    z$checksum <- NULL
    f <- tempfile()
    on.exit(unlink(f))
    writeBin(serialize(z,NULL,version=2L),f)
    value <- unname(tools::md5sum(f))
    if (is.na(value)) .bad("Could not checksum the tree.","internal_error")
    value
}
.tree_guard <- function(z,X=NULL) {
    if (!is.list(z) || is.object(z) || anyDuplicated(names(z)) ||
        !identical(z[["schema"]],3L) || !.valid_tag(z[["engine"]],.tree_tags) ||
        !identical(z[["domain"]][["id"]],"prototype") ||
        !identical(z[["attainment"]],"attained") ||
        !identical(z[["global_optimality_certified"]],FALSE) ||
        !identical(names(z[["proof"]][["trees"]]),.families[-1L]) ||
        !identical(z[["checksum"]],.tree_digest(z)))
        .bad("Supply an intact 9029, 9030 or 9031 prototype checkpoint from keep_tree=TRUE.")
    if (identical(z$engine,"PrabhakaR-0.2.0.9029") &&
        ("polish" %in% names(z$proof) ||
         any(vapply(z$control$batches,function(b)
             "method" %in% names(b),logical(1L)))))
        .bad("A legacy checkpoint cannot contain an accelerated operation.")
    if (!identical(z$engine,.model_tag) &&
        any(vapply(z$control$batches,function(b)
            identical(b[["method"]],"interior") ||
            identical(b[["method"]],"interior36") ||
            identical(b[["method"]],"interior38"),logical(1L))))
        .bad("A legacy checkpoint cannot record an interior operation.")
    if (!is.null(X) && !identical(X,z$proof$data,num.eq=FALSE))
        .bad("Checkpoint observations, labels or order differ.")
    closed <- gmp::as.bigq(z$gap)<=gmp::as.bigq(z$control$gap_cap)
    if (!identical(z$global_value_certified,closed) ||
        !identical(z$status,if (closed) "value_certified" else "open_gap") ||
        !.num(z$elapsed) || length(z$elapsed)!=1L || !is.finite(z$elapsed) || z$elapsed<0 ||
        z$lower!=min(z$proof$family_lower) || z$upper<z$lower ||
        .iv_up(gmp::as.bigq(z$upper)-gmp::as.bigq(z$lower))!=z$gap)
        .bad("Inconsistent tree endpoints.")
    invisible(TRUE)
}
.tree_time <- function(start,seconds) {
    t <- seconds-(proc.time()[["elapsed"]]-start)
    if (t<=0) .bad("Time budget exhausted. No new checkpoint committed.","timeout")
    t
}
.tree_code <- function(code) {
    if (!identical(code,0L))
        .bad("Tree operation failed. No new checkpoint committed.",.iv_fail(code))
}
.tree_close <- function(z,start,seconds) {
    q <- gmp::as.bigq
    if (!is.finite(z$lower) || !is.finite(z$upper) || z$upper<z$lower ||
        is.null(z$model)) .bad("Inconsistent tree bounds.","internal_error")
    z$gap <- .iv_up(q(z$upper)-q(z$lower))
    z$global_value_certified <- q(z$gap)<=q(z$control$gap_cap)
    z$status <- if (z$global_value_certified) "value_certified" else "open_gap"
    z$elapsed <- proc.time()[["elapsed"]]-start
    z$checksum <- .tree_digest(z)
    .tree_time(start,seconds)
    z
}
.tree_run <- function(z,f,extra,fair,seconds,gap=-1,accelerate=FALSE) {
    i <- match(f,.families[-1L])
    pr <- z$proof
    prior <- pr$trees[[f]]
    fresh <- is.null(prior)
    cfg <- z$control
    ordinary <- i==4L
    arg <- if (ordinary) c(pr$reference[1:2],if (gap<0) pr$reference[3L] else z$upper,gap)
           else numeric(4L)
    v <- native_joint_tree(pr$data,as.integer(c(cfg$bits,i,cfg$max_steps,extra,fair,fresh,if(accelerate) as.integer(accelerate))),
                          as.double(c(seconds,arg)),if (fresh) list() else prior,
                          if (ordinary) pr$cover else numeric())
    .tree_code(v$code)
    v$code <- NULL
    m <- v$nodes
    keys <- c("id","parent","a_lo","a_hi")
    if (ordinary) {
        colnames(m) <- c(keys,"r_lo","r_hi","lower","lo00","lo01","lo10","lo11",
                         "focus","cost_a","cost_r","alpha_lo","alpha_hi")
        m <- cbind(m,leaf=as.double(!m[,"id"] %in% m[,"parent"]))
        colnames(v$columns) <- c("a","r","student","linked","base","lower","x","y","charge")
        colnames(v$knots) <- c("a","r","alpha","lower","tried","code",
                               "vertex_lower","vertex_upper","iterations")
        names(v$meta) <- c("direct","reuse","refused","steps","linked_attempts","iterations")
        w <- v$summary
        v$summary <- NULL
        if (length(w)!=15L || any(!is.finite(w)) || w[2L]<w[4L] || w[4L]<0 ||
            w[7L]!=sum(m[,"leaf"]) || w[12L]!=nrow(m) || w[6L]!=nrow(v$columns) ||
            w[2L]!=sum(v$knots[,"tried"]) || w[13L]>=w[14L])
            .bad("Invalid ordinary summary.","unresolved")
        z$proof$ordinary <- setNames(w,.iv_ordinary_fields)
        lo <- w[1L]
    } else {
        colnames(m) <- c(keys,"y_lo","y_hi","lower","axis","leaf")
        colnames(v$cache) <- c("a","y","lower")
        w <- v$state
        d <- ncol(pr$data)
        q <- gmp::as.bigq
        if (any(!is.finite(w)) || w[1L]>w[2L] || w[3L]<.5 || w[3L]>32 ||
            (f=="beta" && (w[4L]<1/32 || w[4L]>32)) ||
            (f=="linked" && (q(w[3L])*q(w[4L])<q("1/128") || q(w[3L])*q(w[4L])>q("127/128"))))
            .bad("Invalid family incumbent.","unresolved")
        shape <- switch(f,student=c(a=w[3L]),linked=c(a=w[3L],c=w[4L]),
                        beta=c(a=w[3L],delta=w[4L]))
        mu <- w[5L+seq_len(d)]
        S <- matrix(w[5L+d+seq_len(d*d)],d,d)
        if (!is.null(colnames(pr$data))) {
            names(mu) <- colnames(pr$data)
            dimnames(S) <- list(names(mu),names(mu))
        }
        model <- pn_model(list(family=f,shape=shape,mu=mu,Omega=S))
        if (!identical(shape,model$shape) || !identical(mu,model$mu) || !identical(S,model$Omega))
            .bad("Family geometry failed validation.","model_refusal")
        lo <- w[1L]
        gap_f <- .iv_up(q(w[2L])-q(lo))
        ok <- 100L*q(gap_f)<=1L
        z$proof[[f]] <- list(lower=lo,upper=w[2L],gap=gap_f,model=model,
                             status=if (ok) "value_certified" else "open_gap",
                             global_value_certified=ok,global_optimality_certified=FALSE)
        if (w[2L]<z$upper) {
            z$model <- model
            z$upper <- w[2L]
        }
    }
    if (any(!is.finite(m)) || !any(m[,"leaf"]==1) ||
        min(m[m[,"leaf"]==1,"lower"])!=lo)
        .bad("Incomplete native cover.","unresolved")
    v$nodes <- m
    z$proof$trees[[f]] <- v
    z
}
.tree_update <- function(z) {
    p <- z$proof
    f <- .iv_floors(p$cover,p$gaussian,p$student$lower,p$linked$lower,p$beta$lower)
    f["ordinary"] <- max(f["ordinary"],p$ordinary[["lower"]])
    if (!is.null(p$family_lower) && any(f<p$family_lower))
        .bad("A family bound regressed.","internal_error")
    z$proof$family_lower <- f
    z$lower <- min(f)
    a <- p$cover[p$cover[,4L]>z$upper,1L]
    z$proof$excluded_from <- if (length(a)) min(a) else Inf
    z
}
.tree_start <- function(z,start,seconds) {
    left <- function() .tree_time(start,seconds)
    X <- z$proof$data
    z$schema <- 3L
    z$control$initial_gap <- z$control$gap_cap
    z$control$batches <- list()
    z$proof$trees <- list()
    for (f in .families[2:4]) z <- .tree_run(z,f,0L,FALSE,left())
    z <- .iv_propose(z,X,left,left())
    # Omit the ordinary arguments here. We need the analytic slabs and
    # stationary weights only. The ordinary tree starts exactly once below.
    v <- native_certify_value(X,9L,c(z$upper,-Inf,-Inf,z$control$gap_cap),
                              z$control$bits,z$control$max_steps,left())
    .tree_code(v$code)
    m <- .iv_cover(v)
    if (is.null(m)) .bad("Invalid slab cover.","unresolved")
    z$proof$weights <- cbind(lower=v$wl,upper=v$wh)
    z$proof$cover <- m
    z$proof$gaussian <- v$out[1L]
    # Freeze valid transfer references. Later family improvements are applied
    # to the joint minimum separately, independent of call boundaries.
    z$proof$reference <- c(beta=z$proof$beta$lower,student=z$proof$student$lower,upper=z$upper)
    z <- .tree_run(z,"ordinary",0L,FALSE,left(),z$control$gap_cap)
    .tree_close(.tree_update(z),start,seconds)
}

regionsJointPN <- function(certificate,...,gap=0) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(regionsJointPN)),...length(),1L,c(gap=missing(gap)))
    if (missing(certificate)) .bad("Supply a checkpoint.")
    .tree_guard(certificate)
    .tree_regions(certificate,gap)
}

# Validate the original checkpoint before upgrading its model tags. Use the
# original endpoints again when committing the new batch.
.tree_begin <- function(x,certificate,seconds) {
    if (missing(x) || missing(certificate)) .bad("Supply x and certificate.")
    cfg <- .iv_controls(x,128L,13L,seconds,TRUE)
    .tree_guard(certificate,cfg$X)
    cfg$tree <- .tree_current(certificate)
    cfg
}
.tree_cap <- function(gap_cap,current) {
    if (!.finite_scalar(gap_cap) || gap_cap<=0 || gap_cap>current)
        .bad("Use a positive gap cap no larger than the current cap.")
    as.double(gap_cap)
}
# NULL requests an untargeted refinement. Preserve the native -1 sentinel
# and check a supplied cap against the current family floor at each visit.
.tree_advance <- function(z,f,steps,fair,seconds,gap_cap,mode) {
    q <- gmp::as.bigq
    if (is.null(gap_cap)) gap_cap <- -1
    else if (.iv_up(q(z$upper)-q(z$proof$family_lower[[f]]))<=gap_cap) return(z)
    .tree_update(.tree_run(z,f,steps,fair,seconds,gap_cap,accelerate=mode))
}
.tree_commit <- function(z,prior,batch,start,seconds,fixed_upper=FALSE) {
    if (z$upper>prior$upper || (fixed_upper && z$upper!=prior$upper) || z$lower<prior$lower)
        .bad("An endpoint regressed.","internal_error")
    z$control$batches <- c(z$control$batches,list(batch))
    .tree_close(z,start,seconds)
}

refineJointPN <- function(x,certificate,...,steps=64L,family="all",fair=TRUE,
                          gap_cap=NULL,trials=0L,seconds=180,sharpen_beta=FALSE) {
    start <- proc.time()[["elapsed"]]
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(refineJointPN)),...length(),2L,
          c(steps=missing(steps),family=missing(family),fair=missing(fair),
            gap_cap=missing(gap_cap),trials=missing(trials),seconds=missing(seconds),
            sharpen_beta=missing(sharpen_beta)))
    .flag(sharpen_beta,"sharpen_beta")
    sharpen_beta <- unname(sharpen_beta)
    cfg <- .tree_begin(x,certificate,seconds)
    z <- cfg$tree
    steps <- .fitpn_count(steps,"steps",100000L)
    if (!.finite_scalar(trials) || trials<0 || trials>1000 || trials!=floor(trials))
        .bad("Use an integer from 0 through 1000 for trials.")
    trials <- as.integer(trials)
    if (!steps && !trials) .bad("Request at least one step or trial.")
    family <- .choice(family,c("all",.families[-1L]),"family")
    if (sharpen_beta && !family %in% c("all","beta"))
        .bad("Use sharpen_beta with the beta or all family selection.")
    .flag(fair,"fair")
    fair <- unname(fair)
    if (!is.null(gap_cap))
        gap_cap <- z$control$gap_cap <- .tree_cap(gap_cap,z$control$gap_cap)
    left <- function() .tree_time(start,cfg$seconds)
    fs <- if (family=="all") .families[-1L] else family
    if (steps) for (f in fs)
        z <- .tree_advance(z,f,steps,fair,left(),gap_cap,
                           if(sharpen_beta && f=="beta") 3L else FALSE)
    if (trials) {
        p <- .tree_price(z,trials,left())
        z$proof$trials <- rbind(z$proof$trials,p$log)
        z$model <- p$model
        z$upper <- p$upper
        z <- .tree_update(z)
    }
    batch <- list(steps=steps,family=family,fair=fair,gap_cap=gap_cap,trials=trials)
    if(sharpen_beta) batch$sharpen_beta <- TRUE
    .tree_commit(z,certificate,batch,start,cfg$seconds)
}

verifyTreePN <- function(x,certificate,...,seconds=360) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(verifyTreePN)),...length(),2L,c(seconds=missing(seconds)))
    start <- proc.time()[["elapsed"]]
    tryCatch({
        cfg <- .iv_controls(x,128L,13L,seconds,TRUE)
        left <- function() .tree_time(start,cfg$seconds)
        .tree_guard(certificate,cfg$X)
        z <- certificate
        c0 <- z$control
        v <- certifyJointPN(x,bits=c0$bits,max_steps=c0$max_steps,
                            gap_cap=c0$initial_gap,keep_tree=TRUE,seconds=left())
        if (!identical(v$schema,3L)) return(FALSE)
        for (batch in c0$batches) {
            method <- batch[["method"]]
            advance <- if (identical(method,"interior38")) .c38_interior else
                       if (identical(method,"interior36")) .c36_interior else
                       if (identical(method,"interior")) interiorJointPN
            if (!is.null(advance)) {
                v <- advance(x,v,steps=batch$steps,gap_cap=batch$gap_cap,
                             fair=batch$fair,seconds=left())
            } else if (identical(method,"accelerate")) {
                v <- accelerateJointPN(x,v,steps=batch$steps,gap_cap=batch$gap_cap,
                                       polish=batch$polish,trials=batch$trials,
                                       fair=batch$fair,seconds=left())
            } else v <- refineJointPN(x,v,steps=batch$steps,family=batch$family,fair=batch$fair,
                               gap_cap=batch$gap_cap,trials=batch$trials,seconds=left(),
                               sharpen_beta=isTRUE(batch[["sharpen_beta"]]))
        }
        z <- .tree_current(z)
        v$elapsed <- z$elapsed <- v$checksum <- z$checksum <- NULL
        identical(v,z,num.eq=FALSE) && left()>0
    },error=function(e) FALSE)
}
