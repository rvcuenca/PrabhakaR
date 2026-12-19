# User-facing report for the existing bounded five-family search. Nothing
# in this file adds metadata to a completion checkpoint or changes a bound.
.jf_domain <- list(families=.families,
                   a=c("1/2","32"),ac=c("1/128","127/128"),
                   delta=c("1/32","32"),alpha=c("1/8","31/32"),
                   location="free",scatter="positive definite, mean-one precision",
                   objective="total negative log-likelihood")

.jf_check <- function(ok) {
    if(!isTRUE(ok)) .bad("Inconsistent joint fit evidence.","INTERNAL_ERROR")
}

.jf_qshape <- function(x) {
    if(is.character(x) && !grepl("\\A[1-9][0-9]*(/[1-9][0-9]*)?\\z",x,perl=TRUE))
        return(.fg_gmp_q(pcm_pnd_scalar(x,"shape")))
    gmp::as.bigq(unname(x))
}

# Independently check the chart of a decoded witness. The solver's own
# rational coordinates can have more digits than user-entered model text.
.jf_member <- function(p) {
    Q <- gmp::as.bigq
    inside <- function(v,key) {
        limits <- Q(.jf_domain[[key]])
        length(v)==1L && !is.na(v) && v>=limits[1L] && v<=limits[2L]
    }
    if(identical(p$family,"gaussian")) return(is.null(p$shape))
    if(!p$family %in% .jf_domain$families) return(FALSE)
    spec <- .shape(p$shape,p$family)
    s <- lapply(as.list(spec),.jf_qshape)
    if(!inside(s[["a"]],"a")) return(FALSE)
    switch(p$family,
        student=TRUE,
        linked=inside(if(is.null(s[["c"]]))s$a/s$k else s$a*s$c,"ac"),
        beta=inside(s$delta,"delta"),
        ordinary=inside(s$alpha,"alpha") &&
             inside(if(is.null(s[["delta"]]))s$b-s$a*s$alpha else s$delta,"delta"),
        FALSE)
}

.jf_evidence <- function(z,target,d) {
    Q <- gmp::as.bigq
    geo <- z$geometry$status
    exact <- z$global_optimality_certified
    value <- z$global_value_certified
    .jf_check(identical(z$target,target) && geo %in% c("strict","critical","unbounded") &&
              z$status %in% c("unbounded","value_certified","open_gap"))
    .flag(exact,"global_optimality_certified")
    .flag(value,"global_value_certified")
    p <- pointCompletePN(z)
    .jf_check(identical(geo=="unbounded",z$status=="unbounded"))
    if(geo=="unbounded") {
        .jf_check(is.null(p) && !value && !exact)
        return(list(point=NULL,attainment="unbounded",
                    claim="Unbounded likelihood. No finite restricted MLE exists."))
    }
    .jf_check(!is.null(p) && length(p$mu)==d && identical(dim(p$Omega),c(d,d)) &&
              .jf_member(p) && (!exact || identical(p$family,"gaussian")))
    gap <- Q(z$gap)
    .jf_check(gap>=0L && Q(z$upper)-Q(z$lower)==gap &&
              Q(p$upper)==Q(z$upper) && Q(p$gap)==gap &&
              identical(value,isTRUE(gap<=Q(target))) &&
              identical(value,z$status=="value_certified"))
    attained <- exact || geo=="strict"
    claim <- if(exact) {
        if(value) "Exact Gaussian optimum on the restricted domain. The NLL gap meets the target."
        else "Exact Gaussian optimum on the restricted domain. The NLL enclosure remains open."
    } else if(!value) {
        "Feasible restricted candidate. The requested total NLL gap remains open."
    } else {
        "The candidate is within the requested total NLL gap of the restricted infimum."
    }
    if(!exact) claim <- paste(claim,if(attained) "A finite restricted MLE exists."
                                     else "Attainment remains undecided.")
    list(point=p,attainment=if(attained)"attained" else "undetermined",claim=claim)
}

.jf_view <- function(p) {
    Q <- gmp::as.bigq
    d <- length(p$mu)
    mu <- Q(unname(p$mu))
    omega <- Q(as.vector(p$Omega))
    view <- list(family=p$family,
        shape=if(!is.null(p$shape))
            vapply(p$shape,function(x)as.numeric(.jf_qshape(x)),numeric(1)),
        mu=stats::setNames(as.numeric(mu),names(p$mu)),
        Omega=matrix(as.numeric(omega),d,d,dimnames=dimnames(p$Omega)))
    issue <- if(any(!is.finite(c(view$mu,view$Omega,view$shape)))) {
        "Nonfinite numeric display. Retain the exact point."
    } else if(any(view$mu==0 & mu!=0L) || any(as.vector(view$Omega)==0 & omega!=0L)) {
        "A nonzero exact coordinate displays as zero."
    } else if(!tryCatch({chol(view$Omega);TRUE},error=function(e)FALSE)) {
        "Numeric scatter failed a Cholesky check."
    }
    list(display=view,issue=issue)
}

.jf_price <- function(X,z,p,view) {
    Q <- gmp::as.bigq
    model <- tryCatch({
        spec <- list(family=p$family,mu=view$mu,Omega=view$Omega)
        if(!is.null(p$shape)) spec$shape <- p$shape
        m <- pn_model(spec)
        .jf_check(identical(m$family,p$family) && identical(m$shape,p$shape) && .jf_member(m))
        m
    },error=identity)
    if(inherits(model,"error"))
        return(list(status="conversion_failed",reason=conditionMessage(model)))
    a <- tryCatch(nllPN(X,model,order=0L,tol="1e-10",precision="double",
                        diagnostics=TRUE),error=identity)
    if(inherits(a,"error"))
        return(list(status="evaluation_failed",model=model,reason=conditionMessage(a)))
    out <- list(status="unresolved",model=model,evaluation=a)
    if(!identical(a$status,"certified")) return(out)
    .jf_check(is.double(a$value) && is.double(a$abs_error) && is.finite(a$value) &&
              is.finite(a$abs_error) && a$abs_error>=0)
    upper <- Q(a$value)+Q(a$abs_error)
    gap <- upper-Q(z$lower)
    .jf_check(gap>=0L)
    out$status <- "point_evaluated"
    out$upper <- as.character(upper)
    out$gap_bound <- as.character(gap)
    out$target_proved <- isTRUE(gap<=Q(z$target))
    out
}

# Keep the checkpoint available even if replay, display or repricing fails.
.jf_report <- function(X,z,target,previous,action,verify,reprice,seconds,elapsed) {
    clock <- function()proc.time()[["elapsed"]]
    t <- clock()
    replay <- if(verify) tryCatch(
        isTRUE(verifyCompletePN(X,z,seconds=seconds,epsilon=target)),
        error=function(e) FALSE) else NA
    elapsed["replay"] <- if(verify) clock()-t else 0
    t <- clock()
    evidence <- if(isTRUE(replay))tryCatch(.jf_evidence(z,target,ncol(X)),error=identity)
    ok <- isTRUE(replay) && !inherits(evidence,"error")
    point <- display <- rounded <- issue <- NULL
    status <- "unverified"
    attainment <- geometry <- "unverified"
    lower <- upper <- gap <- NULL
    value <- exact <- NA
    claim <- if(!verify) "Replay deferred. No verified claim."
             else if(!replay) "Replay failed. No verified claim."
             else if(!ok) paste("Evidence check failed.",conditionMessage(evidence))
    if(ok) {
        point <- evidence$point
        status <- z$status
        geometry <- z$geometry$status
        attainment <- evidence$attainment
        claim <- evidence$claim
        value <- z$global_value_certified
        exact <- z$global_optimality_certified
        if(!is.null(point)) {
            lower <- z$lower
            upper <- z$upper
            gap <- z$gap
            view <- tryCatch(.jf_view(point),error=function(e)
                list(display=NULL,issue=conditionMessage(e)))
            display <- view$display
            issue <- view$issue
        }
    }
    elapsed["inspection"] <- clock()-t
    t <- clock()
    if(!is.null(point) && reprice) {
        rounded <- if(is.null(display))list(status="conversion_failed",reason=issue)
            else tryCatch(.jf_price(X,z,point,display),error=function(e)
                list(status="evaluation_failed",reason=conditionMessage(e)))
    }
    elapsed["repricing"] <- if(!is.null(rounded))clock()-t else 0
    approx <- function(x)if(is.null(x)) NA_real_ else as.numeric(gmp::as.bigq(x))
    tab <- data.frame(n=nrow(X),d=ncol(X),repeated_rows_after_first=sum(duplicated(X,MARGIN=1L)),
        geometry=geometry,attainment=attainment,status=status,target=target,
        events=if(ok)z$events else NA_character_,replay=replay,value_certified=value,exact_optimality=exact,
        family=if(is.null(point))NA_character_ else point$family,
        lower_approx=approx(lower),upper_approx=approx(upper),gap_approx=approx(gap),
        stringsAsFactors=FALSE)
    if(!is.null(issue))tab$display_warning <- issue
    ans <- list(schema=1L,package_version=as.character(getNamespaceVersion("PrabhakaR")),
        engine=if(ok)z$engine else NA_character_,
        stationary=if(ok)!is.null(z[["stationary38"]]) else NA,
        adaptive=if(ok)isTRUE(z[["allocation"]][["enabled"]]) else NA,
        domain=.jf_domain,
        action=action,previous_target=previous,target=target,
        target_changed=!is.null(previous) && !identical(previous,target),
        status=status,geometry=geometry,attainment=attainment,replay=replay,
        global_value_certified=value,global_optimality_certified=exact,
        lower=lower,upper=upper,gap=gap,point=point,display=display,display_warning=issue,
        rounded=rounded,claim=claim,summary=tab,elapsed_seconds=elapsed,checkpoint=z)
    ans$checksum <- .tree_digest(ans)
    structure(ans,class="PN_joint_fit")
}

fitJointPN <- function(x,...,epsilon=NULL,steps=16L,checkpoint=NULL,
                       accelerate=FALSE,fast_seconds=60,replay_seconds=3600,
                       reprice=FALSE,verify=TRUE,seed=NULL,adaptive=TRUE,
                       stationary=TRUE,inspect=FALSE) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(fitJointPN)),...length(),1L,
          c(epsilon=missing(epsilon),steps=missing(steps),checkpoint=missing(checkpoint),
            accelerate=missing(accelerate),fast_seconds=missing(fast_seconds),
            replay_seconds=missing(replay_seconds),reprice=missing(reprice),
            verify=missing(verify),seed=missing(seed),adaptive=missing(adaptive),
            stationary=missing(stationary),inspect=missing(inspect)))
    if(missing(x)) .bad("Supply the observations.")
    X <- .c32_data(x)
    .flag(verify,"verify")
    .flag(reprice,"reprice")
    .flag(inspect,"inspect")
    .flag(accelerate,"accelerate")
    .flag(adaptive,"adaptive")
    .flag(stationary,"stationary")
    if(!.finite_scalar(replay_seconds)||replay_seconds<=0) .bad("Invalid replay budget.")
    if(!verify && (reprice || inspect)) .bad("Inspection and repricing require replay.")
    if(!is.null(epsilon) && !is.character(epsilon))
        .bad("Supply an exact positive decimal or fraction string.")
    resume <- !is.null(checkpoint)
    if(resume && (!is.list(checkpoint)||is.object(checkpoint)||
       anyDuplicated(names(checkpoint))||!is.character(checkpoint[["target"]])||
       !identical(X,checkpoint[["data"]],num.eq=FALSE)))
        .bad("Supply a raw completion checkpoint for the same observations and labels.")
    previous <- if(resume).c32_target(checkpoint[["target"]])
    target <- if(!is.null(epsilon)).c32_target(epsilon) else if(resume)previous else "1/100"
    if(inspect) {
        if(!resume || !missing(steps) || !missing(seed) || !missing(accelerate) ||
           !missing(fast_seconds) || !missing(adaptive) || !missing(stationary))
            .bad("Inspection requires a checkpoint and no search options.")
        if(!identical(target,previous)) .bad("The checkpoint target differs from the requested target.")
        z <- checkpoint
        action <- "inspect"
        elapsed <- c(completion=0)
    } else {
        action <- if(resume)"resume" else "fresh"
        opt <- list(x=X,epsilon=target,steps=steps,checkpoint=checkpoint,seed=seed,
                    seconds=replay_seconds,accelerate=accelerate,fast_seconds=fast_seconds)
        # An omitted mode must remain missing in the solver for historical restarts.
        if(!missing(adaptive))opt$adaptive <- adaptive
        if(!missing(stationary))opt$stationary <- stationary
        start <- proc.time()[["elapsed"]]
        z <- do.call(completeJointPN,opt,quote=TRUE)
        elapsed <- c(completion=proc.time()[["elapsed"]]-start)
    }
    .jf_report(X,z,target,previous,action,verify,reprice,replay_seconds,elapsed)
}

.jf_intact <- function(object) {
    z <- unclass(object)
    if(!identical(class(object),"PN_joint_fit") || !is.list(z) ||
       anyDuplicated(names(z)) || !identical(z[["schema"]],1L) ||
       !identical(z[["checksum"]],.tree_digest(z)))
        .bad("Changed joint report. Inspect the original trusted checkpoint again.")
    invisible(TRUE)
}
summary.PN_joint_fit <- function(object,...) {
    if(...length()) .bad("No additional summary options.")
    .jf_intact(object)
    object$summary
}
print.PN_joint_fit <- function(x,...) {
    if(...length()) .bad("No additional print options.")
    .jf_intact(x)
    cat("Restricted five-family PN fit | total NLL | ",x$action,"\n",sep="")
    print(x$summary,row.names=FALSE)
    cat(x$claim,"\n")
    if(!is.null(x$rounded))cat("Rounded model evaluation",x$rounded$status,"\n")
    invisible(x)
}
