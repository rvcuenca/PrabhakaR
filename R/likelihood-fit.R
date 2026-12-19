# Existence concerns a mathematical optimization problem. Numerical progress
# concerns only the represented, evaluated sequence of models.
.fitpn_count <- function(x, key, cap) {
    if (!.finite_scalar(x) ||
        x<0 || x>cap || x!=floor(x)) .bad(paste("Invalid",key))
    as.integer(x)
}

# Each interval is closed and lies strictly within one active shape chart.
# Check containment against the actual rational that the caller supplied.
.fitpn_box <- function(m, law, scope, bounds) {
    if (scope!="bounded") {
        if (!is.null(bounds)) .bad("bounds requires scope = 'bounded'.")
        return(NULL)
    }
    if (m$family=="gaussian" || !is.list(bounds))
        .bad("Supply nonempty bounds for a non-Gaussian shape.")
    keys <- .fields(bounds)
    fields <- names(m$shape)
    if (any(fields %in% c("k","b")) || !all(keys %in% fields))
        .bad("Bound active coordinates a, c, alpha or delta. Use c and delta instead of k and b.")
    q <- gmp::as.bigq
    current <- lapply(law[-1L],.fg_gmp_q)
    if (m$family=="linked") current$c <- current$weight/current$a
    upper <- current
    for (key in keys) {
        w <- bounds[[key]]
        if (!.num(w) || !is.null(dim(w)) || length(w)!=2L || any(!is.finite(w)) ||
            w[1L]<=0 || w[2L]<=w[1L] ||
            current[[key]]<q(w[1L]) || current[[key]]>q(w[2L]))
            .bad(paste("Invalid interval or starting value for",key))
        upper[[key]] <- q(w[2L])
        bounds[[key]] <- as.double(w)
    }
    if ((m$family=="linked" && upper$a*upper$c>=1L) ||
        (m$family=="ordinary" && upper$alpha>=1L))
        .bad("The complete closed box must lie inside the family.")
    bounds
}

# At most eight exact shape reductions per fit. A change even in the last
# bit of a coordinate changes its canonical rational law. A hit reuses only
# the three exact coordinates, never an evaluation or an error bound.
.fitpn_theta <- function(law,cache) {
    entries <- cache$entries
    for (p in entries) if (identical(law,p$law)) return(p$theta)
    theta <- unname(.pnd_shape_info(law,unified_only=TRUE))
    if (length(entries)>=8L) entries <- entries[1:7]
    cache$entries <- c(list(list(law=law,theta=theta)),entries)
    theta
}

# Dyadic comparisons include the last bit of the stored radius, even when
# subtraction of that radius in the display format leaves the center unchanged.
.fitpn_measure <- function(batch,point) {
    m <- point$record
    z <- .nll_run(batch$data,batch$n,point,batch$coord,batch$tol,batch$eps,
                  .batch_defaults,0L,NULL,"auto",TRUE,TRUE,FALSE,
                  .fitpn_theta(point$law,batch$cache),
                  mpfr_first=isTRUE(batch[["finish_scalar"]]))
    if (!identical(z$status,"certified")) return(NULL)
    a <- c(z$value,z$abs_error)
    q <- if (is.double(a) && !is.object(a)) gmp::as.bigq(a) else
        .pcm_mpfr_as_bigq(a,362160L)
    list(model=m,law=point$law,evaluation=z,lo=q[1L]-q[2L],hi=q[1L]+q[2L])
}

.fitpn_row <- function(z,k,move,iteration) {
    # The trace is a binary64 display. Its radius must also cover the
    # conversion of an MPFR center. Only the rational endpoints drive decisions.
    v <- as.numeric(z$evaluation$value)
    e <- NA_real_
    if (is.double(z$evaluation$value) && !is.object(z$evaluation$value)) {
        e <- unname(z$evaluation$abs_error)
    } else if (is.finite(v)) {
        center <- gmp::as.bigq(v)
        r <- max(z$hi-center,center-z$lo)
        e <- .pn_gaussian_round(r)
        if (is.finite(e) && gmp::as.bigq(e)<r)
            e <- e*(1+2*.Machine$double.eps)+2^-1074
        if (is.finite(e) && gmp::as.bigq(e)<r)
            .bad("Trace enclosure lost during display conversion.","INTERNAL_ERROR")
    } else v <- NA_real_
    structure(list(step=k,iteration=iteration,move=move,
        nll=v,abs_error=e,
        lower=as.character(z$lo),upper=as.character(z$hi)),
        row.names=1L,class="data.frame")
}

# The accepted law and model are stored together. Never derive the next
# posterior from the most recently tried (possibly rejected) point.
.fitpn_propose <- function(X,batch,best) {
    a <- .posterior_run(batch$data,best$model,best$law,1,"T",FALSE,
                        "1e-12","auto",.batch_defaults)
    if (any(a$state!=0L)) return(NULL)
    w <- as.numeric(.batch_values(a,"auto",TRUE)$value)
    if (any(!is.finite(w)) || any(w<=0) || !is.finite(sum(w))) return(NULL)
    # Compute the location relative to a data row so a large common offset
    # does not get multiplied by every posterior weight.
    center <- X[which.max(w),]
    Y <- X-rep(center,each=nrow(X))
    mu <- center+colSums(Y*(w/sum(w)))
    Z <- (X-rep(mu,each=nrow(X)))*(sqrt(w)/sqrt(nrow(X)))
    Omega <- crossprod(Z)
    if (any(!is.finite(mu)) || any(!is.finite(Omega))) return(NULL)
    list(mu=mu,Omega=Omega)
}

.fitpn_numeric <- function(expr) {
    tryCatch(expr,PN_error=function(e) {
        if (!(e$status %in% c("UNRESOLVED","PRECISION_LIMIT","RESOURCE_EXHAUSTED",
            "REPRESENTATION_LIMIT","SPD_UNRESOLVED","POSITIVITY_UNRESOLVED"))) stop(e)
        NULL
    })
}

.fitpn_spec <- function(m,mu,Omega,shape,prepared=FALSE) {
    if (any(!is.finite(mu)) || any(!is.finite(Omega)) || any(diag(Omega)<=0))
        return(NULL)
    names(mu) <- m$variables
    dimnames(Omega) <- if (!is.null(m$variables)) list(m$variables,m$variables)
    tryCatch({
        # This is the same validator as pn_model(). Keep its exact law
        # for the immediately following request, without making it public.
        z <- .resolve(list(mu=mu,Omega=Omega,family=m$family,shape=shape),compact=TRUE)
        if (prepared) z else z$record
    },
        PN_error=function(e) {
            # A rounded or extrapolated scatter can fail the SPD test.
            if (e$status %in% c("INVALID_INPUT","NOT_SPD","SPD_UNRESOLVED",
                                 "REPRESENTATION_LIMIT","RESOURCE_EXHAUSTED")) return(NULL)
            stop(e)
        })
}

# A logarithmic coordinate poll includes the exact binary endpoints.
.fitpn_neighbors <- function(m,bounds,fraction) {
    s <- if (.num(m$shape)) m$shape else as.list(m$shape)
    out <- list()
    for (key in names(bounds)) {
        ab <- bounds[[key]]
        # Compare with the represented coordinate. A rational start
        # can round to the boundary without being on that boundary.
        value <- unname(s[[key]])
        numeric_input <- .num(value)
        if (!numeric_input) value <- .fg_gmp_q(pcm_pnd_scalar(value,"shape"))
        x <- if (numeric_input) value else as.numeric(value)
        x <- max(ab[1L],min(ab[2L],x))
        r <- log(ab)
        t <- log(x)+c(-1,1)*fraction*diff(r)
        v <- pmin(ab[2L],pmax(ab[1L],exp(t)))
        v[t<=r[1L]] <- ab[1L]
        v[t>=r[2L]] <- ab[2L]
        if (r[1L]==r[2L]) v <- ab
        for (u in unique(v)) {
            same <- if (numeric_input) u==value else gmp::as.bigq(u)==value
            if (same) next
            next_shape <- s
            next_shape[[key]] <- u
            out[[length(out)+1L]] <- list(key=key,shape=next_shape)
        }
    }
    out
}

.fitpn_result <- function(state) {
    if (state$status!="candidate") return(state)
    list(status="candidate",model=state$best$model,evaluation=state$best$evaluation,
        trace=do.call(rbind,state$logbook),iterations=state$iterations,
        evaluations=state$evaluations,refusals=state$refusals,reason=state$reason)
}

# A staged call returns private continuation data. No object from the
# caller can supply state. A posterior request starts each iteration.
.fitpn_search <- function(X,m,bounds,max_iter,rel_tol,batch,
                          staged=FALSE,resume=NULL,allowance=Inf,expired=NULL) {
    if (is.null(resume)) {
        best <- .fitpn_numeric(.fitpn_measure(batch,.resolve(m,compact=TRUE)))
        if (is.null(best)) return(list(status="unresolved",model=NULL,evaluation=NULL,
            trace=NULL,iterations=0L,evaluations=1L,refusals=1L,
            reason="The initial total NLL could not be enclosed."))
        logbook <- list(.fitpn_row(best,0L,"start",0L))
        evaluations <- 1L
        refusals <- 0L
        fraction <- if (length(bounds)) 0.25 else 0
        factor <- 1
        i <- 0L
        ceiling_calls <- allowance
    } else {
        best <- resume$best
        logbook <- resume$logbook
        evaluations <- resume$evaluations
        refusals <- resume$refusals
        i <- resume$iterations
        factor <- resume$factor
        fraction <- resume$fraction
        ceiling_calls <- i+evaluations+allowance
    }
    reason <- "iteration_limit"
    cutoff <- FALSE
    check <- function(p) {
        if (!is.null(p)) {
            if (i+evaluations>=ceiling_calls || (!is.null(expired) && expired())) {
                cutoff <<- TRUE
                return(NULL)
            }
            evaluations <<- evaluations+1L
            z <- .fitpn_numeric(.fitpn_measure(batch,p))
            if (!is.null(z)) return(z)
        }
        refusals <<- refusals+1L
        NULL
    }
    accept <- function(z,move,i) {
        stopifnot(isTRUE(z$hi<best$lo))
        best <<- z
        logbook[[length(logbook)+1L]] <<- .fitpn_row(z,length(logbook),move,i)
    }
    while (i<max_iter) {
        if (i+evaluations+2L>ceiling_calls) {
            cutoff <- TRUE
            break
        }
        i <- i+1L
        before <- best
        geometry <- .fitpn_numeric(.fitpn_propose(X,batch,best))
        if (is.null(geometry)) {
            refusals <- refusals+1L
            reason <- "posterior_or_geometry_limit"
            break
        }
        valid <- FALSE
        improved <- FALSE
        for (f in unique(c(factor,1))) {
            current <- best$model
            mu <- geometry$mu
            O <- geometry$Omega
            if (f!=1) {
                mu <- current$mu+f*(mu-current$mu)
                O <- current$Omega+f*(O-current$Omega)
            }
            trial <- check(.fitpn_spec(current,mu,O,current$shape,TRUE))
            if (cutoff) break
            if (is.null(trial)) next
            valid <- TRUE
            if (trial$hi<best$lo) {
                accept(trial,if(f==1) "EM" else "extrapolation",i)
                factor <- min(8,f*1.5)
                improved <- TRUE
                break
            }
        }
        if (cutoff) break
        if (!improved) factor <- 1
        if (!valid) {
            reason <- "geometry_limit"
            break
        }
        if (length(bounds)) {
            chosen <- NULL
            failed <- FALSE
            current <- best$model
            for (p in .fitpn_neighbors(current,bounds,fraction)) {
                trial <- check(.fitpn_spec(current,current$mu,current$Omega,p$shape,TRUE))
                if (cutoff) break
                if (is.null(trial)) {
                    failed <- TRUE
                    next
                }
                if (trial$hi<best$lo && (is.null(chosen) || trial$hi<chosen$hi)) {
                    chosen <- trial
                    key <- p$key
                }
            }
            if (!is.null(chosen)) accept(chosen,paste0("shape_",key),i)
            else if (failed) {
                reason <- "shape_evaluation_limit"
                break
            } else fraction <- fraction/2
            if (cutoff) break
        }
        if (fraction<=rel_tol) {
            if (best$hi>=before$lo) {
                reason <- "no_verified_descent"
                break
            }
            if (before$hi-best$lo<=gmp::as.bigq(rel_tol)*(1L+abs(before$lo))) {
                reason <- "small_decrease"
                break
            }
        }
    }
    state <- list(status="candidate",best=best,logbook=logbook,
                  iterations=i,evaluations=evaluations,refusals=refusals,
                  reason=if (cutoff) "budget_limit" else reason,
                  factor=factor,fraction=fraction)
    if (staged) state else .fitpn_result(state)
}

fitPN <- function(x,model,...,scope="fixed",bounds=NULL,max_iter=50L,
                  max_flats=10000L,rel_tol=1e-8,tol="1e-10") {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
        names(formals(fitPN)),...length(),2L,
        c(scope=missing(scope),bounds=missing(bounds),max_iter=missing(max_iter),
          max_flats=missing(max_flats),rel_tol=missing(rel_tol),tol=missing(tol)))
    if (missing(x) || missing(model)) .bad("Supply x and model.")
    setup <- .fitpn_setup(x,model,scope,bounds,max_iter,max_flats,rel_tol,tol)
    .fitpn_cached(setup,.fitpn_single(setup,rel_tol,tol))
}

# Limit native reuse to the current fit, including its optional finish.
# Register cleanup before entering, even when the first evaluation fails.
.fitpn_cached <- function(ctx,expr) {
    if (ncol(ctx$X)>=3L && ncol(ctx$X)<=16L && !is.null(ctx$batch)) {
        on.exit(native_prepare(NULL,NULL,FALSE,"fit_leave",NULL),add=TRUE)
        native_prepare(NULL,NULL,FALSE,"fit_enter",NULL)
    }
    force(expr)
}

.fitpn_setup <- function(x,model,scope,bounds,max_iter,max_flats,rel_tol,tol,
                         multi=FALSE,starts=NULL,auto=0L) {
    scope <- .choice(scope,c("fixed","bounded","unrestricted"),"scope")
    max_iter <- .fitpn_count(max_iter,"max_iter",1000L)
    max_flats <- .fitpn_count(max_flats,"max_flats",1000000L)
    if (!.finite_scalar(rel_tol) || rel_tol<=0 || rel_tol>=1)
        .bad("rel_tol must be strictly between zero and one.")
    if (!.exact(tol) || length(tol)!=1L)
        .bad("tol must be one positive scalar.")
    eps <- .fg_gmp_q(pcm_pnd_scalar(unname(tol),"tol"))
    if (eps<=0L)
        .bad("tol must be one positive scalar.")
    z <- .resolve(model,compact=TRUE)
    m <- z$record
    X <- .rows(x,m$d,m$variables,finite=TRUE)
    if (!nrow(X)) .bad("Supply at least one observation.")
    if (nrow(X)>100000L || length(X)>1000000L)
        .bad("Fit data exceed the size limit.","RESOURCE_EXHAUSTED")
    if (is.null(colnames(X))) colnames(X) <- m$variables
    storage.mode(X) <- "double"
    bounds <- .fitpn_box(m,z$law,scope,bounds)
    gaussian <- m$family=="gaussian"
    a <- if (!gaussian) {
        if ("a" %in% names(bounds)) gmp::as.bigq(bounds$a[1L]) else .fg_gmp_q(z$law$a)
    }
    plans <- if (multi) .sp_plans(m,z$law,scope,bounds,starts,auto)
    if (!gaussian && scope=="unrestricted") {
        a <- gmp::as.bigq(m$d)/(4L*nrow(X))
        shape <- list(a=as.character(a))
        if (m$family=="linked") shape$c <- as.character(1L/(2L*a))
        if (m$family=="ordinary") shape$alpha <- "1/2"
        if (m$family %in% c("beta","ordinary")) shape$delta <- "1"
        existence <- list(status="unbounded",reason="free_shape_collapse",
            affine_rank=NA_integer_,examined=0L,complete=TRUE,
            witness=list(center=X[1L,],shape=shape,scatter="t I, t decreasing to zero"))
    } else existence <- .pn_existence(X,a,max_flats)
    out <- list(scope=scope,family=m$family,n=nrow(X),d=m$d,bounds=bounds,
        start=m,existence=existence,exact=NULL,global_optimality_certified=FALSE,
        inference="not assessed")
    if (!gaussian) out$existence$a <- as.character(a)
    # A private batch contains only controls and data validated for this
    # request. Starts have already passed the common family/dimension check.
    batch <- if (!gaussian && existence$status=="attained")
        list(data=as.vector(X),n=nrow(X),tol=tol,eps=eps,cache=new.env(parent=emptyenv()),
             coord=.nj_names(m$d,.nj_active[[m$family]]))
    list(X=X,out=out,plans=plans,max_iter=max_iter,batch=batch)
}

.fitpn_labels <- function(m,X) {
    if (!is.null(m$variables) || is.null(colnames(X))) return(m)
    mu <- m$mu
    names(mu) <- colnames(X)
    pn_model(list(mu=mu,Omega=m$Omega,shape=m$shape,family=m$family))
}

.fitpn_single <- function(setup,rel_tol,tol) {
    X <- setup$X
    out <- setup$out
    existence <- out$existence
    m <- out$start
    gaussian <- m$family=="gaussian"
    if (existence$status!="attained")
        return(c(out,list(status=existence$status,model=NULL,evaluation=NULL,trace=NULL,
            iterations=0L,evaluations=0L,refusals=0L,reason=existence$reason)))
    if (!gaussian) {
        m <- .fitpn_labels(m,X)
        return(c(out,.fitpn_search(X,m,out$bounds,setup$max_iter,rel_tol,setup$batch)))
    }
    ans <- .pn_gaussian_mle(X)
    out$exact <- ans$exact
    out$global_optimality_certified <- ans$represented_exact
    p <- ans$model
    ev <- if (!is.null(p)) .fitpn_numeric(nllPN(X,p,tol=tol,diagnostics=TRUE))
    ok <- identical(ev$status,"certified")
    c(out,list(status=if (is.null(p)) "exact_only" else
            if (ans$represented_exact) "exact_mle" else "rounded_mle",
        model=p,evaluation=ev,trace=NULL,iterations=0L,
        evaluations=as.integer(!is.null(p)),refusals=as.integer(!ok),
        reason=if (is.null(p)) ans$reason else if (!ok) "nll_limit" else "closed_form"))
}
