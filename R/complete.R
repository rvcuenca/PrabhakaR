# Completion of the bounded five-family problem. Keep proofs and rational
# witnesses separate from binary64 PN_model objects. See completion.md.

.c32_target <- function(e) {
    if (!.exact(e) || length(e)!=1L) .bad("Supply one positive total gap.")
    if (is.character(e)) {
        if (!grepl("\\A[0-9]+(?:[.][0-9]+|/[1-9][0-9]*)?\\z",e,perl=TRUE,useBytes=TRUE))
            .bad("Use an unsigned decimal or fraction string.")
        v <- strsplit(e,".",fixed=TRUE)[[1L]]
        if (length(v)==2L) e <- paste0(v[1L],v[2L],"/1",strrep("0",nchar(v[2L])))
        e <- sub("^0+(?=[0-9])","",e,perl=TRUE)
    } else if(!is.finite(e)) .bad("Nonfinite gap.")
    a <- gmp::as.bigq(unname(e))
    if (is.na(a) || a<=0L) .bad("The gap must be positive.")
    as.character(a)
}

.c32_check <- function(z) {
    if(!is.list(z) || !identical(z[["engine"]],"completion-9032-v1") ||
       !identical(.tree_digest(z),z[["checksum"]]))
        .bad("Supply an intact 9032 completion checkpoint.")
}
.c32_roots <- function(k,lo) {
    lapply(1:4,function(f) {
        a <- switch(f,"1/2",c("1/2","1/128"),c("1/2","1/32"),c("1/2","1/32","1/8"))
        b <- switch(f,"32",c("32","127/128"),c("32","32"),c("32","32","31/32"))
        list(f=f,l=c(a,rep("0",k)),h=c(b,rep("1",k)),depth=0L,lb=lo)
    })
}
.c32_data <- function(x) {
    X <- .rows(x,finite=TRUE)
    n <- nrow(X)
    d <- ncol(X)
    if(n<1L || d>8L || n>1000L) .bad("Use 1 to 1000 rows and 1 to 8 variables.")
    matrix(as.double(X),n,d,dimnames=dimnames(X))
}
.c32_start <- function(X,seed,seconds) {
    q <- gmp::as.bigq
    n <- nrow(X)
    d <- ncol(X)
    g <- .c32_geometry(X)
    z <- list(engine="completion-9032-v1",data=X,geometry=g,seed=seed,
              status=g$status,global_optimality_certified=FALSE,
              global_value_certified=FALSE,events="0",batches=list())
    if (g$status=="unbounded") {
        if (!is.null(seed)) .bad("A finite seed conflicts with unboundedness.")
        return(z)
    }
    M <- as.integer(n*gmp::sizeinbase(gmp::numerator(q(g$R)),2L)+6L)
    bal <- if(g$status=="strict" && !g$balanced) .c32_balance(X,g) else list()
    base <- native_complete32(list(n=n,d=d,detS=g$detS,M=M,R=g$R,balance=bal,
                                     bits=160L,level=0L,family=0L))
    z$M <- M
    z$lower <- base$floor
    z$initial_lower <- base$floor
    z$upper <- base$gu
    z$gaussian_lower <- base$gl
    z$point <- list(family="gaussian",source="exact_geometry")
    if(!is.null(seed)) {
        if(!identical(g$status,"strict") || !verifyTreePN(X,seed,seconds=seconds))
            .bad("The supplied 9031 tree failed replay or exceeded its time budget.")
        z$lower <- as.character(max(q(z$lower),q(seed$lower)))
        if(q(seed$upper)<q(z$upper)) {
            z$upper <- as.character(q(seed$upper))
            z$point <- list(family=seed$model$family,source="tree")
        }
    }
    z$gaussian_level <- 0L
    if (isTRUE(g$balanced)) {
        z$point <- list(family="gaussian",source="exact_geometry")
        z$lower <- base$gl
        z$upper <- base$gu
        z$global_optimality_certified <- TRUE
        z$queue <- list()
    } else z$queue <- .c32_roots(n+ncol(g$tight),z$lower)
    z$priced <- z$bounded <- "0"
    z
}

# Each event evaluates one cell and replaces it by its two closed halves.
# A failed local lower calculation inherits its parent. A failed price
# leaves the existing upper bound and witness in place.
.c32_batch <- function(z,target,steps) {
    q <- gmp::as.bigq
    z$target <- target
    z$batches <- c(z$batches,list(list(target=target,steps=steps)))
    if(z$status=="unbounded") {
        z$checksum <- .tree_digest(z)
        return(z)
    }
    g <- z$geometry
    n <- nrow(z$data)
    d <- ncol(z$data)
    u <- q(z$upper)
    l <- q(z$lower)
    gl <- q(z$gaussian_lower)
    if(l>u) .bad("Inconsistent starting bracket.","internal_error")
    eps <- q(target)
    req <- list(n=n,d=d,basis=g$basis,tight=g$tight,coord=g$coord,
                det2=g$det2,detS=g$detS,M=z$M,R=g$R)
    queue <- z$queue
    previous <- gmp::as.bigz(z$events)
    done <- priced <- bounded <- 0L
    # Refresh Gaussian pricing when a new breadth level is reached.
    while(done<steps && u-l>eps) {
        hascell <- length(queue)>0L
        if(!length(queue)) {
            level <- z$gaussian_level+1L
        } else {
            node <- queue[[1L]]
            queue <- queue[-1L]
            level <- node$depth
        }
        if(is.na(level) || level>(.Machine$integer.max-160)/32)
            .bad("Precision index exceeds the host representation.","resource_limit")
        bits <- as.integer(160+32*level)
        if(is.null(z$gaussian_level) || level>z$gaussian_level) {
            z$gaussian_level <- level
            b <- native_complete32(c(req,list(family=0L,bits=bits,level=0L)))
            gl <- max(gl,q(b$gl))
            if(q(b$gu)<u) {
                u <- q(b$gu)
                z$point <- list(family="gaussian",source="exact_geometry")
            }
        }
        if(hascell) {
            # The numerical effort increases once per complete pass through
            # the coordinates of this family, regardless of earlier misses.
            j <- as.integer(level %/% length(node$l))
            call <- c(req,list(family=node$f,level=j,bits=bits,lo=node$l,hi=node$h))
            ev <- native_complete32(call)
            if(!is.na(ev$ub)) {
                priced <- priced+1L
                if(q(ev$ub)<u) {
                    u <- q(ev$ub)
                    z$point <- list(family=.families[node$f+1L],source="centre",
                         theta=as.character((q(node$l)+q(node$h))/2L))
                }
            }
            b <- q(node$lb)
            if(!is.na(ev$lb)) {
                bounded <- bounded+1L
                b <- max(b,q(ev$lb))
            }
            if(b<=u) {
                i <- (level %% length(node$l))+1L
                mid <- as.character((q(node$l[i])+q(node$h[i]))/2L)
                node$lb <- as.character(b)
                node$depth <- level+1L
                left <- right <- node
                left$h[i] <- right$l[i] <- mid
                queue <- c(queue,list(left,right))
            }
        }
        done <- done+1L
        # Values above u can be discarded. Keeping other descendants until
        # their FIFO turn avoids a separate test of every cell on every event.
        if(!length(queue)) {
            l <- max(l,gl)
        } else {
            floors <- q(vapply(queue,function(a)a$lb,character(1L)))
            l <- max(l,min(gl,min(floors)))
        }
        if(l>u) .bad("Inconsistent lower and upper enclosures.","internal_error")
    }
    z$queue <- queue
    z$events <- as.character(previous+done)
    z$priced <- as.character(gmp::as.bigz(z$priced)+priced)
    z$bounded <- as.character(gmp::as.bigz(z$bounded)+bounded)
    z$gaussian_lower <- as.character(gl)
    z$lower <- as.character(l)
    z$upper <- as.character(u)
    z$gap <- as.character(u-l)
    z$global_value_certified <- isTRUE(u-l<=eps)
    z$status <- if(z$global_value_certified) "value_certified" else "open_gap"
    z$checksum <- .tree_digest(z)
    z
}

# Validate the replay schedule before passing any stored target to GMP.
# The checksum alone says nothing about types or the final requested gap.
.completion_history <- function(z) {
    fail <- function() .bad("Invalid completion history or inconsistent recorded target.")
    b <- z[["batches"]]
    if(typeof(b)!="list" || !length(b) || !is.null(attributes(b))) fail()
    for(v in b) {
        if(typeof(v)!="list" || is.object(v) || !is.null(dim(v)) ||
           !identical(names(v),c("target","steps"))) fail()
        e <- v[["target"]]
        k <- v[["steps"]]
        if(!is.character(e) || !identical(e,.c32_target(e)) ||
           !is.integer(k) || !is.null(attributes(k)) || length(k)!=1L ||
           is.na(k) || k<0L) fail()
    }
    if(!identical(z[["target"]],e)) fail()
    # These fields would otherwise be overwritten on continuation.
    st <- z[["status"]]
    if(!is.character(st) || length(st)!=1L || is.object(st) ||
       !st %in% c("unbounded","open_gap","value_certified")) fail()
    geo <- z[["geometry"]][["status"]]
    if(!identical(geo,"unbounded") && !identical(geo,"critical") &&
       !identical(geo,"strict")) fail()
    if(!identical(geo=="unbounded",st=="unbounded")) fail()
    value <- z[["global_value_certified"]]
    exact <- z[["global_optimality_certified"]]
    .flag(value,"global_value_certified")
    .flag(exact,"global_optimality_certified")
    if(st=="unbounded") {
        if(value || exact || !is.null(z[["point"]]) ||
           any(c("lower","upper","gap") %in% names(z))) fail()
    } else {
        signed <- function(t) {
            if(!is.character(t) || length(t)!=1L || !is.null(attributes(t)) ||
               is.na(t) || !grepl("\\A-?(?:0|[1-9][0-9]*)(?:/[1-9][0-9]*)?\\z",
                                  t,perl=TRUE,useBytes=TRUE)) fail()
            gmp::as.bigq(t)
        }
        gap <- signed(z[["gap"]])
        if(gap<0L || signed(z[["upper"]])-signed(z[["lower"]])!=gap ||
           !identical(value,isTRUE(gap<=gmp::as.bigq(e))) ||
           !identical(value,st=="value_certified") ||
           (exact && !identical(z[["point"]][["family"]],"gaussian"))) fail()
    }
    invisible(TRUE)
}

# One dispatch table for continuation, witness decoding and replay.
# Adaptive checkpoints additionally replay their recorded promotion points.
.completion_engine <- function(z) {
    tag <- z[["engine"]]
    if (!is.character(tag) || length(tag)!=1L || !is.null(attributes(tag)))
        .bad("Invalid completion engine.")
    switch(tag,
        "completion-9032-v1"=list(check=.c32_check,init=.c32_start,batch=.c32_batch),
        "compact-9033-v1"=list(check=.c33_check,init=.c33_init,batch=.c33_batch),
        "regret-9034-v1"=list(check=.c34_check,init=.c34_init,batch=.c34_batch),
        "joint-9035-v1"=list(check=.c35_check,init=.c35_init,batch=.c35_batch),
        "profile-9036-v1"=list(check=.c36_check,init=.c36_init,batch=.c35_batch),
        "adaptive-9037-v1"=list(check=.c37_check,init=.c37_init,batch=.c35_batch),
        .bad("Unsupported completion engine."))
}

completeJointPN <- function(x,...,epsilon="1/100",steps=16L,checkpoint=NULL,
                             seed=NULL,seconds=3600,accelerate=FALSE,fast_seconds=60,
                             adaptive=TRUE,stationary=TRUE) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(completeJointPN)),...length(),1L,
          c(epsilon=missing(epsilon),steps=missing(steps),checkpoint=missing(checkpoint),
            seed=missing(seed),seconds=missing(seconds),accelerate=missing(accelerate),
            fast_seconds=missing(fast_seconds),adaptive=missing(adaptive),
            stationary=missing(stationary)))
    if(missing(x)) .bad("Supply the observations.")
    X <- .c32_data(x)
    steps <- .fitpn_count(steps,"steps",.Machine$integer.max)
    # A new request defaults to 1/100. A continuation inherits its original
    # tolerance unless the caller explicitly supplies a replacement.
    inherit_target <- !is.null(checkpoint) && missing(epsilon)
    if(!inherit_target) target <- .c32_target(epsilon)
    if(!.finite_scalar(seconds)||seconds<=0)
        .bad("Supply a positive finite time for replay.")
    .flag(accelerate,"accelerate")
    .flag(adaptive,"adaptive")
    .flag(stationary,"stationary")
    if(!.finite_scalar(fast_seconds)||fast_seconds<=0)
        .bad("Supply a positive finite prepass budget.")
    if(is.null(checkpoint)) {
        z <- .c37_init(X,seed,seconds,target,accelerate,fast_seconds,
                       adaptive=adaptive,stationary=stationary)
    } else {
        if(!is.null(seed)||accelerate) .bad("Use a seed or acceleration only on the first call.")
        z <- checkpoint
        if(!is.list(z)||is.object(z)||anyDuplicated(names(z)))
            .bad("Supply a raw completion checkpoint.")
        engine <- .completion_engine(z)
        engine$check(z)
        if(!identical(X,z$data,num.eq=FALSE)) .bad("Observation values, order or labels changed.")
        .completion_history(z)
        if(inherit_target)target <- z[["target"]]
        upgrade <- !missing(adaptive) && adaptive && identical(z[["engine"]],"profile-9036-v1")
        if(upgrade)z <- .c37_promote(z,TRUE,length(z$batches))
        else if(!missing(adaptive) && !identical(unname(adaptive),z$allocation$enabled))
            .bad("Use the original allocation mode or opt in to upgrading 9036.")
        if(upgrade || !missing(stationary)){
            if(stationary && is.null(z[["stationary38"]])){
                if(!identical(z[["engine"]],"adaptive-9037-v1"))
                    .bad("Use a 9037 checkpoint or upgrade 9036 with adaptive = TRUE.")
                z <- .c38_promote(z)
            } else if(!stationary && !is.null(z[["stationary38"]]))
                .bad("A checkpoint with the new ordinary bounds cannot be downgraded.")
        }
        return(engine$batch(z,target,steps))
    }
    .c35_batch(z,target,steps)
}

verifyCompletePN <- function(x,certificate,...,seconds=3600,epsilon=NULL) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(verifyCompletePN)),...length(),2L,
          c(seconds=missing(seconds),epsilon=missing(epsilon)))
    if(!.finite_scalar(seconds)||seconds<=0) .bad("Supply a positive finite replay budget.")
    expected <- if(!is.null(epsilon)) .c32_target(epsilon)
    tryCatch({
        if(!is.list(certificate)||is.object(certificate)||anyDuplicated(names(certificate)))
            return(FALSE)
        .completion_history(certificate)
        if(!is.null(expected) && !identical(certificate[["target"]],expected))
            return(FALSE)
        engine <- .completion_engine(certificate)
        X <- .c32_data(x)
        if(identical(certificate[["engine"]],"adaptive-9037-v1"))
            return(.c37_verify(X,certificate,seconds))
        engine$check(certificate)
        if(!identical(X,certificate$data,num.eq=FALSE))return(FALSE)
        z <- if(identical(certificate[["engine"]],"completion-9032-v1"))
            engine$init(X,certificate$seed,seconds)
        else engine$init(X,certificate$seed,seconds,
                         certificate$batches[[1L]]$target,replay=TRUE)
        for(b in certificate$batches) z <- engine$batch(z,b$target,b$steps)
        identical(z,certificate,num.eq=FALSE)
    },error=function(e) FALSE)
}

# Return the actual witness, as fractions to avoid any loss of feasibility
# or precision from forcing the geometry into the legacy double format.
pointCompletePN <- function(certificate) {
    if(missing(certificate) || !is.list(certificate) || is.object(certificate) ||
       anyDuplicated(names(certificate))) .bad("Supply a raw completion checkpoint.")
    engine <- .completion_engine(certificate)
    engine$check(certificate)
    .completion_history(certificate)
    .completion_point(certificate,legacy=identical(certificate[["engine"]],"completion-9032-v1"))
}

# Decode the exact witness from either the original or compact chart.
# Both charts use the same shape coordinates and weighted geometry.
.completion_point <- function(z,legacy) {
    if(z$status=="unbounded")return(NULL)
    X <- z$data
    d <- ncol(X)
    n <- nrow(X)
    p <- z$point
    s <- p$source
    labels <- colnames(X)
    q <- gmp::as.bigq
    string <- function(x) as.character(q(x))
    shape <- NULL
    if(s=="tree"){
        m <- z$seed$model
        mu <- string(m$mu)
        S <- matrix(string(m$Omega),d,d)
        shape <- m$shape
    } else {
        w <- q(rep.int(1L,n))
        decode <- if(legacy) s=="centre" else s!="exact_geometry"
        if(decode){
            t <- q(p$theta)
            h <- switch(p$family,student=1L,linked=2L,beta=2L,ordinary=3L)
            shape <- switch(p$family,student=c(a=string(t[1L])),
                linked=c(a=string(t[1L]),c=string(t[2L]/t[1L])),
                beta=c(a=string(t[1L]),delta=string(t[2L])),
                ordinary=c(a=string(t[1L]),delta=string(t[2L]),alpha=string(t[3L])))
            if(legacy) {
                # Original 9032 center coordinates include one multiplier
                # per tight flat, applied only to rows outside that flat.
                w <- (d+1L)*t[h+seq_len(n)]
                F <- z$geometry$tight
                for(j in seq_len(ncol(F))) w[!F[,j]] <- w[!F[,j]]*t[h+n+j]
            } else {
                if(s=="group")w <- t[h+z$map$group]
                if(s=="trial")w <- t[-1L]
                if(s=="vertex")w <- t[-seq_len(h)]
            }
        }
        if(legacy) stopifnot(all(w>0L))
        S <- matrix("",d,d)
        mu <- character(d)
        if(!legacy && s %in% c("cholesky","cubic")){
            base <- if(z$chart=="group")list(mu=rep("0",d),A=diag(d)) else z$map
            A <- base$A
            L <- matrix("0",d,d)
            k <- h+d
            for(i in seq_len(d)){
                L[i,seq_len(i)] <- string(t[k+seq_len(i)])
                k <- k+i
            }
            B <- lapply(seq_len(d),function(i){
                v <- q(A[,i])
                mu[i] <<- string(q(base$mu[i])+sum(v*t[h+seq_len(d)]))
                do.call(c,lapply(seq_len(d),function(j)sum(v*q(L[,j]))))
            })
            for(i in seq_len(d))for(j in seq_len(i))
                S[i,j] <- S[j,i] <- string(sum(B[[i]]*B[[j]]))
        } else {
            cols <- lapply(seq_len(d),function(j)q(X[,j]))
            for(j in seq_len(d)){
                b <- sum(w*cols[[j]])/sum(w)
                mu[j] <- string(b)
                cols[[j]] <- cols[[j]]-b
            }
            for(j in seq_len(d))for(k in seq_len(j))
                S[j,k] <- S[k,j] <- string(sum(w*cols[[j]]*cols[[k]])/n)
        }
    }
    names(mu) <- labels
    dimnames(S) <- list(labels,labels)
    list(family=p$family,shape=shape,mu=mu,Omega=S,source=s,upper=z$upper,gap=z$gap)
}

# Optional strict-case determinant bound. Only the proposed weights use
# floating arithmetic. Their leverages and determinant are recomputed over Q.
.c32_balance <- function(X,g) {
    n <- nrow(X)
    D <- ncol(X)+1L
    q <- gmp::as.bigq
    Z <- cbind(unname(X),1)
    b <- tryCatch({
        Y <- qr.Q(qr(Z))
        w <- rep(1,n)
        for(it in seq_len(128L)) {
            a <- rowSums(qr.Q(qr(Y*sqrt(w)))^2)
            if(any(!is.finite(a)) || any(a<=0)) break
            if(max(abs(a-D/n)) < 5e-16) break
            y <- w/a
            y <- y/max(y)
            if(any(!is.finite(y)) || min(y)<1e-50) break
            w <- y
        }
        w
    },error=function(e) rep(1,n))
    # Unit weights are also tested, and are safer for extreme data.
    evaluate <- function(w) {
        w <- q(w)
        Q <- lapply(seq_len(D),function(j)q(Z[,j]))
        h <- q(rep.int(0L,n))
        det <- q(1L)
        for(j in seq_len(D)){
            v <- Q[[j]]
            t <- v*w
            p <- sum(t*v)
            stopifnot(p>0L)
            det <- det*p
            h <- h+(t*v)/p
            if(j<D) for(k in (j+1L):D) Q[[k]] <- Q[[k]] - v*(sum(t*Q[[k]])/p)
        }
        stopifnot(sum(h)==D)
        diff <- h-q(D)/n
        list(det=as.character(det/(q(g$detS)*q(n)^D)),
             h=as.character(h),b=as.character(w),
             positive=as.character(sum(diff[diff>0L])))
    }
    # For n=D+1, complement leverages are proportional to the
    # leave-one-out squared minors. Using them as weights balances exactly.
    if(n==D+1L) b <- q(g$complement)
    list(evaluate(rep(1,n)),evaluate(b))
}
