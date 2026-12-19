# Tight directed conversion of an exact objective endpoint. The GMP conversion
# truncates toward zero. Check the sign of the residual, advance by one
# binary64 unit if needed, and verify the result again as an exact rational.
.pn30_up <- function(t) {
    q <- gmp::as.bigq
    x <- as.numeric(t)
    if (!is.finite(x)) .bad("Unrepresentable NLL endpoint.","unresolved")
    if (q(x)<t) {
        if (x==0) x <- 2^-1074 else {
            bytes <- as.integer(writeBin(x,raw(),size=8L,endian="little"))
            step <- if (x>0) 1L else -1L
            for (i in seq_len(8L)) {
                b <- bytes[i]+step
                bytes[i] <- b%%256L
                if (b>=0L && b<=255L) break
            }
            x <- readBin(as.raw(bytes),"double",n=1L,size=8L,endian="little")
        }
    }
    if (!is.finite(x) || q(x)<t) .bad("NLL endpoint rounding failed.","unresolved")
    x
}

# Test the actual law after parsing, including exact products on the linked face.
.pn30_inside <- function(m) {
    if (is.null(m)) return(FALSE)
    w <- .resolve(m,compact=TRUE)$law
    if (w$family=="gaussian") return(TRUE)
    in_box <- function(x,l,h) {
        x <- gmp::as.bigq(x)
        x>=gmp::as.bigq(l) && x<=gmp::as.bigq(h)
    }
    in_box(w$a,.5,32) && switch(w$family,
        student=TRUE,linked=in_box(w$weight,1/128,127/128),
        beta=in_box(w$delta,1/32,32),
        ordinary=in_box(w$delta,1/32,32) && in_box(w$alpha,1/8,31/32),FALSE)
}

# Reuse the shape pullback, Schur complement and face solver. The linked
# bounding rectangle only proposes moves. The exact ac test is mandatory.
.pn30_step <- function(X,m,left) {
    if (m$family=="gaussian" || any(c("b","k") %in% names(m$shape))) return(NULL)
    h <- nllPN(X,m,order=2L,diagnostics=TRUE,fast_derivatives=TRUE,tol="1e-10",
               control=list(max_seconds=min(3600,left())))
    left()
    if (!identical(h$status,"certified")) return(NULL)
    ix <- seq.int(length(.nj_active[[m$family]])+1L,length(h$value$gradient))
    dir <- .sp_direction(m,h,ix)
    if (is.null(dir)) return(NULL)
    job <- list(jet=h,dir=dir)
    if (m$family=="student") {
        step <- .fn_joint(m,job,c(.5,32))
        if (is.null(step)) return(NULL)
        return(function(t) .fn_joint_trial(m,step,t)$record)
    }
    box <- list(a=c(.5,32),delta=c(1/32,32),alpha=c(1/8,31/32),c=c(1/4096,127/64))
    step <- .fn_bounded(m,box[names(m$shape)],job)
    if (is.null(step)) return(NULL)
    function(t) .fn_bounded_trial(m,step,t)$record
}

# A surviving piece supplies a starting shape. The numerical optimizer can
# move across the entire ordinary rectangle. It never prunes a cell.
.pn30_explore <- function(X,anchor,s,left) {
    C <- chol(anchor$Omega)
    W <- t(forwardsolve(t(C),t(sweep(X,2L,anchor$mu))))
    d <- ncol(X)
    n <- nrow(X)
    tri <- upper.tri(C,diag=TRUE)
    k <- d+sum(tri)
    ij <- d+seq_len(k-d)
    ix <- seq_len(d)
    unpack <- function(x) {
        D <- matrix(0,d,d)
        D[tri] <- x[ij]
        diag(D) <- exp(diag(D))
        D
    }
    shape <- function(x) c(a=max(.5,min(32,exp(x[k+1L]))),
                            delta=max(1/32,min(32,exp(x[k+2L]))),
                            alpha=max(1/8,min(31/32,x[k+3L])))
    cached <- previous <- NULL
    evaluate <- function(x) {
        left()
        if (identical(x,previous)) return(cached)
        D <- unpack(x)
        Z <- sweep(W%*%D,2L,x[ix])
        a <- shape(x)
        Q <- pn26_radial(rowSums(Z^2)/2,d,a[[1L]],a[[3L]],a[[2L]])
        P <- Q[,2L]*Z
        G <- crossprod(W,P)/n
        diag(G) <- diag(G)*diag(D)-1
        f <- -sum(log(diag(D)))-mean(Q[,1L])
        g <- c(-colMeans(P),G[tri],-a[[1L]]*mean(Q[,3L]),-a[[2L]]*mean(Q[,5L]),
               -mean(Q[,4L]))
        if (any(!is.finite(c(f,g)))) stop("Pilot unavailable.")
        previous <<- x
        cached <<- list(f=f,g=g)
        cached
    }
    start <- c(numeric(k),log(s[["a"]]),log(s[["delta"]]),s[["alpha"]])
    v <- stats::optim(start,function(x) evaluate(x)$f,function(x) evaluate(x)$g,
        method="L-BFGS-B",lower=c(rep(-Inf,k),log(.5),log(1/32),1/8),
        upper=c(rep(Inf,k),log(32),log(32),31/32),
        control=list(maxit=100L,lmm=12L,factr=10,pgtol=1e-10))
    M <- backsolve(unpack(v$par),C)
    mu <- anchor$mu+drop(v$par[ix]%*%M)
    S <- crossprod(M)
    names(mu) <- colnames(X)
    if (is.null(colnames(X))) dimnames(S) <- NULL else
        dimnames(S) <- list(colnames(X),colnames(X))
    pn_model(list(family="ordinary",shape=shape(v$par),mu=mu,Omega=S))
}

# The same sequence of proposals is replayed independently of the clock.
# A timeout aborts the transaction. Every accepted model is strictly better
# by a disjoint-interval comparison using two validated scalar receipts.
.pn30_price <- function(X,z,budget=60,trials=4L) {
    start <- proc.time()[["elapsed"]]
    if (!.num(budget) || length(budget)!=1L || !is.finite(budget) || budget<=0)
        .bad("Incumbent budget exhausted.","timeout")
    if (!identical(X,z$proof$data,num.eq=FALSE)) .bad("Different checkpoint data.")
    left <- function() .tree_time(start,budget)
    q <- gmp::as.bigq
    best <- z$model
    upper <- z$upper
    box <- initial <- NULL
    rows <- list()
    optional <- function(expr) tryCatch(expr,error=function(e) {
        if (length(e$status) && e$status %in% c("INVALID_INPUT","NOT_SPD",
            "SPD_UNRESOLVED","REPRESENTATION_LIMIT","PRECISION_LIMIT",
            "UNRESOLVED","POSITIVITY_UNRESOLVED")) return(NULL)
        if (identical(conditionMessage(e),"Pilot unavailable.")) return(NULL)
        stop(e)
    })
    price <- function(m,route,leaf=NA_real_,slab=NA_integer_) {
        left()
        b <- NULL
        status <- if (is.null(m)) "no_proposal" else "outside"
        if (!is.null(m) && .pn30_inside(m)) {
            status <- "price_refusal"
            v <- optional(nllPN(X,m,diagnostics=TRUE,precision="mpfr",
                tol="1e-26",accelerated=TRUE,control=list(max_seconds=min(3600,left()))))
            left()
            if (identical(v$status,"certified")) {
                b <- .fn_interval(v,m)
                if (b[2L]<q(z$proof$family_lower[[m$family]]))
                    .bad("Price contradicts a family lower bound.","internal_error")
                status <- "certified"
            }
        }
        strict <- accepted <- FALSE
        h <- NA_real_
        gain <- interval <- rep(NA_character_,2L)
        if (!is.null(b)) {
            h <- .pn30_up(b[2L])
            interval <- as.character(b)
            if (route=="incumbent") {
                if (b[1L]>q(upper)) .bad("Invalid incumbent endpoint.","internal_error")
                initial <<- b
                box <<- b
                upper <<- min(h,upper)
            } else if (!is.null(box)) {
                gain <- as.character(c(box[1L]-b[2L],box[2L]-b[1L]))
                strict <- isTRUE(b[2L]<box[1L])
                if (strict && h<=upper) {
                    best <<- m
                    box <<- b
                    upper <<- h
                    accepted <- TRUE
                }
            }
        }
        rows[[length(rows)+1L]] <<- data.frame(route=route,
            family=if (is.null(m)) NA_character_ else m$family,
            leaf=leaf,slab=slab,status=status,lower=interval[1L],upper=interval[2L],
            endpoint=h,strict=strict,accepted=accepted,gain_lower=gain[1L],gain_upper=gain[2L])
        accepted
    }
    price(best,"incumbent")
    polish <- function() {
        step <- optional(.pn30_step(X,best,left))
        if (is.null(step)) return(FALSE)
        for (t in c(1,.5,.25,.125)) {
            m <- optional(step(t))
            if (identical(m,best)) break
            if (price(m,if (t==1) "newton" else "backtrack")) return(TRUE)
        }
        FALSE
    }
    if (!is.null(box)) {
        if (polish()) polish()
        if (trials>0L) {
            live <- .tree_regions(z,0)$ordinary
            live <- live[order(live$lower,live$leaf,live$a_lo==live$a_hi,live$slab),,drop=FALSE]
            live <- live[!duplicated(live$leaf),,drop=FALSE]
            # Start at the weakest floor. Further starts spread across the
            # log chart, discounting distances for already tight floors.
            chart <- cbind(log(live$a_lo*live$a_hi)/(2*log(64)),
                           log(live$r_lo*live$r_hi)/(2*log(8192)))
            merit <- rep(Inf,nrow(live))
            i <- 1L
            for (k in seq_len(min(nrow(live),trials))) {
                left()
                row <- live[i,,drop=FALSE]
                s <- .tree_probe_shape(row)
                m <- if (!is.null(s)) optional(.pn30_explore(X,best,s,left))
                if (price(m,"ordinary_start",row$leaf,row$slab)) polish()
                merit <- pmin(merit,rowSums(sweep(chart,2L,chart[i,])^2))
                merit[i] <- -Inf
                i <- which.max(merit/(1+pmax(0,live$lower-live$lower[1L])))
            }
        }
    }
    gain <- if (is.null(box)) rep(NA_character_,2L) else
        as.character(c(initial[1L]-box[2L],initial[2L]-box[1L]))
    left()
    list(model=best,upper=upper,diagnostics=do.call(rbind,rows),
         initial_interval=as.character(initial),interval=as.character(box),
         strict=!is.null(box) && box[2L]<initial[1L],
         gain_lower=gain[1L],gain_upper=gain[2L])
}
