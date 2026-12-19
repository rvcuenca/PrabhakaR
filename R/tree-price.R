# A candidate must be a represented point of the clipped shape piece.
# Midpoints are proposals only. Recheck all products using exact rationals.
.tree_probe_shape <- function(row) {
    q <- gmp::as.bigq
    mid <- function(l,h) {
        if (l>h) return(NA_real_)
        x <- as.numeric((l+h)/2L)
        if (q(x)<l || q(x)>h) x <- as.numeric(h)
        if (q(x)<l || q(x)>h) NA_real_ else x
    }
    a <- mid(q(row$a_lo),q(row$a_hi))
    alpha <- mid(q(row$alpha_lo),q(row$alpha_hi))
    if (!is.finite(a) || !is.finite(alpha) ||
        a<.5 || a>32 || alpha<1/8 || alpha>31/32) return(NULL)
    lo <- max(q(1/32),q(row$r_lo)*q(alpha))
    hi <- min(q(32),q(row$r_hi)*q(alpha))
    if (row$g>=0) hi <- min(hi,(q(row$g)+1L)*q(alpha)-1L)
    delta <- mid(lo,hi)
    if (!is.finite(delta)) return(NULL)
    c(a=a,delta=delta,alpha=alpha)
}

# Use at most twelve posterior-weight updates to propose a geometry.
# The floating-point pilot never contributes an objective or a bound.
.tree_probe_geometry <- function(X,seed,s,left) {
    mu <- seed$mu
    S <- seed$Omega
    n <- nrow(X)
    d <- ncol(X)
    labs <- colnames(X)
    count <- 0L
    for (k in seq_len(12L)) {
        left()
        step <- tryCatch({
            y <- forwardsolve(t(chol(S)),t(sweep(X,2L,mu)))
            u <- colSums(y*y)/2
            w <- pn26_radial(u,d,s[["a"]],s[["alpha"]],s[["delta"]])[,2L]
            if (!all(is.finite(w) & w>0)) NULL else {
                m <- mu+colSums(sweep(X,2L,mu)*w)/sum(w)
                V <- crossprod(sweep(X,2L,m)*sqrt(w))/n
                names(m) <- labs
                if (is.null(labs)) dimnames(V) <- NULL else dimnames(V) <- list(labs,labs)
                if (!all(is.finite(c(m,V)))) NULL else {
                    chol(V)
                    list(mu=m,Omega=V)
                }
            }
        },error=function(e) NULL)
        if (is.null(step)) break
        count <- k
        if (identical(mu,step$mu) && identical(S,step$Omega)) break
        mu <- step$mu
        S <- step$Omega
    }
    list(mu=mu,Omega=S,iterations=count)
}

# A smaller certified upper endpoint tightens the bracket. It need not
# establish a strict ordering of the two models' exact NLL values.
.tree_price <- function(z,trials,seconds) {
    t0 <- proc.time()[["elapsed"]]
    left <- function() {
        rem <- seconds-(proc.time()[["elapsed"]]-t0)
        if (rem<=0) .bad("Incumbent search exceeded the time budget.","timeout")
        rem
    }
    X <- z$proof$data
    model <- z$model
    upper <- z$upper
    log <- data.frame(leaf=numeric(),slab=integer(),a=numeric(),delta=numeric(),
        alpha=numeric(),iterations=integer(),status=character(),upper=numeric(),
        accepted=logical())
    if (!trials) return(list(model=model,upper=upper,log=log))
    live <- .tree_regions(z,0)$ordinary
    # Try one piece per leaf, preferring a positive-width slab on a tie.
    live <- live[order(live$lower,live$leaf,live$a_lo==live$a_hi,live$slab),,drop=FALSE]
    old <- z$proof[["trials"]]
    key <- function(a,delta,alpha) sprintf("%a/%a/%a",a,delta,alpha)
    seen <- character()
    why <- if (nrow(live)) "already_probed" else "no_region"
    if (nrow(live) && length(old) && nrow(old)) {
        pairs <- function(x) paste(x$leaf,x$slab,sep="/")
        live <- live[!pairs(live) %in% pairs(old),,drop=FALSE]
        seen <- key(old$a,old$delta,old$alpha)
    }
    # Unary refreshes receive new identifiers. If the first midpoint was
    # already tried under its parent, still consider that leaf's other slabs.
    index <- match(live$leaf,unique(live$leaf))
    used <- logical(nrow(live))
    j <- 0L
    for (i in seq_len(nrow(live))) {
        if (j==trials) break
        if (used[index[i]]) next
        left()
        row <- live[i,,drop=FALSE]
        s <- .tree_probe_shape(row)
        if (!is.null(s)) {
            id <- key(s[[1L]],s[[2L]],s[[3L]])
            if (id %in% seen) next
            seen <- c(seen,id)
        }
        used[index[i]] <- TRUE
        j <- j+1L
        if (is.null(s)) {
            log[j,] <- list(row$leaf,row$slab,NA_real_,NA_real_,NA_real_,
                            0L,"unrepresented",NA_real_,FALSE)
            next
        }
        v <- .tree_probe_geometry(X,model,s,left)
        log[j,] <- list(row$leaf,row$slab,s[[1L]],s[[2L]],s[[3L]],v$iterations,
                        "model_refusal",NA_real_,FALSE)
        m <- tryCatch(pn_model(list(family="ordinary",shape=s,mu=v$mu,Omega=v$Omega)),
                      error=function(e) NULL)
        if (is.null(m) || !identical(m$family,"ordinary") || !identical(m$shape,s) ||
            !identical(m$mu,v$mu) || !identical(m$Omega,v$Omega)) next
        budget <- min(35,left())
        ev <- tryCatch(nllPN(X,m,tol="1e-10",diagnostics=TRUE,accelerated=TRUE,
                              control=list(max_seconds=budget)),
                       error=function(e) {
                           if (identical(e$status,"INTERNAL_ERROR")) stop(e)
                           NULL
                       })
        left()
        if (!identical(ev$status,"certified")) {
            log$status[j] <- "price_refusal"
            next
        }
        b <- .fn_interval(ev,m)
        if (b[2L]<gmp::as.bigq(row$lower))
            .bad("Certified point and regional lower bound disagree.","INTERNAL_ERROR")
        h <- .iv_up(b[2L])
        log$status[j] <- "certified"
        log$upper[j] <- h
        if (h<upper) {
            model <- m
            upper <- h
            log$accepted[j] <- TRUE
        }
    }
    if (!j) log[1L,] <- list(NA_real_,NA_integer_,NA_real_,NA_real_,NA_real_,
                             0L,why,NA_real_,FALSE)
    left()
    list(model=model,upper=upper,log=log)
}
