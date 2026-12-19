# Fixed Student geometry only. With R = chol(Omega), z = (x - mu) R^-1
# the trial transforms z to z exp(-B/2) - u in a whitened frame. For
# D = 2a + zz', D' = -2zu' - zBz', D'' = ||u + zB||^2 + ||u||^2.
# Off-diagonal coefficients divide by sqrt(2) in the symmetric matrix
# so the Euclidean coefficient norm is its Frobenius norm. This entire
# calculation is numerical and can only propose models.
.rs_jet <- function(X,m,a) {
    R <- tryCatch(chol(m$Omega),error=function(e) NULL)
    if (is.null(R) || !is.finite(a) || a<=0) return(NULL)
    Z <- t(forwardsolve(t(R),t(X)-m$mu))
    D <- 2*a+rowSums(Z*Z)
    if (any(!is.finite(D)) || any(D<=0)) return(NULL)
    n <- nrow(Z)
    d <- ncol(Z)
    ij <- which(upper.tri(R,diag=TRUE),arr.ind=TRUE)
    k <- d+nrow(ij)
    J <- matrix(0,n,k)
    H <- matrix(0,k,k)
    w <- 1/D
    for (j in seq_len(d)) {
        C <- matrix(0,n,k)
        C[,j] <- 1
        for (h in which(ij[,1L]==j | ij[,2L]==j)) {
            u <- sum(ij[h,])-j
            C[,d+h] <- if (u==j) Z[,j] else Z[,u]/sqrt(2)
        }
        J <- J-Z[,j]*C
        H <- H+crossprod(C,w*C)
        H[j,j] <- H[j,j]+sum(w)
    }
    J[,seq_len(d)] <- -2*Z
    J <- J*w
    H <- (a+d/2)*(H-crossprod(J))
    g <- (a+d/2)*colSums(J)
    diagpos <- d+which(ij[,1L]==ij[,2L])
    g[diagpos] <- g[diagpos]+n/2
    if (any(!is.finite(g)) || any(!is.finite(H))) return(NULL)
    e <- tryCatch(eigen(H,symmetric=TRUE),error=function(e) NULL)
    if (is.null(e) || any(!is.finite(e$values)) || any(!is.finite(e$vectors))) return(NULL)
    list(R=R,g=g,H=H,e=e)
}

# A shifted solve with a radius constraint. A hard case can yield a
# zero step. No negative-curvature or stationarity claim follows.
.rs_step <- function(jet,radius) {
    V <- jet$e$vectors
    lam <- jet$e$values
    scale <- max(abs(lam),abs(jet$g))
    if (scale==0) return(NULL)
    lam <- lam/scale
    v <- drop(crossprod(V,jet$g/scale))
    lo <- max(0,1e-12-min(lam))
    if (any(lam+lo<=0)) return(NULL)
    if (sum((v/(lam+lo))^2)>radius^2) {
        hi <- lo+sqrt(sum(v^2))/radius+1
        for (i in seq_len(58L)) {
            mid <- (lo+hi)/2
            if (sum((v/(lam+mid))^2)>radius^2) lo <- mid else hi <- mid
        }
        lo <- hi
    }
    u <- -as.vector(V %*% (v/(lam+lo)))
    if (any(!is.finite(u)) || !any(u!=0) || sum(u^2)>radius^2*(1+1e-10)) return(NULL)
    u
}

.rs_trial <- function(m,R,u) {
    d <- ncol(R)
    B <- matrix(0,d,d)
    B[upper.tri(B,diag=TRUE)] <- u[-seq_len(d)]
    B[upper.tri(B)] <- B[upper.tri(B)]/sqrt(2)
    B[lower.tri(B)] <- t(B)[lower.tri(B)]
    e <- tryCatch(eigen(B,symmetric=TRUE),error=function(e) NULL)
    if (is.null(e) || any(!is.finite(e$values)) || any(!is.finite(e$vectors))) return(NULL)
    L <- e$vectors %*% (exp(e$values/2)*crossprod(e$vectors,R))
    mu <- m$mu+as.vector(u[seq_len(d)] %*% L)
    .fitpn_spec(m,mu,crossprod(L),m$shape,TRUE)
}

# Least upper endpoint among candidates with sufficiently separated
# locations, measured in the pooled scatter. Scheduling only.
.rs_seeds <- function(result,calls) {
    k <- result$finish$selected
    if (calls<9L) return(k)
    m <- result$fits[[k]]$model
    id <- k
    best <- NULL
    for (j in names(result$fits)) {
        f <- result$fits[[j]]
        if (j==k || f$status!="candidate") next
        p <- f$model
        R <- tryCatch(chol(m$Omega/2+p$Omega/2),error=function(e) NULL)
        if (is.null(R)) next
        v <- forwardsolve(t(R),p$mu-m$mu)
        if (!all(is.finite(v)) || sum(v*v)<.25) next
        hi <- .fn_interval(f$evaluation,p)[2L]
        if (is.null(best) || hi<best) {
            id <- c(k,j)
            best <- hi
        }
    }
    id
}

.rs_run <- function(ctx,result,calls,expired=NULL) {
    f <- result$finish
    used <- 0L
    ledger <- list()
    out <- list(status=f$status,selected=f$selected,model=f$model,
        evaluation=f$evaluation,optimality=f$optimality,calls=calls,spent=used,
        improved=FALSE,receipts=ledger,reason="no_candidate",
        global_optimality_certified=FALSE)
    if (f$status!="candidate") return(out)
    timed <- FALSE
    open <- function() {
        if (!timed && !is.null(expired) && expired()) timed <<- TRUE
        !timed
    }
    best <- .fn_interval(f$evaluation,f$model)
    b <- ctx$batch
    if (b$eps>gmp::as.bigq(10L)^(-26L)) {
        b$eps <- gmp::as.bigq(10L)^(-26L)
        b$tol <- "1e-26"
    }
    b$finish_scalar <- TRUE
    out$seeds <- if (calls>=3L && open()) .rs_seeds(result,calls) else character()
    if (length(out$seeds)) a <- as.numeric(gmp::as.bigq(ctx$out$existence$a))
    for (id in out$seeds) {
        z <- result$fits[[id]]
        m <- z$model
        box <- .fn_interval(z$evaluation,m)
        # Leave one assessment for the final winner. Split the other
        # calls evenly, carrying savings from the first path to its rival.
        end <- calls-1L
        if (length(out$seeds)>1L && id==out$seeds[1L]) end <- (end+1L)%/%2L
        radius <- 1.5
        while (used+2L<=end && open()) {
            used <- used+1L
            jet <- .rs_jet(ctx$X,m,a)
            ledger[[used]] <- list(start=id,action="proposal_jet",model=m,ok=!is.null(jet))
            if (is.null(jet) || max(abs(jet$g))<=1e-13*nrow(ctx$X)) break
            moved <- FALSE
            for (h in seq_len(7L)) {
                if (used>=end || !open()) break
                u <- .rs_step(jet,radius)
                if (is.null(u)) break
                p <- .rs_trial(m,jet$R,u)
                if (!is.null(p) && !identical(p$record,m) && open()) {
                    used <- used+1L
                    t <- .fitpn_numeric(.fitpn_measure(b,p))
                    price <- if (!is.null(t)) .fn_interval(t$evaluation,p$record)
                    moved <- !is.null(t) && price[2L]<box[1L]
                    elect <- moved && price[2L]<best[1L]
                    ledger[[used]] <- list(start=id,action="trial",model=p$record,
                        ok=!is.null(t),tol=b$tol,interval=as.character(price),
                        previous_lower=as.character(box[1L]),accepted=moved,
                        incumbent_lower=as.character(best[1L]),elected=elect,radius=radius)
                    if (moved) {
                        m <- p$record
                        box <- price
                        if (elect) {
                            best <- box
                            out$improved <- TRUE
                            out$selected <- id
                            out$model <- m
                            out$evaluation <- t$evaluation
                            out$optimality <- NULL
                        }
                        radius <- min(1.5,2*radius)
                        break
                    }
                }
                radius <- radius/3
            }
            if (!moved) break
        }
    }
    if (out$improved && open()) {
        used <- used+1L
        out$optimality <- .sp_assess(ctx$X,out$model,NULL,ctx$batch)$report
        ledger[[used]] <- list(start=out$selected,action="assess",model=out$model,
            ok=out$optimality$first_order!="unavailable",report=out$optimality)
    }
    stopifnot(used<=calls,used==length(ledger),identical(attr(out$evaluation,"model"),out$model))
    out$receipts <- ledger
    out$spent <- used
    out$reason <- if (timed) "cpu_limit" else if (calls<3L) "insufficient_calls" else "finished"
    out
}
