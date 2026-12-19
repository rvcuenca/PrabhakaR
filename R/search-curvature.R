.sp_q <- function(x) {
    if (is.double(x) && !is.object(x)) gmp::as.bigq(as.vector(x))
    else .pcm_mpfr_as_bigq(x,362160L)
}

# Pull the intrinsic gradient back to the *supplied* box. Each column
# of the Jacobian is a rational vector. Outward signs at a face are
# compatible with constrained minimization.
.sp_box_score <- function(h,m,bounds,law) {
    if (!length(bounds)) return(NULL)
    Q <- gmp::as.bigq
    vals <- .sp_values(law)
    a <- vals$a
    idx <- seq_along(.nj_active[[m$family]])
    g <- .sp_q(h$value$gradient[idx])
    r <- .sp_q(h$abs_error$gradient[idx])
    tab <- lapply(names(bounds),function(k) {
        da <- as.integer(k=="a")
        J <- -da/a^2L
        if (m$family=="linked") J <- c(J,Q(as.integer(k=="c")))
        if (m$family %in% c("ordinary","beta")) {
            t <- Q(law$alpha)
            b <- Q(law$b)
            dt <- as.integer(k=="alpha")
            db <- da*t+dt*a+as.integer(k=="delta")
            J <- c(J,2L*t*dt/b-t^2L*db/b^2L)
            if (m$family=="ordinary")
                J <- c(J,(1L-2L*t)*dt/b-t*(1L-t)*db/b^2L)
        }
        stopifnot(length(J)==length(idx))
        y <- sum(J*g)
        e <- sum(abs(J)*r)
        lo <- y-e
        hi <- y+e
        ab <- Q(bounds[[k]])
        x <- vals[[k]]
        stopifnot(x>=ab[1L],x<=ab[2L])
        side <- if (x==ab[1L]) "lower" else if (x==ab[2L]) "upper" else "interior"
        ok <- switch(side,lower=lo>=0L,upper=hi<=0L,interior=lo==0L && hi==0L)
        bad <- (side!="lower" && lo>0L) || (side!="upper" && hi<0L)
        data.frame(coordinate=k,position=side,lower=as.character(lo),upper=as.character(hi),
             condition=if (bad) "violated" else if (ok) "satisfied" else "inconclusive",
             stringsAsFactors=FALSE)
    })
    do.call(rbind,tab)
}

# Work only on the geometry block in the log-diagonal Cholesky chart.
# Numerical eigenvectors propose directions. Exact interval arithmetic
# separately tests whether a represented direction has negative curvature.
.sp_direction <- function(m,h,ix) {
    d <- m$d
    L <- tryCatch(t(chol(m$Omega)),error=function(e) NULL)
    if (is.null(L)) return(NULL)
    u <- sqrt(diag(m$Omega))
    ij <- which(upper.tri(L,diag=TRUE),arr.ind=TRUE)
    scale <- c(u,ifelse(ij[,1L]==ij[,2L],1,u[ij[,2L]]))
    k <- length(ix)
    stopifnot(length(scale)==k)
    pos <- as.vector(outer(ix,(ix-1L)*length(h$coordinate_names),"+"))
    H <- matrix(as.numeric(h$value$hessian[pos]),k,k)
    g <- scale*as.numeric(h$value$gradient[ix])
    A <- scale*t(scale*H)
    if (any(!is.finite(A)) || any(!is.finite(g))) return(NULL)
    eig <- tryCatch(eigen(A,symmetric=TRUE),error=function(e) NULL)
    if (is.null(eig) || any(!is.finite(eig$values)) ||
        any(!is.finite(eig$vectors))) return(NULL)
    v <- eig$vectors[,k]
    direction <- scale*v
    proof <- NULL
    if (eig$values[k]<0 && all(is.finite(direction))) {
        q <- gmp::as.bigq(direction)
        p <- q[rep(seq_len(k),k)]*q[rep(seq_len(k),each=k)]
        hi <- sum(p*.sp_q(h$value$hessian[pos])+
                  abs(p)*.sp_q(h$abs_error$hessian[pos]))
        if (hi<0L) proof <- list(direction=setNames(direction,h$coordinate_names[ix]),
                                upper=as.character(hi))
    }
    if (!is.null(proof)) {
        step <- direction
        move <- "negative_curvature"
    } else {
        floor <- max(1e-10,max(abs(eig$values))*1e-8)
        z <- -as.vector(eig$vectors %*%
              (as.vector(crossprod(eig$vectors,g))/pmax(floor,eig$values)))
        if (any(!is.finite(z))) return(NULL)
        step <- scale*(z/max(1,max(abs(z))))
        move <- "regularized_newton"
    }
    list(step=step,move=move,proof=proof,L=L,ij=ij,scale=scale)
}

.sp_trial <- function(m,dir,fraction) {
    step <- fraction*dir$step
    i <- seq_len(m$d)
    L <- dir$L
    ij <- dir$ij[,2:1,drop=FALSE]
    diagpos <- ij[,1L]==ij[,2L]
    L[ij[!diagpos,,drop=FALSE]] <- L[ij[!diagpos,,drop=FALSE]]+step[-i][!diagpos]
    diag(L) <- diag(L)*exp(step[-i][diagpos])
    if (any(!is.finite(L)) || any(diag(L)<=0)) return(NULL)
    .fitpn_spec(m,m$mu+step[i],tcrossprod(L),m$shape,TRUE)
}

# If every row of D H D has a positive Gershgorin lower bound,
# the exact geometry block H is positive definite by congruence.
.sp_positive <- function(h,ix,scale) {
    n <- length(h$coordinate_names)
    s <- gmp::as.bigq(scale)
    for (j in seq_along(ix)) {
        pos <- ix[j]+(ix-1L)*n
        a <- .sp_q(h$value$hessian[pos])
        r <- .sp_q(h$abs_error$hessian[pos])
        if ((a[j]-r[j])*s[j]<=sum((abs(a[-j])+r[-j])*s[-j])) return(FALSE)
    }
    TRUE
}

.sp_assess <- function(X,m,bounds,batch) {
    ns <- length(.nj_active[[m$family]])
    dense <- ns+m$d+m$d*(m$d+1L)/2L<=128L
    point <- .resolve(m,compact=TRUE)
    h <- .fitpn_numeric(.nll_run(batch$data,batch$n,point,batch$coord,batch$tol,
        batch$eps,.batch_defaults,if (dense) 2L else 1L,NULL,"auto",TRUE,FALSE,TRUE))
    if (!identical(h$status,"certified"))
        return(list(report=list(first_order="unavailable",curvature="unavailable",
                    negative_curvature=NULL,shape=NULL,geometry_sign=NULL,
                    residual_lower=NA_character_,residual_upper=NA_character_)))
    ix <- seq.int(ns+1L,length(h$coordinate_names))
    signs <- h$gradient_sign[ix]
    shape <- .sp_box_score(h,m,bounds,point$law)
    # Distance of the gradient from the signs allowed by the box.
    # The infinity norm below is per row in the stated coordinates.
    g <- abs(.sp_q(h$value$gradient[ix]))
    e <- .sp_q(h$abs_error$gradient[ix])
    zero <- gmp::as.bigq(0L)
    low <- max(zero,max(g-e))
    high <- max(g+e)
    for (j in seq_along(bounds)) {
        lo <- gmp::as.bigq(shape$lower[j])
        hi <- gmp::as.bigq(shape$upper[j])
        if (shape$position[j]!="lower") {
            low <- max(low,lo)
            high <- max(high,hi)
        }
        if (shape$position[j]!="upper") {
            low <- max(low,-hi)
            high <- max(high,-lo)
        }
    }
    bad <- low>0L
    ok <- high==0L
    stopifnot(high>=low,low>=0L,
              bad==(any(signs!=0L,na.rm=TRUE) || any(shape$condition=="violated")))
    dir <- if (dense) .sp_direction(m,h,ix)
    proof <- dir$proof
    positive <- !is.null(dir) && is.null(proof) && .sp_positive(h,ix,dir$scale)
    list(dir=dir,jet=h,report=list(
         first_order=if (bad) "excluded" else if (ok) "satisfied" else "inconclusive",
         residual_lower=as.character(low/nrow(X)),residual_upper=as.character(high/nrow(X)),
         geometry_sign=signs,shape=shape,negative_curvature=proof,
         curvature=if (!is.null(proof)) "negative_direction" else if (!dense)
             "size_limit" else if (is.null(dir)) "unavailable" else if (positive)
             "positive_definite" else "inconclusive"))
}

.sp_refine <- function(X,z,bounds,batch,polish,allowance=Inf,expired=NULL) {
    at_start <- z$evaluations
    z$polish_steps <- 0L
    z$derivative_evaluations <- 0L
    z$polish_reason <- "disabled"
    z$negative_steps <- list()
    for (j in seq_len(polish+1L)) {
        if (z$evaluations-at_start+z$derivative_evaluations>=allowance ||
            (!is.null(expired) && expired())) {
            # A derivative for a different point must never be reported.
            z$optimality <- NULL
            z$polish_reason <- "budget_limit"
            break
        }
        check <- .sp_assess(X,z$model,bounds,batch)
        z$derivative_evaluations <- j
        z$optimality <- check$report
        if (j>polish) {
            if (polish>0L) z$polish_reason <- "polish_limit"
            break
        }
        dir <- check$dir
        if (is.null(dir)) {
            z$polish_reason <- "direction_unavailable"
            break
        }
        fractions <- 2^-(0:5)
        if (!is.null(dir$proof)) fractions <- as.vector(rbind(fractions,-fractions))
        old <- nrow(z$trace)
        lo <- gmp::as.bigq(z$trace$lower[old])
        chosen <- NULL
        timed <- FALSE
        for (f in fractions) {
            if (!is.null(chosen) && f>0) break
            if (z$evaluations-at_start+j>=allowance) break
            p <- .sp_trial(z$model,dir,f)
            if (!is.null(p) && !is.null(expired) && expired()) {
                timed <- TRUE
                break
            }
            if (!is.null(p)) z$evaluations <- z$evaluations+1L
            trial <- if (!is.null(p)) .fitpn_numeric(.fitpn_measure(batch,p))
            if (is.null(trial)) {
                z$refusals <- z$refusals+1L
                next
            }
            if (trial$hi<lo && (is.null(chosen) || trial$hi<chosen$hi))
                chosen <- trial
        }
        if (is.null(chosen)) {
            z$polish_reason <- if (timed || z$evaluations-at_start+j>=allowance)
                "budget_limit" else "no_verified_step"
            break
        }
        stopifnot(chosen$hi<lo)
        if (!is.null(dir$proof))
            z$negative_steps[[as.character(old)]] <- list(model=z$model,proof=dir$proof)
        z$model <- chosen$model
        z$evaluation <- chosen$evaluation
        z$trace <- rbind(z$trace,.fitpn_row(chosen,old,dir$move,z$iterations+j))
        z$polish_steps <- j
    }
    z
}
