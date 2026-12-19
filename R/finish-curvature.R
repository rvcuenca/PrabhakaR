# Large charts. L L' is the current scatter and z = L^-1(x-mu).
# A local change M = [B | h] acts on each row by z -> (I+B)z + h,
# where B is lower triangular. The new Cholesky factor is L(I+B)^-1.
# Only first derivatives and objective values are enclosed. The matrices
# below are numerical proposal data and never curvature certificates.
.fn_lower <- function(M) {
    M[upper.tri(M) & col(M)<=nrow(M)] <- 0
    M
}

.fn_local_score <- function(m,jet,L) {
    d <- m$d
    i <- seq_len(d)
    g <- as.numeric(jet$value$gradient[-seq_along(.nj_active[[m$family]])])
    if (any(!is.finite(g))) return(NULL)
    G <- matrix(0,d,d)
    G[upper.tri(G,diag=TRUE)] <- g[-i]
    diag(G) <- diag(G)/diag(L)
    # dL = -L B, dmu = -L h, d eta_j = -B_jj.
    P <- -.fn_lower(crossprod(L,cbind(t(G),g[i])))/jet$n
    if (all(is.finite(P))) P
}

# In this chart the determinant term is -sum log(1+B_jj) per row.
# The radial Hessian in z is w (I - zz'/(a+q)) for q = z'z/2.
.fn_student_operator <- function(Z,a) {
    n <- nrow(Z)
    d <- ncol(Z)
    q <- rowSums(Z*Z)/2
    den <- a+q
    w <- (a+d/2)/den
    if (any(!is.finite(den)) || any(!is.finite(w)) || any(w<=0)) return(NULL)
    Y <- cbind(Z,1)
    adjoint <- function(D) .fn_lower(crossprod(D,Y)/n)
    product <- function(M) {
        D <- tcrossprod(Y,M)
        A <- adjoint(w*(D-Z*(rowSums(Z*D)/den)))
        diag(A) <- diag(A)+diag(M)
        A
    }
    # Additional derivatives in log(a). Avoid extreme scales where
    # differences of the two trigamma evaluations lose significance.
    shape <- function(g) {
        if (!is.finite(g) || a<1e-6 || a>1e5) return(NULL)
        p <- d/2
        h <- adjoint((a/den*((q-p)/den))*Z)
        b <- g-p+a^2*(trigamma(a)-trigamma(a+p))+
            mean((p-a+a*w)*(q/den))
        if (is.finite(b) && all(is.finite(h))) list(cross=h,diagonal=b)
    }
    list(product=product,shape=shape)
}

# Truncated CG from zero. Retain a previous descent iterate on
# nonpositive curvature. No dense k by k array is formed.
.fn_cg <- function(product,rhs,available) {
    v <- r <- rhs
    x <- matrix(0,nrow(r),ncol(r))
    initial <- norm2 <- sum(r*r)
    count <- 0L
    status <- "limit"
    # Do not report convergence when the residual norm itself underflows.
    if (!is.finite(initial) || (initial==0 && any(rhs!=0))) status <- "range"
    else if (initial==0) status <- "solved"
    else for (j in seq_len(48L)) {
        if (!available(2L)) { status <- "stopped"; break }
        A <- product(v)
        count <- j
        curvature <- sum(A*v)
        if (!is.finite(curvature)) { status <- "range"; break }
        if (curvature<=1e-12*sum(v*v)) { status <- "truncated"; break }
        alpha <- norm2/curvature
        trial <- x+alpha*v
        r <- r-alpha*A
        err <- sum(r*r)
        if (!is.finite(err) || any(!is.finite(trial)) ||
            (err==0 && any(r!=0) && 1e-16*initial==0)) {
            status <- "range"; break
        }
        x <- trial
        if (err<=1e-16*initial) { status <- "solved"; break }
        v <- r+(err/norm2)*v
        norm2 <- err
    }
    list(step=x,count=count,status=status)
}

# Eliminate the geometry block for bounded Student shape. Solve the
# scalar quadratic only after two numerical solves with small residuals.
.fn_schur <- function(op,a,jet,ab,P,D,available) {
    g <- (-as.numeric(jet$value$gradient[1L])/a)/jet$n
    s <- op$shape(g)
    if (is.null(s)) return(NULL)
    y <- .fn_cg(op$product,s$cross,available)
    out <- list(count=y$count,status=y$status)
    if (y$status!="solved") return(out)
    pivot <- s$diagonal-sum(s$cross*y$step)
    if (!is.finite(pivot) || pivot<=1e-10) return(out)
    z <- -(g+sum(s$cross*D))/pivot
    if (!is.finite(z)) return(out)
    target <- max(log(ab[1L]),min(log(ab[2L]),log(a)+z))
    delta <- target-log(a)
    step <- D-delta*y$step
    slope <- sum(step*P)+delta*g
    if (delta==0 || !is.finite(slope) || slope>=0) return(out)
    out$joint <- list(step=step,log_a=log(a),delta=delta,target=target,ab=ab)
    out
}

.fn_large <- function(X,m,jet,bounds,available) {
    L <- tryCatch(t(chol(m$Omega)),error=function(e) NULL)
    if (is.null(L)) return(NULL)
    P <- .fn_local_score(m,jet,L)
    if (is.null(P)) return(NULL)
    D <- -P
    diag(D) <- diag(D)/2
    out <- list(L=L,move="scaled_score",products=0L,solve="unused",
                shape_solve="unused",joint=NULL)
    if (m$family=="student") {
        a <- as.numeric(.sp_values(.resolve(m,compact=TRUE)$law)$a)
        if (is.finite(a) && a>0) {
            Z <- t(forwardsolve(L,t(X)-m$mu))
            op <- .fn_student_operator(Z,a)
            if (!is.null(op)) {
                cg <- .fn_cg(op$product,-P,available)
                out$products <- cg$count
                out$solve <- cg$status
                slope <- sum(P*cg$step)
                if (is.finite(slope) && slope<0) {
                    D <- cg$step
                    out$move <- "student_cg"
                }
                if (length(bounds) && cg$status=="solved") {
                    s <- .fn_schur(op,a,jet,bounds$a,P,D,available)
                    if (!is.null(s)) {
                        out$products <- out$products+s$count
                        out$shape_solve <- s$status
                        out$joint <- s$joint
                    }
                }
            }
        }
    }
    if (any(D!=0)) out$step <- D else out$move <- NULL
    out
}

.fn_large_trial <- function(m,v,t,joint) {
    d <- m$d
    M <- if (joint) v$joint$step else v$step
    # Cap the Frobenius norm below one to keep I+B invertible.
    top <- max(abs(M))
    w <- t
    if (top>0) w <- t*min(1,(0.75/sqrt(sum((M/top)^2)))/top)
    s <- m$shape
    if (joint) {
        h <- v$joint
        u <- if (w==1) h$target else h$log_a+w*h$delta
        ab <- h$ab
        a <- if (u<=log(ab[1L])) ab[1L] else if (u>=log(ab[2L])) ab[2L] else
            min(ab[2L],max(ab[1L],exp(u)))
        s <- list(a=a)
    }
    M <- w*M
    K <- diag(d)+M[,seq_len(d),drop=FALSE]
    L <- t(backsolve(t(K),t(v$L)))
    if (any(!is.finite(L)) || any(diag(L)<=0)) return(NULL)
    mu <- m$mu-as.vector(L %*% M[,d+1L])
    .fitpn_spec(m,mu,tcrossprod(L),s,TRUE)
}
