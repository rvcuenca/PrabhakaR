# Pull a dense intrinsic jet back to the free (bounded) user shapes, leaving
# geometry in the location and log-diagonal Cholesky chart. All calculations
# here propose moves only. The exact box score still determines stopping.
.fn_pull <- function(m,bounds,h) {
    keys <- names(bounds)
    p <- length(keys)
    active <- .nj_active[[m$family]]
    j <- seq_along(active)
    coord <- .nj_names(m$d,active)
    n <- length(coord)
    if (!identical(h$status,"certified") || !identical(attr(h,"model"),m) ||
        !identical(h$family,m$family) || !identical(h$order,2L) ||
        !identical(h$coordinate_names,coord) || !identical(names(h$value$gradient),coord) ||
        !identical(dimnames(h$value$hessian),list(coord,coord)) ||
        length(h$value$gradient)!=n || !identical(dim(h$value$hessian),c(n,n)) ||
        n-length(j)!=m$d*(m$d+3L)/2L || !p || p>3L)
        .bad("Mismatched joint derivative.","INTERNAL_ERROR")
    s <- vapply(as.list(m$shape),function(x)
        if (.num(x)) x else as.numeric(.fg_gmp_q(pcm_pnd_scalar(x,"shape"))),0)
    if (any(!is.finite(s)) || any(s<=0)) return(NULL)
    a <- s[["a"]]
    A <- as.numeric(keys=="a")
    J <- list(-A/a^2)
    K <- list(2*tcrossprod(A)/a^3)
    if (m$family=="linked") {
        J[[2L]] <- as.numeric(keys=="c")
        K[[2L]] <- matrix(0,p,p)
    } else {
        # b = a * alpha + delta. Each remaining coordinate is N(alpha)/b.
        alpha <- if (m$family=="beta") 1 else s[["alpha"]]
        T <- as.numeric(keys=="alpha")
        b <- a*alpha+s[["delta"]]
        B <- alpha*A+a*T+as.numeric(keys=="delta")
        B2 <- tcrossprod(A,T)+tcrossprod(T,A)
        ratio <- function(N,dN,d2N) {
            e <- dN*T
            list(J=e/b-N*B/b^2,K=d2N*tcrossprod(T)/b-
                (tcrossprod(e,B)+tcrossprod(B,e)+N*B2)/b^2+2*N*tcrossprod(B)/b^3)
        }
        u <- ratio(alpha^2,2*alpha,2)
        J[[2L]] <- u$J
        K[[2L]] <- u$K
        if (m$family=="ordinary") {
            v <- ratio(alpha*(1-alpha),1-2*alpha,-2)
            J[[3L]] <- v$J
            K[[3L]] <- v$K
        }
    }
    i <- seq_len(p)
    r <- n-length(j)
    M <- matrix(0,n,p+r)
    M[j,i] <- do.call(rbind,J)
    M[-j,-i] <- diag(r)
    g <- as.numeric(h$value$gradient)
    H <- matrix(as.numeric(h$value$hessian),n,n)
    if (any(!is.finite(c(g,H,M,unlist(K))))) return(NULL)
    H <- crossprod(M,H%*%M)
    # The Hessian of the shape map generally contributes away from a
    # stationary point. It can be nonzero even at a constrained optimum.
    for (l in j) H[i,i] <- H[i,i]+g[l]*K[[l]]
    list(g=as.vector(crossprod(M,g)),H=(H+t(H))/2,s=s[keys])
}

# Enumerate all faces of a quadratic on a box of dimension at most three.
# For each face solve the free block only if positive definite. A flat
# minimum also occurs on the boundary. Always retain zero as a fallback.
.fn_faces <- function(S,r,lo,hi) {
    p <- length(r)
    if (any(!is.finite(c(S,r,lo,hi))) || any(lo>0) || any(hi<0)) return(NULL)
    best <- numeric(p)
    value <- 0
    faces <- as.matrix(expand.grid(rep(list(-1:1),p)))
    for (j in seq_len(nrow(faces))) {
        state <- faces[j,]
        free <- which(state==0)
        z <- ifelse(state<0,lo,ifelse(state>0,hi,0))
        if (length(free)) {
            C <- tryCatch(chol(S[free,free,drop=FALSE]),error=function(e) NULL)
            if (is.null(C)) next
            b <- (r+as.vector(S%*%z))[free]
            solved <- tryCatch(-backsolve(C,forwardsolve(t(C),b)),error=function(e) NULL)
            if (is.null(solved)) next
            z[free] <- solved
        }
        if (any(!is.finite(z)) || any(z<lo | z>hi)) next
        v <- sum(z*(r+0.5*as.vector(S%*%z)))
        if (is.finite(v) && v<value) { best <- z; value <- v }
    }
    best
}

# Regularize and eliminate geometry, solve the remaining shape problem
# and recover the conditional geometry step. All entries are proposals.
.fn_bounded <- function(m,bounds,a) {
    z <- .fn_pull(m,bounds,a$jet)
    if (is.null(z)) return(NULL)
    dir <- a$dir
    s <- z$s
    i <- seq_along(s)
    k <- seq_along(z$g)[-i]
    scale <- c(s,dir$scale)
    A <- z$H*tcrossprod(scale)
    g <- scale*z$g
    if (any(!is.finite(c(A,g)))) return(NULL)
    e <- tryCatch(eigen(A[k,k,drop=FALSE],symmetric=TRUE),error=function(e) NULL)
    if (is.null(e) || any(!is.finite(c(e$values,e$vectors)))) return(NULL)
    lambda <- pmax(e$values,max(1e-9,max(abs(e$values))*1e-6))
    inv <- e$vectors%*%(t(e$vectors)/lambda)
    K <- A[k,i,drop=FALSE]
    S <- A[i,i,drop=FALSE]-crossprod(K,inv%*%K)
    r <- g[i]-as.vector(crossprod(K,inv%*%g[k]))
    lower <- vapply(bounds,min,0)
    upper <- vapply(bounds,max,0)
    lo <- (lower-s)/s
    hi <- (upper-s)/s
    ds <- .fn_faces((S+t(S))/2,r,pmax(-.75,lo),pmin(.75,hi))
    if (is.null(ds)) return(NULL)
    dg <- -as.vector(inv%*%(g[k]+K%*%ds))
    if (any(!is.finite(dg))) return(NULL)
    cap <- 1/max(1,max(abs(dg)))
    goal <- ifelse(ds==lo,lower,ifelse(ds==hi,upper,s+s*ds))
    dir$step <- dg*scale[k]
    if (any(!is.finite(c(goal,dir$step)))) return(NULL)
    list(dir=dir,s=s,goal=goal,cap=cap,lower=lower,upper=upper,change=ds!=0)
}

.fn_bounded_trial <- function(m,z,t) {
    w <- t*z$cap
    value <- if (w==1) z$goal else z$s+w*(z$goal-z$s)
    value <- pmax(z$lower,pmin(z$upper,value))
    # A character vector would coerce a new double into rounded text.
    # Keep fixed and untouched entries exact, even for mixed inputs.
    if (any(z$change)) {
        if (!.num(m$shape)) m$shape <- as.list(m$shape)
        for (k in which(z$change)) m$shape[[names(z$s)[k]]] <- value[[k]]
    }
    .sp_trial(m,z$dir,w)
}
