# A bounded, experimental Student alternative when even the central half
# of the radii spans more than eight octaves. X is median-centered and
# scaled by coordinate MAD. The spread screen is heuristic, not a test.
.pn_tail_pilot <- function(X, family) {
    n <- nrow(X)
    d <- ncol(X)
    p <- d/2
    D <- t(X)
    b <- abs(D[1L,])
    if (d>1L) for (j in 2:d) b <- pmax(b,abs(D[j,]))
    v <- stats::quantile(b,c(.25,.75),names=FALSE,type=1)
    if (v[1L]<=0 || log(v[2L])-log(v[1L]) <= 8*log(2)) return(NULL)
    gap <- 2*(log(v[2L])-log(v[1L]))

    # Initialize using the exponential log-squared-radius tail. At each
    # location, unit determinant shape V and a, profile h = log(a)+s,
    # s = log(det(Omega))/d. The Student scale equation is
    # mean(plogis(h-log(q/2))) = a/(a+p), q the V squared distance.
    a <- log(3)/gap
    V <- diag(d)
    mu <- numeric(d)
    for (i in seq_len(96L)) {
        Y <- D-mu
        b <- abs(Y[1L,])
        if (d>1L) for (j in 2:d) b <- pmax(b,abs(Y[j,]))
        use <- b>0
        target <- a/(a+p)
        if (!all(is.finite(b)) || sum(!use)>=n*target)
            stop("Diffuse Student pilot has insufficient distinct central support.")
        b[!use] <- 1
        U <- t(Y)/b
        L <- t(chol(V))
        q <- colSums(forwardsolve(L,t(U))^2)/2
        ly <- 2*log(b)+log(q)
        # The lower endpoint must also handle an observation at the center.
        low <- stats::qlogis((n*target-sum(!use))/sum(use))
        h <- stats::uniroot(function(z) mean(stats::plogis(z-ly))-target,
            c(min(ly[use])+low-1, max(ly[use])+low+1),tol=1e-10)$root
        s <- h-log(a)
        if (i==96L) break
        w <- stats::plogis(h-ly)
        # Stable weighted residuals divided by exp(h/2). Tiny weights
        # can underflow although the weighted scatter contribution cannot.
        q[!use] <- 1
        W <- U*sqrt(stats::plogis(ly-h)/q/sum(w))
        sw <- sqrt(w/sum(w))
        u <- colSums(W*sw)
        dm <- exp(h/2)*u
        J <- crossprod(W-tcrossprod(sw,u))
        if (any(!is.finite(J)) || rcond(J)<1e-12)
            stop("Numerically singular diffuse Student pilot.")
        J <- J/exp(2*mean(log(diag(chol(J)))))
        # Student shape score at the profiled scale, using psi(a+1)
        # rather than cancelling two terms of order 1/a.
        y <- ly-h
        a1 <- 1/(mean(pmax(y,0)+log1p(exp(-abs(y)))) +
                 digamma(a+1)-digamma(a+p))
        if (!is.finite(a1) || a1<=0)
            stop("Diffuse Student shape update is unresolved.")
        change <- max(abs(log(a1/a)),max(abs(forwardsolve(L,u))),
                      max(abs(forwardsolve(L,t(forwardsolve(L,J)))-diag(d))))
        if (!is.finite(change)) stop("Diffuse Student pilot is unresolved.")
        if (change<=1e-7) break
        a <- a1
        mu <- mu+dm
        V <- J
    }
    O <- exp(s)*V
    if (any(!is.finite(c(O,mu,s))) || any(diag(O)<=0))
        stop("Unrepresentable diffuse Student scatter.")
    invisible(chol(O))
    # A bounded pilot does not establish likelihood existence, convergence
    # or subfamily identification. Record the last tested update separately.
    list(family="student",xi=c(a=a),mu=mu,Omega=O,s=s,h=h,
         method="student_rescue",n=n,d=d,
         scoring=list(status="profile_step",nonzero=sum(use)),
         diagnostic=list(shape_limited=NA,dimension_caution=n<4*d,
             expansion=list(trigger=FALSE,search=FALSE),
             rescue=list(log_squared_iqr=gap,automatic_restriction=family=="auto",
                         working_family="student",updates=i-1L,
                         last_change=change,converged=change<=1e-7)))
}
