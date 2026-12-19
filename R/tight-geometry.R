# Stationary geometry on the full tie-preserving cover. See tight-geometry.md.
.tg_center <- function(r,d) {
    q <- gmp::as.bigq
    p <- q(d)/2L
    bound <- setNames(rep(NA_character_,5L),.families)
    if (r$gaussian) bound["gaussian"] <- "1"
    for (f in .families[-1L]) {
        x <- r[[f]]
        if (!nrow(x)) next
        A <- q(x$a_hi)
        v <- 1L+p/q(x$a_lo)
        if (f=="linked") {
            t <- q(x$ac_lo)
            v <- v*(1L-p*t*t/((A+t)*(A+t*p)))
        } else if (f %in% c("ordinary","beta")) {
            b <- if (f=="beta") A+q(x$delta_hi) else A+q(x$r_hi)
            a <- if (f=="beta") q(1L) else q(x$alpha_lo)
            v <- v*(1L-p/((b+1L)*(b+p)))/(1L+a*a*p/(1L+a*(b+p)))
        }
        bound[f] <- as.character(max(v))
    }
    u <- max(q(bound[!is.na(bound)]))
    if (u<1L || u>d+1L) .bad("Invalid center bound.","internal_error")
    list(upper=min(d+1L,.iv_up(u)),exact=as.character(u),by_family=bound)
}

# Scaling proposals accelerates the pinned fixed point. Only the exact
# leverage test below can admit any such candidate into the enclosure.
.tg_frame <- function(P,L,j,lo,hi,steps) {
    n <- nrow(P)
    k <- ncol(P)/2
    c0 <- k-.5/hi
    w <- L
    w[j] <- lo
    for (step in seq_len(steps)) {
        V <- chol2inv(chol(crossprod(P,w*P)))
        radius <- rowSums((P%*%V)*P)*n/2
        w <- k/(radius+c0)
        w[j] <- lo
        V <- chol2inv(chol(crossprod(P,w*P)))
        a <- lo*sum(V*tcrossprod(P[j,]))*n/2
        b <- c0*sum(w[-j])
        r <- 2*a/n
        t <- k*(1-r)+b*r
        scale <- 2*(a-k*r)/(t+sqrt(t*t+4*b*(1-r)*(a-k*r)))
        w <- w*scale
        w[j] <- lo
    }
    V <- chol2inv(chol(crossprod(P,w*P)))
    radius <- rowSums((P%*%V)*P)*n/2
    w*min(1,min((k/w-radius)[-j])/c0)*(1-2^-20)
}

# Exact n/2 times the diagonal of Z (Z' diag(y) Z)^(-1) Z'.
# Orthogonalize the columns for the weighted inner product. Changing
# column basis leaves the expression invariant and the new Gram matrix
# is diagonal. The extra intercept makes every row leverage positive.
# Use only vectors of GMP rationals, including for the trace check.
.tg_radius <- function(cols,y) {
    n <- length(y)
    m <- length(cols)
    if (!m || n<m || !inherits(y,"bigq") || !isTRUE(all(y>0L)) ||
        !all(vapply(cols,function(x) inherits(x,"bigq") && length(x)==n,
                    logical(1L)))) return(NULL)
    h <- gmp::as.bigq(integer(n))
    for (k in seq_len(m)) {
        v <- cols[[k]]
        w <- y*v
        pivot <- sum(w*v)
        if (!isTRUE(pivot>0L)) return(NULL)
        h <- h+v*v/pivot
        if (k<m) for (l in seq.int(k+1L,m)) {
            t <- cols[[l]]
            cols[[l]] <- t-v*(sum(w*t)/pivot)
        }
    }
    leverage <- y*h
    if (!inherits(h,"bigq") || !isTRUE(all(leverage>0L & leverage<=1L)) ||
        !isTRUE(sum(leverage)==m))
        .bad("Invalid exact frame leverage.","internal_error")
    h*n/2L
}

.tg_frames <- function(X,L,steps,bands) {
    n <- nrow(X)
    m <- ncol(X)+1L
    q <- gmp::as.bigq
    edge <- exp(seq(-log(m),0,length.out=bands+1L))
    edge[1L] <- (1-2^-50)/m
    edge[bands+1L] <- 1
    if (q(edge[1L])*m>1L || any(diff(edge)<=0) || q(edge[2L])*m<=1L)
        .bad("Invalid mean partition.","internal_error")
    Z <- cbind(X,1)
    P <- tryCatch(qr.Q(qr(Z)),error=function(e) NULL)
    # Convert the original doubles exactly, never the whitened proposals.
    cols <- lapply(c(m,seq_len(m-1L)),function(i) q(unname(Z[,i])))
    K <- q(m)/2L
    out <- vector("list",bands)
    floors <- matrix(0,n,bands)
    for (b in seq_len(bands)) {
        lo <- edge[b]
        hi <- edge[b+1L]
        C <- K-q(1L)/(2L*q(hi))
        witness <- matrix(0,n,n)
        accepted <- !is.null(P)
        if (accepted) for (j in seq_len(n)) {
            u <- tryCatch(.tg_frame(P,L,j,lo,hi,steps),error=function(e) NULL)
            if (is.null(u) || any(!is.finite(u)) || min(u)<=0 || u[j]>lo) {
                accepted <- FALSE
                break
            }
            y <- q(unname(u))
            radius <- .tg_radius(cols,y)
            if (is.null(radius) || !inherits(radius,"bigq") || !inherits(C,"bigq") ||
                !isTRUE(all((y*(radius+C))[-j]<K))) {
                accepted <- FALSE
                break
            }
            witness[,j] <- u
        }
        if (accepted) {
            floors[,b] <- pmax(L,apply(witness,1L,min))
            out[[b]] <- witness
        } else floors[,b] <- L
    }
    list(edges=edge,witness=out,lower=floors)
}

# On a fixed sum fill the smallest coordinates first, starting from L.
# A ratio of affine functions attains its extrema at segment endpoints.
.tg_location <- function(X,L) {
    q <- gmp::as.bigq
    n <- nrow(X)
    d <- ncol(X)
    s <- q(L)
    target <- q(n)/(d+1L)
    ans <- matrix("",d,2L,dimnames=list(colnames(X),c("lower","upper")))
    for (j in seq_len(d)) for (h in 1:2) {
        x <- q(X[,j])
        ind <- order(X[,j],decreasing=h==2L)
        mass <- sum(s)+cumsum((1L-s)[ind])
        total <- sum(x*s)+cumsum((x*(1L-s))[ind])
        keep <- mass>=target
        v <- total[keep]/mass[keep]
        if (sum(s)<target) {
            i <- which(keep)[1L]
            v <- c(v,(total[i]-(mass[i]-target)*x[ind[i]])/target)
        } else v <- c(v,sum(s*x)/sum(s))
        ans[j,h] <- as.character(if (h==1L) min(v) else max(v))
    }
    ans
}

tightenGeometryPN <- function(z,...,steps=32L,bands=3L) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(tightenGeometryPN)),...length(),1L,
          c(steps=missing(steps),bands=missing(bands)))
    .tree_guard(z)
    steps <- .fitpn_count(steps,"steps",256L)
    bands <- .fitpn_count(bands,"bands",16L)
    if (!steps || !bands) .bad("Use positive steps and bands.")
    X <- z$proof$data
    n <- nrow(X)
    d <- ncol(X)
    r <- .tree_regions(z,0)
    center <- .tg_center(r,d)
    L <- r$weights[,1L]
    proof <- .tg_frames(X,L,steps,bands)
    R <- apply(proof$lower,1L,min)
    if (any(R>1)) .bad("Empty normalized weight box.","internal_error")
    w <- cbind(lower=R,upper=rep(1,n))
    if (sum(r$families$retain)==1L && r$gaussian) w[,1L] <- 1
    mu <- .tg_location(X,w[,1L])
    b <- list(proof=list(data=X,weights=w))
    geo <- .tree_geometry(b)
    geo$mu <- mu
    q <- gmp::as.bigq
    geo$Omega_upper[] <- as.character(q(c(geo$Omega_upper))*q(center$exact))
    weights <- cbind(lower=w[,1L],upper=rep(center$upper,n))
    old <- r$geometry$mu
    span <- function(m) q(m[,2L])-q(m[,1L])
    before <- span(old)
    after <- span(mu)
    if (anyNA(before) || anyNA(after) || any(after<0L) || any(after>before) ||
        any(q(mu[,1L])<q(old[,1L])) || any(q(mu[,2L])>q(old[,2L])))
        .bad("Location enclosure regressed.","internal_error")
    # An unchanged point interval has no fractional reduction.
    ratio <- q(rep(1,d))
    active <- before>0L
    if (any(active)) ratio[active] <- after[active]/before[active]
    list(checksum=z$checksum,control=list(steps=steps,bands=bands),geometry=geo,
         weights=weights,normalized=w,center=center,proof=proof,
         diagnostics=list(verified_bands=sum(!vapply(proof$witness,is.null,logical(1L))),
                          lower_improved=sum(weights[,1L]>L),
                          upper_improved=sum(weights[,2L]<r$weights[,2L]),
                          mu_width_ratio=as.numeric(ratio)))
}
