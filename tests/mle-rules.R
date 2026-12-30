library(PrabhakaR)
local({
    ns <- asNamespace("PrabhakaR")
    q <- gmp::as.bigq
    rules <- get(".pms_rules",ns)
    ctl <- list(max_prefix=305L,max_direction=32L,max_bits=2097152L)

    # Reconstruct the AS 10 block polynomial from independent values at
    # consecutive integers. Its degree is <= 7L-1 by clearing denominators.
    interpolate <- function(y) {
        n <- length(y)
        a <- q(integer(n))
        for (i in seq_len(n)) {
            a[i] <- y[1L]
            if (i<n) y <- y[-1L]-y[-length(y)]
        }
        ans <- a[n]
        for (i in (n-1L):1L) {
            piece <- ans/i
            ans <- c(q(0L),piece)-(i-1L)*c(piece,0L)
            ans[1L] <- ans[1L]+a[i]
        }
        ans
    }
    block <- function(d,j,A,c0,z,L) {
        p <- q(d)/2L
        stopifnot(2L*A>1L,-A<z,z<c0,c0<=p,A+z>(A+c0)/(2L*A))
        lambda <- j/(2L*(A+p))
        x <- A+seq.int(0L,7L*L-1L)
        G <- q(0L)
        D <- q(1L)
        for (k in seq.int(0L,L-1L)) {
            u <- x+k
            Y <- function(v) (u+2L*v-p)/(u+v)^2L
            H <- function(v) 1L/((u+v)*(u+v+1L))
            G <- G-1L/u+lambda*Y(z)+(1L-lambda)*Y(c0)+
                q(j)/2L*H(z)+q(d-j)/2L*H(c0)
            D <- D*u*(u+z)^2L*(u+z+1L)*(u+c0)^2L*(u+c0+1L)
        }
        a <- interpolate(G*D)
        degree <- 7L*L-3L
        stopifnot(all(a[seq_len(degree+1L)]>0L),
                  all(a[-seq_len(degree+1L)]==0L))
        F <- list(known=j,possible=j)
        probe <- get(".pms_uniform",ns)
        stopifnot(!is.null(probe(d,A,F)),is.null(probe(d,A-q(1L)/1000L,F)))
    }
    block(2L,1L,q(25L)/8L,q(21L)/40L,-q(93L)/64L,15L)
    for (d in 3:8) for (j in seq_len(d-1L))
        block(d,j,if (j==1L) q(7L*d)/4L else q(3L*d)/2L,
              q(j)/2L,-q(d)/j,1L)

    # Independent exponential bracket for the even-dimensional ratio.
    e <- sum(1L/q(gmp::factorialZ(0:20)))
    stopifnot(e==q("6613313319248080001/2432902008176640000"),
              e+1L/(20L*q(gmp::factorialZ(20L)))==
                  q("10174328183458584617/3742926166425600000"))
    simplex <- function(f,limits=ctl) {
        d <- length(f)-1L
        X <- rbind(0,diag(d))
        A <- q(sum(f))/(2L*min(f))-q(d)/2L
        Q <- (q(sum(f))/f-1L)/2L
        rules(X,f,A,Q,list(),FALSE,limits)
    }
    stopifnot(simplex(c(1L,2L,2L))$strict,
              simplex(c(10L,15L,16L))$gaussian,
              simplex(c(136L,200L,223L))$gaussian,
              !simplex(c(9L,14L,14L))$gaussian,
              !simplex(c(4L,14L,14L))$nonattained,
              simplex(c(4L,14L,15L))$nonattained,
              simplex(c(2L,3L,12L))$nonattained)
    check.tetra <- function() {
        save <- options(flint.prec=32L)
        on.exit(options(save))
        a <- simplex(c(1L,2L,2L,2L))
        stopifnot(getOption("flint.prec")==32L,a$strict,a$student_escape,
                  a$exclude_student,!a$gaussian,a$proof$simplex_ratio$sign==1L)
        # e<11/4 and pi<22/7, with K_A^2=225*pi/64.
        L <- (q(7L)/2L)^7L/((q(11L)/4L)^3L*225L/64L*22L/7L*2L*(q(7L)/3L)^3L)
        stopifnot(L==q("403368/366025"),L>1L)
        limits <- ctl
        limits$max_bits <- 0L
        b <- simplex(c(1L,2L,2L,2L),limits)
        stopifnot(b$student_escape,!b$strict,b$exclude_student,
                  "simplex_bit_limit" %in% b$stops)
    }
    check.tetra()
    weak <- simplex(c(2L,3L,3L,3L))
    lose <- simplex(c(1L,1L,2L,2L))
    gain <- simplex(c(1L,1L,1L,3L))
    stopifnot(weak$proof$simplex_ratio$sign==1L,!weak$student_escape,
              !weak$strict,weak$exclude_student,lose$exclude_gaussian,
              !lose$nonattained,!lose$student_escape,
              gain$proof$faces$SC5_subfaces,gain$student_escape)
    # Verify each grouped numerator at ten points using the original
    # AS functional with all three H_c contributions kept separate.
    verify.group <- function(m,coef) {
        f <- q(m)/sum(m)
        s <- q(sum(m))/(2L*min(m))
        A <- s-1L
        z <- q(c(-8L,-3L,7L))/8L
        g <- 1L-1L/(2L*A)
        R <- (f*s-q(1L)/2L)/g
        a <- g*(A+z)/(A+z-(A+z[3L])/(2L*A))
        for (t in 0:9) {
            x <- A+t
            H <- 1L/((x+z)*(x+z+1L))
            G <- sum(f*(x+2L*z-1L)/(x+z)^2L+(s*f-a*R)*H+
                     (a-1L)*R*H[3L])-1L/x
            D <- x*prod((x+z)^2L*(x+z+1L))
            stopifnot(sum(q(coef)*q(t)^(0:9))==D*G)
        }
    }
    for (f in list(c(2L,3L,11L),c(3L,4L,15L),c(3L,4L,16L),c(3L,4L,17L),
                   c(3L,5L,16L),c(4L,5L,20L),c(4L,5L,21L))) {
        a <- simplex(rev(f))
        stopifnot(a$nonattained,a$student_escape,!a$strict,
                  length(a$proof$grouped_tilt$numerator)==10L,
                  all(q(a$proof$grouped_tilt$numerator)>=0L),
                  !is.null(a$proof$rank_tilt)==(f[3L] %in% c(17L,21L)))
        verify.group(f,a$proof$grouped_tilt$numerator)
    }

    # Compute radii independently of the new interface on expanded rows.
    trial <- function(X,m,A,indices,limits=ctl,complete=TRUE) {
        X <- as.matrix(X)
        id <- rep(seq_along(m),m)
        Z <- lapply(seq_len(ncol(X)),function(j) q(X[id,j]))
        Q <- get(".pna_scatter",ns)(Z)$radii[!duplicated(id)]
        rules(X,m,q(A),Q,indices,complete,limits)
    }
    f <- c(8L,71L,15L,8L)
    x <- rbind(c(-1,0),c(0,0),c(0,1),c(1,0))
    z <- trial(x,f,"12/5",list(c(1L,2L,4L)))
    stopifnot(z$nonattained,z$student_escape,z$proof$rank_tilt$r0=="224/95",
              z$proof$rank_tilt$alpha=="627/452",!z$strict)
    small <- ctl
    small$max_bits <- 0L
    weak <- trial(x,f,"12/5",list(c(1L,2L,4L)),small)
    stopifnot(!weak$nonattained,weak$student_escape,
              "tilt_bit_limit" %in% weak$stops)
    f <- c(16L,15L,20L,15L,16L)
    x <- cbind(c(-9,-8,0,8,9),c(0,0,1,0,0))
    ext <- function(x) trial(x,f,"21/20",list(c(1L,2L,4L,5L)))
    z <- ext(x)
    stopifnot(z$gaussian,z$strict,z$proof$virtual_shell$method=="radii")
    x[c(2L,4L),1L] <- c(-1,1)
    stopifnot(!ext(x)$gaussian)
    # A line and a disjoint square span dimension four. The square
    # has leverage 3/352 throughout and is the unique highest block.
    x <- rbind(c(-1,0,0,0),c(0,-1,0,1),c(0,0,-1,1),
               c(0,0,1,1),c(0,1,0,1),c(1,0,0,0))
    z <- trial(x,c(180L,rep.int(88L,4L),181L),"731/704",list(c(1L,6L)))
    stopifnot(z$gaussian,z$strict,z$proof$virtual_shell$frequency=="731/2139")

    # Unique 250-row plane. Loss of flat coverage or one required order
    # cancels this boundary proof, preserving the guard-level exclusion.
    t <- seq_len(53L)
    x <- cbind(t,t^2,t^3)
    f <- c(144L,53L,53L,rep.int(1L,50L))
    plane <- function(...) trial(x,f,"3/2",list(1:3),...)
    z <- plane()
    stopifnot(z$cutoff,z$student_escape,z$proof$faces$prefix[[1L]]$order==4L)
    w <- q(f[1:3])/300L
    v <- q(c("53/120","591/265","591/265"))
    stopifnot(2L+sum(w*v^2L)-q(15L)/4L==q("257/2544"),
              10L+sum(w*v^3L)-q(105L)/8L==q("67604473/80899200"),
              60L-q(945L)/16L==q("15/16"))
    small <- ctl
    small$max_prefix <- 3L
    short <- plane(small)
    partial <- plane(complete=FALSE)
    stopifnot(!short$cutoff,!short$student_escape,short$exclude_at_guard,
              "prefix_order_limit" %in% short$stops,
              !partial$student_escape,!partial$cutoff,partial$exclude_at_guard)
    small$max_bits <- 100L
    stopifnot("prefix_bit_limit" %in% plane(small)$stops)

    # First nonzero moment at order three. The 16-row design instead
    # needs the finite beta direction despite a strictly negative d_2.
    f <- c(1L,15L,4L,15L,1L)
    z <- trial(c(-3,-1,0,1,3),f,"5/14",list(2L,4L))
    stopifnot(z$exclude_gaussian,z$proof$direction$method=="first_positive",
              z$proof$direction$order==3L)
    x <- c(-50:-43,58:64,189)
    finite <- function(limits) trial(x,rep.int(1L,16L),"1/30",as.list(1:16),limits)
    z <- finite(ctl)
    stopifnot(z$exclude_gaussian,z$proof$direction$b=="8",
              z$proof$direction$order==32L,
              q(z$proof$direction$scaled_lower)>q(1L)/1000L)
    r <- (q(x)-sum(q(x))/16L)^2L
    r <- 8L*r/sum(r)
    P <- q(1L)/2L
    b <- q(8L)
    T <- P+b
    B <- q(0L)
    for (j in 2:33) {
        P <- P*(q(j)-q(1L)/2L)
        T <- T*(q(j)+b-q(1L)/2L)
        delta <- sum(r^j)/16L-P
        if (j==2L) stopifnot(delta<0L)
        if (j<=32L) B <- B+delta/(j*T)
    }
    L <- B-P/T*(1L+q(17L)/66L)/b
    stopifnot(delta<=0L,max(r)<=q(67L)/2L,
              L*17L*19L/4L==q(z$proof$direction$scaled_lower))
    small <- ctl
    small$max_direction <- 2L
    stopifnot(!finite(small)$exclude_gaussian)
    small$max_direction <- 0L
    stopifnot(!finite(small)$exclude_gaussian,finite(small)$student_escape)

    # Public reconstruction from rows. Include an exact affine change,
    # uniform replication, permutation and independent attacks on proof data.
    rows <- function(X,f) unname(X[rep(seq_along(f),f),,drop=FALSE])
    public <- function(X) {
        fit <- mleSetPN(X)
        stopifnot(verifyMLESetPN(X,fit))
        fit
    }
    x <- rows(rbind(0,diag(3)),c(1,2,2,2))
    w <- public(x)
    stopifnot(w$escape=="strict",w$mle_set=="unresolved",
              w$student_escape=="proved","Student" %in% w$excluded_families)
    w$proof$rules$simplex_ratio$sign <- -1L
    stopifnot(!verifyMLESetPN(x,w))
    x <- rows(rbind(c(-1,0),c(0,0),c(0,1),c(1,0)),c(8,71,15,8))
    w <- public(x)
    stopifnot(w$guard=="12/5",w$attainment=="nonattained",
              w$escape=="tie",w$mle_set=="empty",w$student_escape=="proved")
    w$proof$rules$rank_tilt$numerator[1L] <- "1"
    stopifnot(!verifyMLESetPN(x,w))
    x <- rows(rbind(0,diag(2)),c(4,6,22))
    w <- public(x[nrow(x):1L,])
    stopifnot(w$attainment=="nonattained",!is.null(w$proof$rules$grouped_tilt))
    x <- rows(cbind(c(-9,-8,0,8,9),c(0,0,1,0,0)),c(16,15,20,15,16))
    w <- public(cbind(9+x[,1L]+2*x[,2L],1+x[,1L]+3*x[,2L]))
    stopifnot(w$guard=="21/20",w$escape=="strict",w$mle_set=="exact",
              w$maximizers[[1L]]$family=="Gaussian")
    cat("Verified all 28 AS thresholds, simplex, prefix, tilt and direction rules.\n")
})
