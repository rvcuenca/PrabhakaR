# Line comparison for schema 2. Trial coordinates are scaled to [0,1]
# by an exact translation and dilation. They describe raw, not mean-one,
# scatter. The proposal path is never a premise of the comparison.
.pms_line4_trial <- function(t,x,w,A,H,limit) {
    D <- 67108864L
    if (typeof(t)!="integer" || is.object(t) || isS4(t) ||
        !is.null(attributes(t)) || length(t)!=4L ||
        anyNA(t) || t[1L]<1L || t[1L]>3L || t[2L]<0L || t[2L]>D ||
        any(t[3:4]<1L | t[3:4]>8L*D) || (t[1L]==1L && t[4L]>=D)) return(NULL)
    q <- gmp::as.bigq
    n <- sum(w)
    N <- n-max(w)
    s <- A+q(1L)/2L
    h <- x[length(x)]-x[1L]
    u <- x[1L]+h*t[2L]/D
    v <- h*h*t[3L]/D
    z <- q(t[4L])/D
    T <- (x-u)^2L/(2L*v)
    family <- c("linked","Student","beta")[t[1L]]
    out <- list(family=family,mu=as.character(u),raw=as.character(v),z=as.character(z))
    if (t[1L]==1L) {
        # Cancel the identical gamma factors before exponentiation.
        U <- (1L-z)+z*s/(A*(1L+T))
        id <- rep(seq_along(w),w)
        F <- 1L/(1L+T[id])
        Z <- U[id]
        bits <- n*(.pna_bits(F)+N*.pna_bits(v)+.pna_bits(H))+2*N*.pna_bits(Z)
        if (bits<=limit) {
            ratio <- (prod(F)/(v^N*H))^n*prod(Z)^(2L*N)
            if (ratio>1L) return(c(out,list(method="rational")))
            return(NULL)
        }
    }
    # The transformed beta series has a nonnegative remainder. Its
    # truncation provides a one-sided lower comparison only.
    old <- options(flint.prec=128L)
    on.exit(options(old))
    b <- function(x) flint::arb(flint::fmpq(as.character(x)))
    lg <- flint::arb_hypgeom_lgamma
    for (bits in c(128L,256L,512L)) {
        if (bits>limit) break
        options(flint.prec=bits)
        a <- b(A)
        r <- b(s)
        k <- b(z)
        y <- b(T)
        trial <- -log(b(v))/2L-log(b(H))/(2L*N)
        if (t[1L]==1L) {
            L <- log(b(U))-r*log(1L+y)
        } else if (t[1L]==2L) {
            L <- lg(r+k)-lg(a+k)+lg(a)-lg(r)-(r+k)*log(1L+y)
        } else {
            J <- flint::arb(seq_len(512L))
            ratios <- ((k+(J-1L))/(r+k+(J-1L)))/J
            L <- lg(a+k)-lg(r+k)-y
            for (j in seq_along(w))
                L[j] <- L[j]+log(1L+sum(cumprod(ratios*y[j])))
        }
        margin <- n*trial+sum(b(w)*L)
        if (!isTRUE(is.finite(margin))) next
        I <- pcm_interval(margin)
        if (isTRUE(I$lo>0L))
            return(c(out,list(method="arb",precision=bits)))
        if (isTRUE(I$hi<0L)) return(NULL)
    }
    NULL
}

.pms_line4 <- function(S,M,ctl,replay=FALSE,trial=NULL,search=TRUE) {
    q <- gmp::as.bigq
    x <- q(S$x[,1L])
    w <- S$primitive
    n <- sum(w)
    m <- max(w)
    N <- n-m
    A <- q(m)/(2L*N)
    V <- M$det
    centers <- which(w==m)
    sign <- 0L
    gaussian <- FALSE
    P <- list(trial=integer())
    done <- function(stops=character()) list(gaussian=gaussian,
        strict=sign==1L || !is.null(P$witness),exclude_gaussian=sign== -1L,
        proof=P,stops=stops)
    if (length(centers)>ctl$max_centers || N*length(centers)>ctl$max_windows)
        return(done("line4_centers"))
    limit <- ctl$max_bits
    # Conservative bound for the center products and rational Gaussian
    # powers. Existing input conversion and empirical moments are separate.
    width <- max(gmp::sizeinbase(gmp::numerator(x),b=2L))+
             max(gmp::sizeinbase(gmp::denominator(x),b=2L))
    if (n*(16*(width+4)+.pna_bits(V)+1024)>limit)
        return(done("line4_bits"))
    H <- q(0L)
    for (j in centers) {
        ix <- rep(seq_along(w)[-j],w[-j])
        H <- max(H,q(2L)^N/prod(x[ix]-x[j])^2L)
    }
    P$height <- as.character(H)
    E <- q("6613313319248080001/2432902008176640000")
    U <- E+q(1L)/q("48658040163532800000")
    y <- A+8L
    r <- .pna_K2(A,1L)/y
    low <- r*(y-q(1L)/4L)
    high <- low+r/(16L*y)
    if (H*(V*U*high)^N<1L) sign <- 1L else if (H*(V*E*low)^N>1L) sign <- -1L
    P$sign <- sign
    if (m==N && sign==1L) {
        D0 <- H*(2L*V)^N
        h <- min(w)
        if (8*.pna_bits(D0)+1024*h<=limit) {
            gaussian <- (D0*(q(3L)/2L)^h)^2L<E^h &&
                (D0*(q(5L)/8L)^h)^8L*U^(3L*h)<1L
            if (gaussian) P$half <- list(D0=as.character(D0),least=h)
        } else return(done("line4_bits"))
    }
    if (search && sign!=1L) {
        if (!ctl$max_refine || length(w)>64L) return(done("line4_search_limit"))
        if (!replay) {
            X <- as.numeric((x-x[1L])/(x[length(x)]-x[1L]))
            trial <- pms_line_trials(X,w,min(160L,ctl$max_refine),min(8L,ctl$max_centers))
        }
        win <- .pms_line4_trial(trial,x,w,A,H,limit)
        if (is.null(win)) return(done("line4_no_witness"))
        P$trial <- trial
        P$witness <- win
    }
    done()
}
