# Upper bounds on logarithms of positive rationals. Reduce z=2^h*m
# to 1/2 < m <= 1. For m <= 1 the omitted atanh terms are nonpositive.
# log(2) needs an upper remainder only when its coefficient is positive.
.pms_radial_log <- function(z,N) {
    q <- gmp::as.bigq
    b <- function(x) as.integer(gmp::sizeinbase(x,b=2L))
    h <- b(gmp::numerator(z))-b(gmp::denominator(z))
    h <- h+as.integer(z>q(2L)^h)
    m <- z/(q(2L)^h)
    t <- c((m-1L)/(m+1L),q(1L)/3L)
    y <- t*t
    P <- q(0L)
    for (j in rev(seq_len(N))) P <- q(1L)/(2L*j-1L)+y*P
    L <- 2L*t*P
    lo <- L[length(L)]
    hi <- lo+2L/(q(3L)^(2L*N+1L)*(2L*N+1L)*(1L-q(1L)/9L))
    L[seq_along(z)]+h*lo+pmax(h,0L)*(hi-lo)
}

# Global Gaussian comparison. Q contains one exact empirical half squared
# radius per site. Only a verified strict sign authorizes the singleton.
.pms_radial <- function(Q,A,p,ctl) {
    q <- gmp::as.bigq
    if (p<1L || 2L*A<1L) return(NULL)
    s <- A+p
    rho <- A-q(1L)/2L
    if (max(Q)>rho+p) return(NULL)
    if (all(Q==p)) return(list(method="constant_radius"))
    ell <- 1L-rho/(s-q(1L)/2L-min(Q))
    if (ell<=0L || ell>=1L) return(NULL)
    b <- if (p>=2L) p else p+1L
    k0 <- 1L-2L*(p-1L)/(2L*b+s)
    K <- if (2L*ell>1L) q(1L) else unique(c(max(k0,2L*ell),q(1L)))
    limited <- unseparated <- FALSE
    for (i in seq_along(K)) {
        k <- K[i]
        z <- max(A,q(1L))*ell/(k*p)
        if (2L*ell<=1L) {
            z <- c(z,1L-ell,1L-ell/k)
            w <- c(q(1L),k/(2L*ell),k/ell-1L)
            offset <- k*s
        } else {
            w <- q(1L)
            offset <- s+(ell-6L)/4L
        }
        # Charge rational logarithm evaluation, including range reduction,
        # individual powers, odd denominators and the final weighted sum.
        B <- .pna_bits(c(z,w,offset))+64
        for (N in c(4L,12L,36L)) {
            bits <- 16*(N+2)*B
            if (bits>ctl$max_bits) {
                limited <- TRUE
                break
            }
            left <- offset+sum(w*.pms_radial_log(z,N))
            if (left<0L)
                return(list(method="radial_split",ell=as.character(ell),
                            kappa=as.character(k),order=N,bits=as.integer(bits)))
            # Each scaled logarithm has error at most
            # (1+|h|)*2*3^(-2N-1)/((2N+1)*(1-1/9)), and |h| <= B.
            if (left*(q(3L)^(2L*N+1L))*(2L*N+1L)>=3L*(B+1L)*sum(w))
                break
            if (N==36L) unseparated <- TRUE
        }
    }
    if (limited) return(list(stop="radial_bit_limit"))
    if (unseparated) list(stop="radial_unseparated") else NULL
}
