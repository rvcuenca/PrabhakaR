# Check regenerated evidence only. No proposal, bisection or subdivision
# code enters this row-by-row verification of the native cell certificate.
.pms_transfer_check <- function(z) {
    L <- z$proof$line
    proof <- L$proof
    A <- proof$cells
    if (is.null(A)) return(invisible(TRUE))
    Q <- gmp::as.bigq
    s0 <- z$sites
    X <- Q(rep(s0$x[,1L],s0$primitive))
    n <- length(X)
    m <- max(s0$primitive)
    N <- n-m
    p <- Q("1/2")
    a <- Q(m)/(2L*N)
    s <- a+p
    h <- A$h
    T <- A$Q
    J <- A$J
    C2 <- Q(A$C2)
    stopifnot(ncol(s0$x)==1L, a==Q(z$guard), L$transfer, L$exact,
              L$student$status=="exact", h>=m, h<n, T>0L,
              J>=2L, J<=z$control$max_moments,
              C2*a*(a+1L)^2L==(s+1L)*s^2L,
              length(A$partition)>0L, length(A$partition)<=A$visits,
              A$visits<=min(4096L,z$control$max_pairs))
    v <- Q(proof$trial$Omega)
    u <- Q(proof$trial$mu)
    stopifnot(v>0L)
    lower <- v^(-N)/prod(1L+(X-u)^2L/(2L*a*v))
    stopifnot(lower==Q(A$lower),lower>=a^N*Q(proof$escape))
    # The logarithmic slope equals sum(1/(1+r_i y))-m.
    edge <- min(X)
    for (cell in A$partition) {
        b <- Q(cell)
        lo <- b[3L]
        hi <- b[4L]
        stopifnot(length(b)==4L,b[1L]==edge,b[2L]>edge,hi>0L,lo>=0L,lo<=hi)
        edge <- b[2L]
        D <- X-edge
        D[X<b[1L]] <- b[1L]-X[X<b[1L]]
        D[D<0L] <- Q(0L)
        r <- D^2L/(2L*s)
        stopifnot(sum(1L/(1L+r*lo))>=m,
                  sum(1L/(1L+r*hi))<=m || sum(s*r*hi>=T)>=n-h,
                  (C2*hi)^N < lower*prod(1L+r*lo))
    }
    stopifnot(edge==max(X))
    # Check the lower moments directly as rising factorials.
    value <- 1L/s+p/(s*(s+1L))
    sj <- s
    pj <- p
    for (j in 2:J) {
        sj <- sj*(s+j-1L)
        pj <- pj*(p+j-1L)
        base <- 1L-Q(j)*(2L*s+j-1L)/(8L*T)
        bound <- Q(n-h)/n*sj*base^4L
        stopifnot(base>0L,bound>=pj,j>2L || bound>pj)
        value <- value+bound/(sj*(s+j))
    }
    stopifnot(value>1L/a,value-1L/a==Q(A$excess))
    invisible(TRUE)
}
