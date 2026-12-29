library(PrabhakaR)
local({
    Q <- gmp::as.bigq
    pairs <- cbind(c(1:8,1:4),get(".pna_cuts",asNamespace("PrabhakaR")))
    # 2 sum(z^k/k), k odd up to 23. Absolute remainder at z<=1/3
    # is <= 2*(1/3)^25/[25*(1-1/9)] < 10^-12.
    stopifnot(2*(Q(1)/3)^25L/(25*(1-Q(1)/9)) < Q(1)/Q(10)^12L)
    log12 <- function(x) {
        z <- (x-1)/(x+1)
        s <- Q(0)
        for (k in seq.int(1L,23L,2L)) s <- s+z^k/k
        2*s
    }
    log2q <- log12(Q(2))
    logq <- function(x) {
        stopifnot(x>=Q(1)/2,x<16)
        k <- 0L
        while (x<1) {x <- 2*x; k <- k-1L}
        while (x>=2) {x <- x/2; k <- k+1L}
        log12(x) + k*log2q
    }
    # Each log error < 4*10^-12. Shift by 8. Stirling with constant
    # omitted, using its alternating remainder <= 1/(1680*y^7).
    # Each log Gamma error < (16+8)*4*10^-12+1/(1680*8^7) < 4*10^-10.
    stopifnot(96/Q(10)^12L+1/(1680*Q(8)^7L)<4/Q(10)^10L)
    lng <- function(x) {
        y <- x+8
        a <- (y-Q(1)/2)*logq(y)-y+1/(12*y)-1/(360*y^3L)+1/(1260*y^5L)
        for(j in 0:7) a <- a-logq(x+j)
        a
    }
    # Delta = log R_circ + b/2 log((A+p)/A), absolute error < 10^-9.
    delta <- function(d,m,n,b) {
        p <- Q(d)/2
        A <- p*m/(n-m)
        stopifnot(A>=Q(1+b)/2)
        s <- A+p
        p*logq(s)-p+lng(A)-lng(s)+b*(logq(s)-logq(A))/2
    }
    for (i in seq_len(nrow(pairs))) {
        z <- pairs[i,]
        b <- as.integer(i>8)
        # Adjacent Farey fractions of order 1000.
        stopifnot(z[4]*z[3]-z[2]*z[5]==1,z[3]+z[5]>1000,
                  delta(z[1],z[2],z[3],b)>1/Q(10)^7L,
                  delta(z[1],z[4],z[5],b)< -1/Q(10)^7L)
    }
    cat("All 12 critical-site threshold pairs verified with rational arithmetic.\n")
})
