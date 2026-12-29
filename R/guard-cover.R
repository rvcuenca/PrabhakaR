# For every cyclic block of d+1 rows, prove independence after replacing
# any member by any outside row. See inst/attainment.md for the anchored
# basis argument and the strict exclusion of higher-dimensional ties.
.pn_point_cover <- function(X) {
    n <- nrow(X)
    D <- ncol(X)+1L
    if (n<2L*D-1L) return(FALSE)
    Q <- flint::fmpq(X)
    .pn_cover_mod(Q,n,D,67108859) || .pn_cover_mod(Q,n,D,67108837)
}

.pn_cover_mod <- function(Q,n,D,prime) {
    # Both primes are below 2^26. Products of residues and differences of
    # two such products have magnitude < 2^52. Avoid BLAS operations.
    p <- flint::fmpz(prime)
    a <- as.numeric(flint::Num(Q)%%p)
    b <- as.numeric(flint::Den(Q)%%p)
    inv <- 1
    e <- prime-2
    pow <- b
    while (e>0) {
        if (e%%2==1) inv <- (inv*pow)%%prime
        pow <- (pow*pow)%%prime
        e <- e%/%2
    }
    if (any((b*inv)%%prime!=1)) return(FALSE)
    A <- cbind(1,matrix((a*inv)%%prime,n))
    # Map the latest D basis rows onto distinct axes by invertible column
    # operations. Only those rows may have zeros. Each nonzero coordinate
    # of another row certifies the corresponding basis exchange.
    for (i in seq_len(n+D-1L)) {
        h <- (i-1L)%%n+1L
        j <- (i-1L)%%D+1L
        if (A[h,j]==0) {
            if (i>D) return(FALSE)
            m <- which(A[h,j:D]!=0)[1L]
            if (is.na(m)) return(FALSE)
            m <- j+m-1L
            A[,c(j,m)] <- A[,c(m,j)]
        }
        A[,-j] <- (A[h,j]*A[,-j]-A[,j]*rep(A[h,-j],each=n))%%prime
        if (i>=D && sum(A==0)!=D*(D-1L)) return(FALSE)
    }
    TRUE
}
