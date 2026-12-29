# See inst/attainment.md. Adjacent fractions of order 1000 bracket
# zeros in m/n. Rows 1:8 use the symmetry comparison, rows 9:12 the
# general site comparison. Tests verify every endpoint sign over Q.
.pna_cuts <- rbind(
    c(374L,689L,393L,724L),c(71L,193L,323L,878L),c(185L,668L,167L,603L),
    c(76L,343L,191L,862L),c(45L,244L,154L,835L),c(131L,830L,134L,849L),
    c(75L,544L,79L,573L),c(23L,188L,121L,989L),
    c(584L,859L,395L,581L),c(287L,559L,440L,857L),
    c(395L,959L,194L,471L),c(289L,841L,100L,291L))

.pna_scatter <- function(Z) {
    Q <- gmp::as.bigq
    n <- length(Z[[1L]])
    D <- Q(1L)
    V <- lapply(Z,function(x) x-sum(x)/n)
    radii <- Q(rep.int(0L,n))
    norm <- vector("list",length(Z))
    for (j in seq_along(V)) {
        u <- V[[j]]
        v <- sum(u*u)/n
        if (v<=0L) .bad("Inconsistent affine rank.","INTERNAL_ERROR")
        D <- D*v
        norm[[j]] <- v
        radii <- radii + u*u/(2L*v)
        if (j<length(V)) for (k in (j+1L):length(V))
            V[[k]] <- V[[k]] - u*(sum(u*V[[k]])/(n*v))
    }
    list(det=D,radii=radii,V=V,norm=norm)
}

# Every tight subset is closed at A=1/2. Check all possible site
# subsets when the distinct support is small, including complements.
.pna_split <- function(U,m) {
    G <- length(m)
    D <- ncol(U)+1L
    n <- sum(m)
    if (G>10L) return(FALSE)
    for (mask in seq_len(2^G-2L)) {
        take <- as.logical(intToBits(mask)[seq_len(G)])
        z <- sum(m[take])*D
        if (z%%n!=0L) next
        r <- z%/%n
        if (length(.pn_affine_basis(U[take,,drop=FALSE]))==r &&
            length(.pn_affine_basis(U[!take,,drop=FALSE]))!=D-r) return(FALSE)
    }
    TRUE
}

# Given a critical site, a simultaneous critical r-flat would
# require exactly m + r*(n-m)/d rows.
.pna_points_only <- function(X,m) {
    d <- ncol(X)
    n <- nrow(X)
    r <- seq_len(d-1L)
    r <- r[(r*(n-m))%%d==0L]
    if (!length(r)) return(TRUE)
    cap <- if (.pn_flat_cyclic(X)) (n*seq_len(d))%/%(d+2L) else
        .pn_flat_bounds(X,n-d+seq_len(d)-1L)
    all(d*(cap[r+1L]-m)<r*(n-m))
}

# An upper bound for (Gamma(A+d/2)/Gamma(A))^2 by recurrence and
# log convexity. Shift the half-step eight times to tighten the bound.
.pna_K2 <- function(A,d) {
    v <- gmp::as.bigq(1L)
    for (i in seq_len(d%/%2L)) v <- v*(A+i-1L)^2L
    if (d%%2L==0L) return(v)
    x <- A+d%/%2L
    for (j in 0:7) v <- v*((x+j)/(x+j+gmp::as.bigq(1L)/2L))^2L
    v*(x+8L)
}

.pna_bits <- function(q) {
    sum(as.double(gmp::sizeinbase(gmp::numerator(q),b=2L)))+
        sum(as.double(gmp::sizeinbase(gmp::denominator(q),b=2L)))
}

# Simultaneous line product bound from sorted gaps at doubling offsets.
.pna_gap <- function(y,m,bound) {
    n <- length(y)
    h <- m
    lo <- gmp::as.bigq(1L)
    bits <- (n-m)*.pna_bits(bound)
    while (h<n) {
        v <- min(y[seq.int(h+1L,n)]-y[seq_len(n-h)])/2L
        power <- 2L*min(h,n-h)
        bits <- bits+power*.pna_bits(v)
        if (bits>2^21) return(FALSE)
        lo <- lo*v^power
        h <- 2L*h
    }
    lo>=bound^(n-m)
}

# Augment the original rows before taking each determinant, avoiding
# any subtraction in binary64. Windows use the given input order.
.pna_cycle <- function(X,j,I,Z) {
    d <- ncol(X)
    N <- length(I)
    Q <- gmp::as.bigq
    if (d==1L) {
        v <- Z[[1L]][I]-Z[[1L]][j]
        if (2*.pna_bits(v)>2^21) return(NULL)
        return(prod(v)^2L)
    }
    product <- Q(1L)
    bits <- 0
    for (h in seq_len(N)) {
        window <- I[1L+(h-2L+seq_len(d))%%N]
        det <- flint::det(flint::fmpq(cbind(1L,X[c(j,window),,drop=FALSE])))
        if (det==0L) return(Q(0L))
        v <- Q(as.character(flint::Num(det)))/Q(as.character(flint::Den(det)))
        bits <- bits+2*.pna_bits(v)
        if (bits>2^21) return(NULL)
        product <- product*v
    }
    product^2L
}

# Requires a computed critical guard and confirmation that every critical
# flat is a singleton. (The latter is implied by gcd(n-m,d)=1.)
# X numeric matrix, centers one row index per maximal distinct site, m
# largest count. At each center test coordinate and empirical mean directions.
.pna_projections <- function(x,sites,centers) {
  n <- length(sites); d <- length(x); k <- sum(sites!=sites[centers[1L]]); m <- n-k
  if(d*m>=k) return(NULL)
  results <- vector("list",length(centers))
  for (j in seq_along(centers)) {
    i <- centers[j]
    v <- lapply(x,function(y)y-y[i])
    outside <- Reduce("|",lapply(v,function(y)y!=0L))
    stopifnot(sum(outside)==k)
    v <- lapply(v,function(y)y[outside])
    for (h in seq_len(d+1L)) {
      proj <- if (h<=d) v[[h]] else Reduce("+",lapply(v,function(y)sum(y)*y))
      u <- min(proj)
      w <- max(proj)
      if (u*w>0L && 4L*k*u*w>d*m*(u+w)^2L) {
        results[[j]] <- list(row=i,projection=if(h<=d)h else "mean",
                             minimum=as.character(u),maximum=as.character(w))
        break
      }
    }
    if(is.null(results[[j]]))return(NULL)
  }
  results
}
