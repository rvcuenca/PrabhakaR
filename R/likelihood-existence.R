# All decisions refer to the exact binary coordinates. The first square
# determinant is a shortcut. If zero, eliminate columns over Q in blocks,
# retaining a basis for the span of all rows seen so far.
.pn_affine_basis <- function(X) {
    n <- nrow(X)
    d <- ncol(X)
    if (n==1L) return(1L)
    if (d==1L) {
        j <- which(X[,1L]!=X[1L,1L])[1L]
        return(if (is.na(j)) 1L else c(1L,j))
    }
    if (n>d) {
        first <- seq_len(d+1L)
        if (flint::det(flint::fmpq(cbind(1L,X[first,,drop=FALSE])))!=0L)
            return(first)
    }
    basis <- 1L
    for (start in seq.int(2L,n,by=256L)) {
        rows <- c(basis,start:min(n,start+255L))
        V <- lapply(seq_len(d),function(j) {
            v <- flint::fmpq(X[rows,j])
            v-v[1L]
        })
        keep <- 1L
        for (j in seq_len(d)) {
            pivot <- V[[j]]
            i <- which(pivot!=0L)[1L]
            if (is.na(i)) next
            keep <- c(keep,i)
            if (length(keep)>d) return(rows[keep])
            if (j<d) for (h in (j+1L):d) {
                v <- V[[h]]
                if (v[i]!=0L) V[[h]] <- v-pivot*(v[i]/pivot[i])
            }
        }
        basis <- rows[keep]
    }
    basis
}

# Prove full affine independence of every d+1 rows within every cyclic
# block of d+2. A nonzero minor modulo the odd prime 65537 is nonzero
# over the dyadics. Failure of this sufficient test proves nothing.
# Products and differences of residues have magnitude at most 2^32.
.pn_flat_cyclic <- function(X) {
    n <- nrow(X)
    r <- ncol(X)+1L
    if (n<=r || as.double(n)*(n+r)*r>4e6) return(FALSE)
    prime <- 65537
    p <- flint::fmpz(65537L)
    Q <- flint::fmpq(X)
    num <- as.numeric(flint::Num(Q)%%p)
    den <- as.numeric(flint::Den(Q)%%p)
    inv <- 1
    for (i in seq_len(16L)) inv <- (((inv*inv)%%prime)*den)%%prime
    if (any((inv*den)%%prime!=1)) return(FALSE)
    A <- cbind(1,matrix((num*inv)%%prime,n))
    # Invertible column operations maintain the last r basis rows on
    # distinct coordinate axes. The new row must have all coordinates
    # nonzero to exchange with every member of this basis.
    for (i in seq_len(n+r)) {
        h <- (i-1L)%%n+1L
        j <- (i-1L)%%r+1L
        if (i>r && any(A[h,]==0)) return(FALSE)
        if (A[h,j]==0) {
            m <- which(A[h,j:r]!=0)[1L]
            if (is.na(m)) return(FALSE)
            m <- j+m-1L
            A[,c(j,m)] <- A[,c(m,j)]
        }
        A[,-j] <- (A[h,j]*A[,-j] - tcrossprod(A[,j],A[h,-j]))%%prime
    }
    TRUE
}

# Upper bounds on the number of observations in each k-flat. A block
# with affine rank r forces at least r-k points outside it when r>k.
# In a block of d+2, nonzero barycentric coordinates of the last point
# in the first simplex prove that every d+1 rows are independent.
.pn_flat_bounds <- function(X,upper) {
    d <- ncol(X)
    n <- nrow(X)
    k <- seq_len(d)-1L
    cap <- integer(d)
    for (start in seq.int(1L,n,by=d+2L)) {
        rows <- start:min(n,start+d+1L)
        m <- length(rows)
        if (m==d+2L) {
            A <- flint::fmpq(cbind(1L,X[rows[-m],,drop=FALSE]))
            if (flint::det(A)!=0L) {
                # Elementwise scaling of a square inverse, then exact
                # summation. Never call a rectangular matrix product.
                v <- flint::fmpq(c(1L,X[rows[m],]))
                generic <- all(flint::colSums(flint::solve(A)*v)!=0L)
                cap <- cap + k + if (generic) 1L else 2L
                next
            }
        }
        r <- length(.pn_affine_basis(X[rows,,drop=FALSE]))-1L
        cap <- cap + m - pmax(0L,r-k)
    }
    pmin(upper,cap)
}

# Group all nonzero residuals by their rays modulo the span of the
# current basis. The first nonzero pivot and the exact reduced ratios
# identify a one-dimensional subspace, including both signs.
.pn_flat_rays <- function(V,outside) {
    keys <- character(length(outside))
    left <- seq_along(outside)
    for (j in seq_along(V)) {
        pivot <- V[[j]]
        nz <- pivot[outside[left]]!=0L
        if (!any(nz)) next
        at <- left[nz]
        rows <- outside[at]
        denom <- pivot[rows]
        key <- as.character(j)
        if (j<length(V)) for (h in (j+1L):length(V))
            key <- paste(key,as.character(V[[h]][rows]/denom),sep=":")
        keys[at] <- key
        left <- left[!nz]
        if (!length(left)) break
    }
    if (length(left)) .bad("Unexpected zero residual.","INTERNAL_ERROR")
    match(keys,unique(keys))
}

# The caller supplies a nonempty finite numeric matrix and a positive
# exact rational a. NULL denotes the Gaussian case.
.pn_existence <- function(X,a=NULL,max_flats=10000L) {
    X <- unname(X)
    n <- nrow(X)
    d <- ncol(X)
    basis <- .pn_affine_basis(X)
    rank <- length(basis)-1L
    examined <- 0L
    work <- 0
    charge <- 0
    witness <- NULL
    result <- function(status,reason,complete=TRUE)
        list(status=status,reason=reason,affine_rank=rank,examined=examined,
             projected_coordinates=work,work_units=charge,complete=complete,witness=witness)
    if (rank<d) {
        witness <- list(dimension=rank,count=n,basis=basis,rows=seq_len(n),
                        comparison="rank_deficient")
        return(result("unbounded","rank_deficient"))
    }
    if (is.null(a)) return(result("attained","gaussian_full_rank"))

    # Compress repeated rows without ever formatting a floating-point
    # number as a key. Prioritize large masses for the bounded search.
    ord <- do.call(order,c(lapply(seq_len(d),function(j) X[,j]),list(method="radix")))
    change <- c(TRUE,rowSums(X[ord[-1L],,drop=FALSE]!=X[ord[-n],,drop=FALSE])>0L)
    freq <- tabulate(cumsum(change))
    perm <- order(freq,decreasing=TRUE,method="radix")
    first <- ord[change][perm]
    weight <- freq[perm]
    ids <- integer(n)
    ids[ord] <- match(cumsum(change),perm)
    record <- function(B,I,cmp) {
        rows <- which(ids %in% I)
        witness <<- list(dimension=length(B)-1L,count=length(rows),basis=first[B],
                         rows=rows,comparison=cmp)
    }
    # Multiplying the inequalities by the positive denominator avoids
    # all rounding, even for shapes arbitrarily close to a transition.
    nu <- 2L*a
    target <- n*(nu+(seq_len(d)-1L))
    lhs <- function(m) (nu+d)*m
    if (lhs(weight[1L])>=target[1L]) {
        excess <- lhs(weight[1L])>target[1L]
        record(1L,1L,if (excess) ">" else "=")
        if (excess) return(result("unbounded","strict_excess"))
    }

    upper <- n-d+(seq_len(d)-1L)
    remaining <- function(upper) {
        test <- if (is.null(witness)) lhs(upper)>=target else lhs(upper)>target
        which(test & seq_len(d)>1L)
    }
    need <- remaining(upper)
    if (length(need)) {
        # In a successful cyclic cover each observation occurs d+2
        # times. Otherwise use disjoint blocks with rational ranks.
        if (.pn_flat_cyclic(X))
            upper <- pmin(upper,(n*seq_len(d))%/%(d+2L))
        else upper <- .pn_flat_bounds(X,upper)
        need <- remaining(upper)
    }
    if (length(need)) {
        # In homogeneous coordinates, a prefix with k independent rows
        # spans a (k-1)-flat. Grouping quotient rays checks all of its
        # k-flat extensions at once. Every occupied flat has a greedy
        # basis with increasing indices among the distinct points.
        U <- X[first,,drop=FALSE]
        all_rows <- seq_along(first)
        visit <- function(B,inside,V) {
            k <- length(B)
            if (examined>=max_flats) return("flat_limit")
            cost <- as.double(length(first))*(d-k+1L)
            # Later eliminations can carry much longer rational numbers.
            if (charge+cost*k*k>1e7) return("work_limit")
            examined <<- examined+1L
            work <<- work+cost
            charge <<- charge+cost*k*k
            i <- B[k]
            if (k==1L) {
                V <- lapply(seq_len(d),function(j) {
                    v <- gmp::as.bigq(U[,j])
                    v-v[i]
                })
            } else {
                pivot <- which(vapply(V,function(v) v[i]!=0L,logical(1L)))[1L]
                p <- V[[pivot]]
                V <- lapply(V[-pivot],function(v) v-p*(v[i]/p[i]))
            }
            outside <- all_rows[-inside]
            groups <- .pn_flat_rays(V,outside)
            choices <- outside[!duplicated(groups)]
            if ((k+1L) %in% need) {
                mass <- sum(weight[inside])+as.vector(rowsum(weight[outside],groups,
                                                            reorder=FALSE))
                j <- which.max(mass)
                bound <- lhs(mass[j])
                if (bound>target[k+1L]) {
                    record(c(B,choices[j]),c(inside,outside[groups==j]),">")
                    return("strict_excess")
                }
                if (is.null(witness) && bound==target[k+1L])
                    record(c(B,choices[j]),c(inside,outside[groups==j]),"=")
            }
            if (k+1L<max(need)) for (j in which(choices>i)) {
                code <- visit(c(B,choices[j]),c(inside,outside[groups==j]),V)
                if (!is.null(code)) return(code)
            }
            NULL
        }
        for (i in all_rows) {
            code <- visit(i,i,NULL)
            if (identical(code,"strict_excess")) return(result("unbounded",code))
            if (!is.null(code)) return(result("undetermined",code,FALSE))
        }
    }
    if (!is.null(witness)) return(result("undetermined","critical_equality"))
    result("attained","strict_inequalities")
}
