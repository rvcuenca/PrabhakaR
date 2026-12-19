# The geometry of completeJointPN is computed over the exact dyadic data.
# Pack D/g copies of each label in n/g independent bins, g = gcd(n,D).
# No subset search over observations or sorting of rounded coordinates.
.c33_pack <- function(X) {
    n <- nrow(X)
    d <- ncol(X)
    D <- d+1L
    g <- max(which(n %% seq_len(D)==0L & D %% seq_len(D)==0L))
    r <- D %/% g
    m <- n %/% g
    axes <- seq_len(D)
    bins <- seq_len(m)
    # Sorting identical observations together deals their copies to
    # distinct bins whenever the one-point count constraint permits.
    ord <- do.call(order,c(lapply(seq_len(d),function(j) X[,j]),list(method="radix")))
    if (n < D)
        return(list(rows=seq_len(n),basis=.pn_affine_basis(X)))
    change <- c(TRUE,rowSums(X[ord[-1L],,drop=FALSE]!=X[ord[-n],,drop=FALSE])>0L)
    group <- cumsum(change)
    counts <- tabulate(group)
    if (max(counts)*D > n) {
        rows <- ord[group==which.max(counts)]
        return(list(rows=rows,basis=rows[1L]))
    }

    Z <- rbind(t(X),1)
    assignment <- matrix(rep(ord,each=r),D,m,byrow=TRUE)
    square <- function(j) {
        ids <- assignment[,j]
        Y <- diag(D)
        filled <- ids!=0L
        Y[,filled] <- Z[,ids[filled],drop=FALSE]
        flint::fmpq(Y)
    }
    # Every bin is temporarily completed to a basis by e_j in empty
    # slot j. The support is computed by exact dot products.
    unit <- flint::fmpq(diag(D))
    col <- function(i) flint::fmpq(Z[,i])
    invT <- function(A) flint::t(flint::solve(A))
    support <- function(T,v) flint::colSums(T*v)!=0L
    unused <- integer(n*r)
    left <- 0L
    for (j in bins) {
        if (flint::det(square(j))!=0L) next
        A <- unit
        fill <- integer(D)
        for (i in assignment[,j]) {
            v <- col(i)
            k <- which(fill==0L & support(invT(A),v))[1L]
            if (is.na(k)) {
                left <- left+1L
                unused[left] <- i
            } else {
                fill[k] <- i
                A[,k] <- v
            }
        }
        assignment[,j] <- fill
    }

    if (left > 0L) {
        # Use a shortest augmenting path in the exchange graph. A
        # dependent reached label has no new outgoing edge. At most D
        # independent labels therefore need to be expanded per search.
        cache <- vector("list",m)
        coords <- function(j,v) {
            if (is.null(cache[[j]])) cache[[j]] <<- invT(square(j))
            support(cache[[j]],v)
        }
        for (root in unused[seq_len(left)]) {
            vacant <- which(colSums(assignment==0L)>0L)
            stopifnot(length(vacant)>0L)
            seen <- rep.int(FALSE,n)
            pred <- via <- slot <- integer(n)
            seen[root] <- TRUE
            queue <- root
            pos <- 1L
            span <- unit
            free <- rep.int(TRUE,D)
            terminal <- 0L
            while (pos<=length(queue) && terminal==0L) {
                i <- queue[pos]
                pos <- pos+1L
                v <- col(i)
                k <- which(free & support(invT(span),v))[1L]
                if (is.na(k)) next
                span[,k] <- v
                free[k] <- FALSE
                for (j in c(vacant,bins[-vacant])) {
                    B <- assignment[,j]
                    if (any(B==i)) next
                    take <- which(coords(j,v))
                    to <- B[take]
                    if (any(to==0L)) {
                        terminal <- i
                        endbin <- j
                        endslot <- take[which(to==0L)[1L]]
                        break
                    }
                    fresh <- !seen[to]
                    if (!any(fresh)) next
                    nextids <- to[fresh]
                    pred[nextids] <- i
                    via[nextids] <- j
                    slot[nextids] <- take[fresh]
                    seen[nextids] <- TRUE
                    queue <- c(queue,nextids)
                }
                if (!any(free)) stopifnot(terminal!=0L)
            }
            if (terminal==0L) {
                # In each bin the reached labels form a basis of the
                # reached span. The unmatched root is one extra copy.
                rows <- which(seen)
                basis <- rows[.pn_affine_basis(X[rows,,drop=FALSE])]
                stopifnot(length(basis)==sum(!free), D*length(rows)>n*length(basis))
                return(list(rows=rows,basis=basis))
            }
            assignment[endslot,endbin] <- terminal
            cache[endbin] <- list(NULL)
            i <- terminal
            while (i!=root) {
                j <- via[i]
                stopifnot(assignment[slot[i],j]==i)
                assignment[slot[i],j] <- pred[i]
                cache[j] <- list(NULL)
                i <- pred[i]
            }
        }
        # An independent check of every completed basis after exchanges.
        for (j in bins) stopifnot(flint::det(square(j))!=0L)
    }
    stopifnot(all(assignment>0L),all(tabulate(assignment,n)==r))
    list(rows=NULL,basis=assignment[,1L])
}

.c33_geometry <- function(X) {
    X <- unname(X)
    n <- nrow(X)
    d <- ncol(X)
    stopifnot(n>=1L,n<=1000L,d>=1L,d<=8L,all(is.finite(X)))
    D <- d + 1L
    axes <- seq_len(D)
    packing <- .c33_pack(X)
    if (!is.null(packing$rows)) {
        rows <- sort.int(as.integer(packing$rows))
        B <- as.integer(packing$basis)
        stopifnot(D * length(rows) > n * length(B))
        witness <- list(rows = rows, rank = length(B), basis = B)
        return(list(status = "unbounded", rows = rows, rank = length(B),
                    basis = B, witness = witness))
    }
    # Clear one power-of-two denominator per augmented coordinate.
    # Exact integer adjugates keep denominators out of all long row sums.
    Y <- flint::fmpq(cbind(X,1))
    den <- lapply(axes,function(j) max(flint::Den(Y[,j])))
    scale <- Reduce(`*`,den)
    Z <- lapply(axes,function(j) {
        y <- Y[,j]
        flint::Num(y)*(den[[j]] %/% flint::Den(y))
    })
    # A small square inverse multiplied by its determinant is integral.
    # Check that fact before conversion and use explicit dot products.
    adj <- function(A,detA) {
        H <- flint::solve(A)*detA
        stopifnot(all(flint::Den(H)==1L))
        flint::Num(H)
    }
    dot <- function(H,j) Reduce(`+`,lapply(axes,function(k) H[j,k]*Z[[k]]))
    basis <- packing$basis
    B <- do.call(c,lapply(Z,function(v) v[basis]))
    dim(B) <- c(D,D)
    B <- flint::t(B)
    detB <- flint::det(B)
    stopifnot(detB!=0L)
    C <- adj(B,detB)
    Q <- lapply(axes,function(j) dot(C,j)/detB)
    # A tight set is the closure of a subset of the first basis.
    # Bit k is set iff the corresponding coordinate is nonzero.
    tight <- matrix(FALSE,n,0L)
    if (any((n*seq_len(D-1L)) %% D==0L)) {
        masks <- seq_len(2L^D-2L)
        size <- integer(length(masks))
        code <- integer(n)
        for (k in axes) {
            bit <- bitwShiftL(1L,k-1L)
            size <- size+(bitwAnd(masks,bit)!=0L)
            code <- code + bit*(Q[[k]]!=0L)
        }
        for (s in which((n*size) %% D==0L)) {
            cover <- bitwAnd(code,s)==code
            stopifnot(D*sum(cover)<=n*size[s])
            if (D*sum(cover)==n*size[s])
                tight <- cbind(tight,cover,deparse.level=0L)
        }
    }
    for (k in axes) {
        stopifnot(all(Q[[k]][basis] == as.integer(axes == k)))
        excluded <- which(!tight[basis[k], ])
        if (length(excluded)) {
            support <- rowSums(tight[, excluded, drop = FALSE]) > 0L
            stopifnot(all(Q[[k]][support] == 0L))
        }
    }
    stopifnot(all(n * colSums(tight[basis, , drop = FALSE]) == D * colSums(tight)))

    # det(ZZ') after clearing denominators is the integer R. The
    # leverage numerator of row i is z_i' adj(ZZ') z_i.
    gram <- do.call(c,lapply(Z,function(v)
        do.call(c,lapply(Z,function(w) sum(v*w)))))
    dim(gram) <- c(D,D)
    R <- flint::det(gram)
    stopifnot(R>0L)
    H <- adj(gram,R)
    leverage <- Reduce(`+`,lapply(axes,function(j) Z[[j]]*dot(H,j)))
    stopifnot(all(leverage>0L),all(leverage<=R),sum(leverage)==D*R)
    string <- function(v) sub("/1$","",gsub(" ","",as.character(v),fixed=TRUE))
    list(status = if (ncol(tight)) "critical" else "strict",
         balanced = all(n*leverage == D*R),
         complement = if(n==D+1L) string((R-leverage)/R),
         tight = tight, basis = basis, coord = do.call(rbind, lapply(Q,string)),
         det2 = string((detB/scale)^2L), R = string(R),
         detS = string(R/(scale*scale*flint::fmpz(n)^D)))
}
