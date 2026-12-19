# Exact geometry for the bounded joint likelihood completion.
# X is a validated plain finite binary64 n by d matrix. Rank below always
# means rank of the augmented columns z_i = (x_i, 1), including the 1.
.c32_geometry <- function(X) {
    X <- unname(X)
    n <- nrow(X)
    d <- ncol(X)
    D <- d + 1L
    axes <- seq_len(D)
    q <- gmp::as.bigq
    unbounded <- function(rows, B) {
        rows <- sort.int(as.integer(rows))
        B <- as.integer(B)
        stopifnot(D * length(rows) > n * length(B))
        witness <- list(rows = rows, rank = length(B), basis = B)
        list(status = "unbounded", rows = rows, rank = length(B),
             basis = B, witness = witness)
    }

    # Use the earlier exact rank, multiplicity and block screens first.
    # A work limit or an equality triggers the uncapped enumeration below.
    screen <- .pn_existence(X, q("1/2"), max_flats = 0L)
    if (identical(screen$status, "unbounded"))
        return(unbounded(screen$witness$rows, screen$witness$basis))

    Z <- c(lapply(seq_len(d), function(j) q(X[, j])), list(q(rep.int(1L, n))))
    flats <- list()
    if (!identical(screen$status, "attained")) {
        # V contains exact residual coordinates modulo the current span.
        # A ray in the quotient adds exactly one rank. All rows on that
        # ray enter its closure, including repeats and opposite directions.
        # Taking only increasing first representatives gives the greedy
        # basis of every occupied flat, once. No cap on visited prefixes.
        visit <- function(B, inside, V) {
            rank <- length(B) + 1L
            outside <- which(!inside)
            g <- .pn_flat_rays(V, outside)
            choices <- outside[!duplicated(g)]
            mass <- sum(inside) + tabulate(g, length(choices))
            cmp <- D * mass - n * rank
            if (any(cmp > 0L)) {
                k <- which.max(cmp)
                return(unbounded(c(which(inside), outside[g == k]),
                                 c(B, choices[k])))
            }
            last <- if (length(B)) B[length(B)] else 0L
            keep <- choices > last
            if (rank == D - 1L) keep <- keep & cmp == 0L
            for (k in which(keep)) {
                i <- choices[k]
                cover <- inside
                cover[outside[g == k]] <- TRUE
                if (cmp[k] == 0L) flats[[length(flats) + 1L]] <<- cover
                if (rank < D - 1L) {
                    j <- which(vapply(V, function(v) v[i] != 0L, logical(1L)))[1L]
                    u <- V[[j]]
                    nextV <- lapply(V[-j], function(v) v - u * (v[i] / u[i]))
                    hit <- visit(c(B, i), cover, nextV)
                    if (!is.null(hit)) return(hit)
                }
            }
            NULL
        }
        hit <- visit(integer(), rep.int(FALSE, n), Z)
        if (!is.null(hit)) return(hit)
    }
    tight <- if (length(flats)) do.call(cbind, flats) else matrix(FALSE, n, 0L)

    # Tight sets are closed under union and intersection. Each is a union
    # of whole successive differences of any maximal chain. Prioritize
    # those differences in one greedy basis, simultaneously adapted to
    # every tight set. Equal-sized incomparable sets can be in any order.
    ord <- integer()
    covered <- rep.int(FALSE, n)
    for (j in order(colSums(tight), method = "radix")) {
        F <- tight[, j]
        if (all(F[covered])) {
            ord <- c(ord, which(F & !covered))
            covered <- F
        }
    }
    ord <- c(ord, which(!covered))

    # Gauss-Jordan row operations on lists of rational vectors compute
    # Z_B^{-1} Z and the squared basis determinant without rounding.
    Q <- Z
    basis <- integer(D)
    detB <- q(1L)
    for (k in axes) {
        tail <- k:D
        available <- Reduce(`|`, lapply(Q[tail], function(v) v != 0L))
        i <- ord[which(available[ord])[1L]]
        basis[k] <- i
        j <- tail[which(vapply(Q[tail], function(v) v[i] != 0L, logical(1L)))[1L]]
        pivot <- Q[[j]][i]
        detB <- detB * pivot
        row <- Q[[j]] / pivot
        Q[[j]] <- Q[[k]]
        Q[[k]] <- row
        for (h in axes[-k]) Q[[h]] <- Q[[h]] - row * Q[[h]][i]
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

    # Schur complements of the positive definite augmented Gram matrix.
    # det(ZZ') = n^(d+1) det(S) for scatter S with divisor n.
    gram <- lapply(Z, function(v) do.call(c, lapply(Z, function(w) sum(v * w))))
    # Exact diagonal of the orthogonal projection onto the row space of Z.
    residual <- Z
    leverage <- q(rep.int(0L,n))
    detG <- q(1L)
    for (k in axes) {
        row <- gram[[1L]]
        stopifnot(row[1L] > 0L)
        detG <- detG * row[1L]
        u <- residual[[1L]]
        leverage <- leverage + u*u/row[1L]
        if(k < D) residual <- lapply(seq_len(D-k), function(j)
            residual[[j+1L]] - u*(row[j+1L]/row[1L]))
        if (k < D)
            gram <- lapply(gram[-1L], function(v) v[-1L] - row[-1L] * (v[1L] / row[1L]))
    }
    # Binary input denominators are powers of two. Clearing each coordinate
    # with its largest denominator makes every nonzero minor an integer
    # multiple of 1/den, hence its square is at least 1/den^2.
    den <- gmp::as.bigz(1L)
    for (j in seq_len(d)) den <- den * max(gmp::denominator(Z[[j]]))
    R <- detG * den^2L
    stopifnot(R >= 1L)
    list(status = if (ncol(tight)) "critical" else "strict",
         balanced = all(n*leverage == D),
         complement = if(n==D+1L) as.character(1L-leverage),
         tight = tight, basis = basis, coord = do.call(rbind, lapply(Q, as.character)),
         det2 = as.character(detB^2L), R = as.character(R),
         detS = as.character(detG / q(n)^D))
}
