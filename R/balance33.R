# Optional restricted determinant bound. Only the proposed weights use
# floating arithmetic. Their leverages and determinant are recomputed over Q.
.c33_balance <- function(X,g) {
    n <- nrow(X)
    D <- ncol(X)+1L
    # Leave the exact complementary-minor solution to the small-case
    # routine. Its weights are rational but need not be dyadic.
    if(n==D+1L) return(.c32_balance(X,g))
    Z <- cbind(unname(X),1)
    b <- tryCatch({
        Y <- qr.Q(qr(Z))
        w <- rep(1,n)
        for(it in seq_len(128L)) {
            a <- rowSums(qr.Q(qr(Y*sqrt(w)))^2)
            if(any(!is.finite(a)) || any(a<=0)) break
            if(max(abs(a-D/n)) < 5e-16) break
            y <- w/a
            y <- y/max(y)
            if(any(!is.finite(y)) || min(y)<1e-50) break
            w <- y
        }
        w
    },error=function(e) rep(1,n))
    # Unit weights are also tested, and are safer for extreme data.
    axes <- seq_len(D)
    integers <- function(y) {
        den <- flint::Den(y)
        flint::Num(y)*(max(den) %/% den)
    }
    Y <- flint::fmpq(Z)
    V <- lapply(axes,function(j) integers(Y[,j]))
    R <- flint::fmpz(g$R)
    string <- function(v) sub("/1$","",gsub(" ","",as.character(v),fixed=TRUE))
    evaluate <- function(w) {
        weights <- flint::fmpq(w)
        W <- integers(weights)
        stopifnot(all(W>0L))
        den <- max(flint::Den(weights))
        # W is the integer vector den*w. Row scaling on V cancels in
        # the determinant ratio and in the exact projection diagonal.
        gram <- do.call(c,lapply(V,function(v) {
            u <- v*W
            do.call(c,lapply(V,function(t) sum(u*t)))
        }))
        dim(gram) <- c(D,D)
        det <- flint::det(gram)
        stopifnot(det>0L)
        H <- flint::solve(gram)*det
        stopifnot(all(flint::Den(H)==1L))
        adj <- flint::Num(H)
        lev <- W*Reduce(`+`,lapply(axes,function(j)
            V[[j]]*Reduce(`+`,lapply(axes,function(k) adj[j,k]*V[[k]]))))
        stopifnot(all(lev>0L),all(lev<=det),sum(lev)==D*det)
        diff <- n*lev-D*det
        excess <- if (any(diff>0L)) sum(diff[diff>0L]) else flint::fmpz(0L)
        list(det=string(det/(R*den^D)),h=string(lev/det),b=string(weights),
             positive=string(excess/(n*det)))
    }
    out <- list(evaluate(rep(1,n)),evaluate(b))
    if(g$status=="critical"){
        # Rows in the same tight component have the same membership
        # mask. This only proposes an additional positive dyadic anchor.
        mask <- rowSums(g$tight)
        level <- match(mask,sort(unique(mask),decreasing=TRUE))-1L
        w <- b*2^(-48L*level)
        if(all(is.finite(w))&&all(w>0))out[[3L]] <- evaluate(w)
    }
    out
}
