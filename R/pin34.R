# An untrusted positive anchor is certified afresh using the exact design.
# Any numerical refusal leaves the original compact cover available.
.c34_pin <- function(X,g,bal=NULL) {
    if(!identical(g$status,"strict"))return(NULL)
    tryCatch({
        if(is.null(bal))bal <- .c33_balance(X,g)
        b <- if(length(bal))bal[[length(bal)]]$b else rep("1",nrow(X))
        verify <- function(anchor)
            native_complete32(list(n=nrow(X),d=ncol(X),family=0L,bits=160L,
                level=0L,design=as.vector(g$coord),pin34=anchor))[["bound"]]
        pin <- verify(b)
        if(is.null(pin))pin <- verify(.c34_rebalance(X,b))
        pin
    },error=function(e)NULL)
}

.c34_covfloor <- function(design,count,pin,d) {
    if(is.null(pin))return(NULL)
    tryCatch({
        v <- native_complete32(list(n=sum(count),d=d,family=0L,
                    bits=160L,level=0L,design=as.vector(design),pin34=pin,
                    covpin34=as.integer(count)))
        v[["bound"]]
    },error=function(e)NULL)
}

# Finite, untrusted heuristic for severe leverage imbalance. On positive
# log-weights the Jacobian of the leverage vector is diag(h)-F F^T,
# with F obtained from the symmetric products of the thin QR rows.
# Use a regularized inverse through a matrix of order at most 45.
.c34_rebalance <- function(X,b) {
    n <- nrow(X)
    D <- ncol(X)+1L
    target <- D/n
    Y <- unname(X)
    Z <- cbind(Y,1)
    ord <- lapply(seq_len(ncol(Y)),function(j)order(Y[,j]))
    w <- as.numeric(gmp::as.bigq(b))
    if(!all(is.finite(w))||min(w)<=0) w <- rep(1,n)
    w <- w/max(w)
    ij <- which(lower.tri(diag(D),diag=TRUE),arr.ind=TRUE)
    u <- ij[,1L]
    v <- ij[,2L]
    scale <- ifelse(u==v,1,sqrt(2))
    for(it in seq_len(48L)) {
        for(j in seq_len(D-1L)){
            o <- ord[[j]]
            i <- o[which(cumsum(w[o])>=sum(w)/2)[1L]]
            z <- Y[,j]-Y[i,j]
            Z[,j] <- z/max(abs(z))
        }
        # Put the largest weighted rows first. Explicit QR row ordering
        # only helps the proposal, and has no role in the certificate.
        ix <- order(w,decreasing=TRUE)
        U <- qr.Q(qr((Z*sqrt(w))[ix,,drop=FALSE],tol=0))[order(ix),,drop=FALSE]
        h <- rowSums(U*U)
        if(any(!is.finite(h))||min(h)<=0)break
        if(max(abs(h/target-1))<1e-11)break
        F <- sweep(U[,u,drop=FALSE]*U[,v,drop=FALSE],2L,scale,"*")
        S <- diag(1+1e-9,ncol(F))-crossprod(F,F/h)
        e <- target/h-1
        dx <- e+drop(F%*%solve(S,crossprod(F,e)))/h
        dx <- dx-mean(dx)
        step <- dx/max(1,max(abs(dx))/4)
        t <- log(w)+step
        if(!all(is.finite(t))||diff(range(t))>690)break
        w <- exp(t-max(t))
    }
    as.character(gmp::as.bigq(w))
}
