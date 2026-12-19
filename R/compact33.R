# Reduced, exact-rational cover. R objects contain only ordinary serialized
# values. No external pointers or floating point queue keys are persisted.
.c33_check <- function(z) {
    if(!is.list(z)||!identical(z[["engine"]],"compact-9033-v1")||
       !identical(.tree_digest(z),z[["checksum"]]))
        .bad("Supply an intact 9033 completion checkpoint.")
}
.c33_groups <- function(X) {
    n <- nrow(X)
    ix <- do.call(order,c(lapply(seq_len(ncol(X)),function(j)X[,j]),list(method="radix")))
    flag <- c(TRUE,rowSums(X[ix[-1L],,drop=FALSE]!=X[ix[-n],,drop=FALSE])>0)
    list(id=ix[flag],count=tabulate(cumsum(flag)),group=cumsum(flag)[order(ix)])
}
# Exact centering and fraction-free Gram-Schmidt orthogonalization.
# X = 1 mu' + Y A with 1 <= mean(Y[,j]^2) < 4.
.c33_transform <- function(X) {
    d <- ncol(X)
    n <- nrow(X)
    Q <- flint::fmpq
    fmt <- function(x)sub("/1$","",gsub(" ","",as.character(x),fixed=TRUE))
    A <- matrix("0",d,d)
    V <- E <- Y <- vector("list",d)
    mu <- character(d)
    jac <- Q(1L)
    for(j in seq_len(d)) {
        v <- Q(X[,j])
        den <- flint::Den(v)
        scale <- max(den)
        t <- flint::Num(v)*(scale %/% den)
        E[[j]] <- n*scale
        mu[j] <- fmt(sum(t)/E[[j]])
        V[[j]] <- n*t-sum(t)
    }
    # P is the preceding principal Gram determinant for the centered
    # integer columns. At step j each remaining V[[k]] equals P times
    # the orthogonal residual of its original integer column.
    P <- flint::fmpz(1L)
    for(j in seq_len(d)) {
        exact <- function(x) {
            y <- x %/% P
            stopifnot(all(y*P==x))
            y
        }
        v <- V[[j]]
        ss <- sum(v*v)
        den <- P*E[[j]]
        r <- ss/(n*den*den)
        stopifnot(r>0L)
        q <- gmp::as.bigq(fmt(r))
        t <- (gmp::sizeinbase(gmp::numerator(q),2L)-
              gmp::sizeinbase(gmp::denominator(q),2L)) %/% 2L
        u <- Q(2L)^t
        if(u*u>r) u <- u/2L
        stopifnot(u*u<=r,r<4L*u*u)
        A[j,j] <- fmt(u)
        jac <- jac*u*u
        Y[[j]] <- v/(den*u)
        step <- exact(ss)
        if(j<d)for(k in (j+1L):d) {
            cross <- exact(sum(v*V[[k]]))
            A[j,k] <- fmt(u*(cross*E[[j]])/(step*E[[k]]))
            V[[k]] <- exact(step*V[[k]]-cross*v)
        }
        P <- step
    }
    list(mu=mu,A=A,jac=fmt(jac),design=do.call(rbind,lapply(Y,fmt)),
         center_lo=vapply(Y,function(v)fmt(min(v)),""),
         center_hi=vapply(Y,function(v)fmt(max(v)),""))
}
.c33_init <- function(X,seed,seconds,target,accelerate=FALSE,fast_seconds=60,
                      replay=FALSE,ord36=FALSE,ord38=FALSE) {
    q <- gmp::as.bigq
    n <- nrow(X)
    d <- ncol(X)
    D <- d+1L
    g <- .c33_geometry(X)
    z <- list(engine="compact-9033-v1",data=X,geometry=g,seed=seed,
              status=g$status,global_optimality_certified=FALSE,
              global_value_certified=FALSE,events="0",batches=list())
    if(g$status=="unbounded") {
        if(!is.null(seed)) .bad("A finite seed conflicts with unboundedness.")
        return(z)
    }
    strict <- g$status=="strict"
    if(!is.null(seed) && (!strict||!verifyTreePN(X,seed,seconds=seconds)))
        .bad("The seed failed replay or exceeded its time budget.")
    M <- as.integer(n*gmp::sizeinbase(gmp::numerator(q(g$R)),2L)+6L)
    bal <- if(strict&&!g$balanced) .c33_balance(X,g) else list()
    base <- native_complete32(list(n=n,d=d,detS=g$detS,M=M,R=g$R,balance=bal,
                                    bits=160L,level=0L,family=0L))
    z$gaussian_level <- 0L
    z$initial_lower <- base$floor
    z$gaussian_lower <- base$gl
    z$upper <- base$gu
    z$point <- list(family="gaussian",source="exact_geometry")
    # This improvement applies to the original envelope alone.
    stronger <- q(base$floor)+q(n)/970326L
    z$non_gaussian <- as.character(stronger)
    z$lower <- as.character(min(q(base$gl),stronger))
    z$global_optimality_certified <- isTRUE(g$balanced||stronger>=q(base$gu))
    if(z$global_optimality_certified)z$lower <- base$gl
    if(accelerate && !replay && strict && !z$global_optimality_certified &&
       q(z$upper)-q(z$lower)>q(target) &&
       (is.null(seed)||q(seed$upper)-q(seed$lower)>q(target))) {
        seed <- tryCatch(.c33_fast(X,target,seed,fast_seconds,ord36,ord38),error=function(e) seed)
        z["seed"] <- list(seed)
    }
    if(!is.null(seed)&& !z$global_optimality_certified) {
        z$lower <- as.character(max(q(z$lower),q(seed$lower)))
        if(q(seed$upper)<q(z$upper)){
            z$upper <- as.character(q(seed$upper))
            z$point <- list(family=seed$model$family,source="tree")
        }
    }
    z$priced <- z$bounded <- z$radial <- "0"
    z$queue <- list()
    z$stages <- 0L
    z$allowance <- "0"
    z$chart <- if(z$global_optimality_certified)"gaussian" else "pending"
    groups <- .c33_groups(X)
    if(is.null(seed) && !z$global_optimality_certified && q(z$upper)-q(z$lower)>q(target)){
        trial <- tryCatch(suppressWarnings(.c33_trial(X,g,groups)),error=function(e) NULL)
        if(!is.null(trial)&&q(trial$upper)<q(z$upper)){
            z$upper <- trial$upper
            z$point <- trial$point
        }
    }
    z$dimensions <- c(previous=n+ncol(g$tight),reduced=min(length(groups$id),((d*(d+3L))%/%2L)))
    z
}
# For fixed target there is a single stage, also at critical dispersion.
# Strict samples need no allowance. A smaller target can trigger a new
# critical box without invalidating any previous GLOBAL endpoint.
.c33_stage <- function(z,eps) {
    q <- gmp::as.bigq
    X <- z$data
    n <- nrow(X)
    d <- ncol(X)
    D <- d+1L
    g <- z$geometry
    strict <- g$status=="strict"
    C <- q(n)*(q(g$R)+D*(64L+d))
    delta <- if(strict) 1L/(1L+C) else min(q(1L),eps/(4L*C))
    z$allowance <- if(strict)"0" else as.character(C*delta/2L)
    lambda <- delta^D/D
    if(!is.null(z$seed)){
        # The seed pins every globally minimizing geometry on strict data.
        # Choose either complete argument, never require their intersection
        # to contain a common witness when their conclusions differ.
        lambda <- max(lambda,min(q(z$seed$proof$weights[,1L])))
    }
    # A smaller dyadic cutoff has a compact exact representation and
    # supplies a simple rational Cholesky lower endpoint.
    e <- max(0L,1L+gmp::sizeinbase(gmp::denominator(lambda),2L)-
                   gmp::sizeinbase(gmp::numerator(lambda),2L))
    a <- q(1L)/gmp::as.bigz(2L)^e
    stopifnot(a<=lambda)
    z$cutoff <- as.character(a)
    if(!strict && !g$balanced){
        # A determinant tangent now applies even at equality. Its error
        # is charged on clipped weights w/D >= 2^(-e-4). The original
        # untruncated infimum can be lower by the stated allowance.
        bal <- .c33_balance(X,g)
        b0 <- native_complete32(list(n=n,d=d,detS=g$detS,R=g$R,
            M=e+4L,balance=bal,bits=160L,level=0L,family=0L))
        z$non_gaussian <- as.character(max(q(z$non_gaussian),
                         q(b0$floor)+q(n)/970326L-q(z$allowance)))
        z$lower <- as.character(max(q(z$lower),
                    min(q(z$gaussian_lower),q(z$non_gaussian))))
        if(q(z$non_gaussian)>=q(z$upper) && z$point$source=="exact_geometry"){
            z$global_optimality_certified <- TRUE
            z$queue <- list()
            z$chart <- "gaussian"
            return(z)
        }
    }
    z$stages <- z$stages+1L
    group <- .c33_groups(X)
    m <- length(group$id)
    compact <- m<((d*(d+3L))%/%2L) || isTRUE(z[["group37"]])
    if(compact){
        z$chart <- "group"
        z$map <- list(id=group$id,group=group$group)
        des <- g$coord[,group$id,drop=FALSE]
        jac <- g$det2
        l <- rep(z$cutoff,m)
        u <- rep(as.character(D),m)
    } else {
        z$chart <- "cholesky"
        T <- .c33_transform(X)
        des <- T$design[,group$id,drop=FALSE]
        jac <- T$jac
        z$map <- T[c("mu","A")]
        # 1 <= Var(Y_j) < 4. All Cholesky entries are bounded by 2 sqrt(D).
        top <- min(which(seq_len(2L*D)^2L>=4L*D))
        low <- as.character(q(1L)/gmp::as.bigz(2L)^((e+1L)%/%2L))
        l <- T$center_lo
        u <- T$center_hi
        for(j in seq_len(d)){
            l <- c(l,rep(as.character(-top),j-1L),low)
            u <- c(u,rep(as.character(top),j))
        }
    }
    z$request <- list(n=n,d=d,count=group$count,design=as.vector(des),
                      jac=jac,chart33=compact)
    z$queue <- list()
    nodes <- .c32_roots(0L,z$lower)
    # The initial shape rectangles cover the exact tie set, including
    # every boundary point. Unguided search always uses the full boxes.
    pieces <- if(!is.null(z$seed)) .tree_regions(z$seed,0) else NULL
    for(i in 1:4){
        node <- nodes[[i]]
        lb <- max(q(z$lower),q(z$non_gaussian))
        if(!is.null(pieces)){
            r <- pieces[[.families[i+1L]]]
            if(!nrow(r))next
            lb <- max(lb,q(z$seed$proof$family_lower[i+1L]))
            node$l[1L] <- as.character(min(q(r$a_lo)))
            node$h[1L] <- as.character(max(q(r$a_hi)))
            if(i>1L){
                if(i==2L) {
                    a0 <- q(r$ac_lo); b0 <- q(r$ac_hi)
                } else if(i==3L) {
                    a0 <- q(r$delta_lo); b0 <- q(r$delta_hi)
                } else {
                    al <- q(r$alpha_lo); ah <- q(r$alpha_hi)
                    node$l[3L] <- as.character(min(al))
                    node$h[3L] <- as.character(max(ah))
                    a0 <- q(r$r_lo)*al; b0 <- q(r$r_hi)*ah
                }
                node$l[2L] <- as.character(max(q(node$l[2L]),min(a0)))
                node$h[2L] <- as.character(min(q(node$h[2L]),max(b0)))
            }
        }
        if(lb>q(z$upper))next
        node$lb <- as.character(lb)
        node$l <- c(node$l,l)
        node$h <- c(node$h,u)
        stopifnot(all(q(node$l)<=q(node$h)))
        z$queue <- c(z$queue,list(node))
    }
    if(length(z$queue)>1L){
        ord <- seq_along(z$queue)
        # Compare the at most four root keys exactly.
        left <- seq_along(ord)
        for(i in seq_along(ord)){
            j <- left[1L]
            for(k in left)if(q(z$queue[[k]]$lb)<q(z$queue[[j]]$lb))j <- k
            ord[i] <- j
            left <- left[left!=j]
        }
        z$queue <- z$queue[ord]
    }
    z
}
# Binary heap. Rehydrate only once per batch, compare low endpoints as
# fractions. The shallower node wins ties. Equal minima need no fairness.
.c33_batch <- function(z,target,steps) {
    q <- gmp::as.bigq
    z$target <- target
    z$batches <- c(z$batches,list(list(target=target,steps=steps)))
    if(z$status=="unbounded"){
        z$checksum <- .tree_digest(z)
        return(z)
    }
    eps <- q(target)
    u <- q(z$upper)
    l <- q(z$lower)
    gl <- q(z$gaussian_lower)
    if(l>u) .bad("Inconsistent starting bracket.","internal_error")
    if(!z$global_optimality_certified && u-l>eps &&
       (z$chart=="pending" || q(z$allowance)>eps/8L))
        z <- .c33_stage(z,eps)
    l <- q(z$lower)
    cost <- q(z$allowance)
    n <- nrow(z$data)
    d <- ncol(z$data)
    g <- z$geometry
    cells <- .completion_queue(z$queue)
    z$queue <- NULL
    heap <- cells$heap
    done <- priced <- bounded <- radial <- 0L
    while(done<steps && u-l>eps){
        iscell <- cells$size()>0L && q(heap[["1"]]$lb)<=gl
        if(!iscell){
            z$gaussian_level <- z$gaussian_level+1L
            ev <- .completion_gaussian(z$gaussian_level,n,d,g)
            gl <- max(gl,q(ev$gl))
            if(q(ev$gu)<u){
                u <- q(ev$gu)
                z$point <- list(family="gaussian",source="exact_geometry")
            }
        } else {
            node <- cells$pop()
            b <- q(node$lb)
            depth <- node$depth
            m <- length(node$l)
            i <- 1L+depth%%m
            j <- depth%/%m
            if(is.na(j)||j>(.Machine$integer.max-160)/32||depth>=.Machine$integer.max)
                .bad("Cell precision limit.","resource_limit")
            if(b<=u){
                price <- node$f<=2L || (i==1L && j>=1L)
                ev <- native_complete32(c(z$request,list(family=node$f,level=j,
                    bits=as.integer(160+32*j),lo=node$l,hi=node$h,price=price)))
                if(!is.na(ev$ub)){
                    priced <- priced+1L
                    if(q(ev$ub)<u){
                        u <- q(ev$ub)
                        z$point <- list(family=.families[node$f+1L],source=z$chart,
                            theta=as.character((q(node$l)+q(node$h))/2L))
                    }
                }
                if(!is.na(ev$lb)){
                    bounded <- bounded+1L
                    radial <- radial+as.integer(ev$radial)
                    b <- max(b,q(ev$lb)-cost)
                }
                if(b<=u){
                    node$lb <- as.character(b)
                    node$depth <- depth+1L
                    # A rational midpoint. No floating limit on coordinates.
                    mid <- as.character((q(node$l[i])+q(node$h[i]))/2L)
                    a <- node
                    a$h[i] <- mid
                    node$l[i] <- mid
                    cells$push(a)
                    if(!identical(a$l[i],node$h[i]))cells$push(node)
                }
            }
        }
        done <- done+1L
        l <- max(l,if(cells$size())min(gl,q(heap[["1"]]$lb)) else gl)
        if(l>u) .bad("Inconsistent total bounds.","internal_error")
    }
    z$queue <- cells$snapshot()
    .completion_commit(z,priced,bounded,radial,done,l,u,gl,eps)
}
# Used by region bounds, whose provisional object has no replay history.
.c33_point <- function(z,checked=FALSE) {
    if(!checked) .completion_engine(z)$check(z)
    .completion_point(z,legacy=FALSE)
}

# Fast upper trial for an unseeded fallback. The floating iteration
# proposes Student weights only. Reprice exactly the represented positive
# weights, using the original determinant and certified group kernel.
.c33_trial <- function(X,g,group) {
    n <- nrow(X)
    d <- ncol(X)
    Y <- qr.Q(qr(cbind(1,unname(X))))[,-1L,drop=FALSE]*sqrt(n)
    if(!all(is.finite(Y)))return(NULL)
    best <- Inf
    p <- d/2
    for(a in c(.5,1,2,4,16)){
        w <- rep(1,n)
        for(j in seq_len(16L)){
            b <- colSums(w*Y)/sum(w)
            Z <- sweep(Y,2L,b)
            R <- chol(crossprod(Z,w*Z)/n)
            u <- colSums(forwardsolve(t(R),t(Z))^2)/2
            val <- n*(sum(log(diag(R)))+lgamma(a)-lgamma(a+p)+p*log(a))+
                   (a+p)*sum(log1p(u/a))
            if(is.finite(val)&&val<best){
                best <- val
                theta <- c(a,w[group$id])
            }
            w <- (a+p)/(a+u)
        }
    }
    if(!is.finite(best)||any(!is.finite(theta))||any(theta<=0))return(NULL)
    t <- as.character(gmp::as.bigq(theta))
    v <- native_complete32(list(n=n,d=d,count=group$count,chart33=TRUE,
             design=as.vector(g$coord[,group$id,drop=FALSE]),jac=g$det2,
             family=1L,level=0L,bits=192L,lo=t,hi=t,price=TRUE))
    if(is.na(v$ub))return(NULL)
    list(upper=v$ub,point=list(family="student",source="trial",
                               theta=c(t[1L],t[1L+group$group])))
}
