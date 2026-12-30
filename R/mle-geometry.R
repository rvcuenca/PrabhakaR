# All indices refer to distinct sites. A label has the leverage of its
# site, with freq copies in every sum. Spanning is already proved.
.pms_gram <- function(X,weight) {
    D <- ncol(X)+1L
    V <- gmp::matrix(gmp::as.bigq(cbind(1L,X)),nrow=nrow(X),ncol=D)
    H <- gmp::crossprod(V,V*weight)
    TV <- gmp::`%*%`(V,solve(H))
    diagonal <- Reduce("+",lapply(seq_len(D),function(k) V[,k]*TV[,k]))
    list(V=V,H=H,TV=TV,diagonal=as.vector(diagonal))
}

# Every nonzero expansion coefficient permits exchange with a fixed
# basis. These edges alone recover the projection graph components.
# Their partition is a direct sum, and any direct sum preserves every
# such edge. No need to form the dense projection.
.pms_components <- function(X) {
    G <- nrow(X)
    D <- ncol(X)+1L
    if (G==D) return(as.list(seq_len(G)))
    B <- .pn_affine_basis(X)
    V <- gmp::matrix(gmp::as.bigq(cbind(1L,X)),nrow=G,ncol=D)
    # The basis matrix need not have nonzero leading principal minors.
    inverse <- flint::solve(flint::fmpq(cbind(1L,X[B,,drop=FALSE])))
    E <- gmp::`%*%`(V,gmp::matrix(gmp::as.bigq(as.character(inverse)),D,D))
    group <- seq_len(G)
    for (j in seq_len(D)) {
        ids <- unique(group[as.vector(E[,j]!=0L)])
        group[group %in% ids] <- min(ids)
    }
    unname(split(seq_len(G),group))
}

# Omit a nonempty collection of maximum-leverage components while
# retaining at least one label. Exactly those complements are tight.
.pms_projection_flats <- function(components,lev,freq) {
    U <- max(lev)
    high <- which(vapply(components,function(i) all(lev[i]==U),logical(1L)))
    k <- length(high)
    count <- 2^k-1L-as.integer(k==length(components))
    if (count==0L) return(NULL)
    D <- as.integer(sum(lev*freq))
    flats <- lapply(seq_len(count),function(j) {
        drop <- high[as.logical(intToBits(j)[seq_len(k)])]
        sort.int(unlist(components[-drop],use.names=FALSE))
    })
    dimensions <- vapply(flats,function(i) {
        rank <- sum(lev[i]*freq[i])
        if (gmp::denominator(rank)!=1L || rank<1L || rank>=D)
            .bad("Invalid projection block rank.","INTERNAL_ERROR")
        as.integer(rank)-1L
    },integer(1L))
    list(flats=flats,dimensions=dimensions)
}

# Revisit equality as well as improvements. The legacy point cover
# requires strict ceilings on every nonpoint dimension.
.pms_ties <- function(X,freq,geo,lo,hi,ctl) {
    q <- gmp::as.bigq
    G <- nrow(X)
    n <- sum(freq)
    d <- ncol(X)
    ids <- rep.int(seq_len(G),freq)
    threshold <- function(r,m) q(d*m-n*r)/(2L*(n-m))
    bound <- threshold(0L,max(freq))
    if (bound>lo || lo>hi) .bad("Inconsistent guard bounds.","INTERNAL_ERROR")
    seen <- new.env(parent=emptyenv(),hash=TRUE)
    flats <- list()
    dimensions <- integer()
    record <- function(I,r) {
        key <- paste(I,collapse=",")
        if (!exists(key,seen,inherits=FALSE)) {
            assign(key,TRUE,seen)
            flats[[length(flats)+1L]] <<- I
            dimensions <<- c(dimensions,r)
        }
    }
    if (bound==lo) for (i in which(freq==max(freq))) record(i,0L)
    W <- geo$witness
    record(sort.int(unique(ids[W$rows])),W$dimension)
    examined <- 0L
    work <- 0
    finish <- function(stop_code=character()) {
        done <- !length(stop_code)
        if (lo>hi) .bad("Conflicting geometric witnesses.","INTERNAL_ERROR")
        if (done) hi <- lo
        list(lo=lo,hi=hi,flats=flats,dimensions=dimensions,complete=done,
             examined=examined,work=work,stops=stop_code)
    }
    if (d==1L || geo$reason=="point_cover") return(finish())
    r <- seq_len(d-1L)
    cap <- n-d+r
    possible <- function() {
        allowed <- threshold(r,cap)>=lo
        if (lo==hi) {
            outside <- n*(d-r)/(2L*lo+d)
            allowed <- allowed & (gmp::denominator(outside)==1L)
        }
        r[allowed]
    }
    need <- possible()
    if (!length(need)) return(finish())
    # Reuse certified block bounds, retaining equality.
    expanded <- X[ids,,drop=FALSE]
    if (G==n && .pn_flat_cyclic(expanded))
        cap <- pmin(cap,(n*(r+1L))%/%(d+2L))
    else cap <- .pn_flat_bounds(expanded,c(n-d,cap))[-1L]
    hi <- min(hi,max(lo,threshold(r,cap)))
    need <- possible()
    if (!length(need)) return(finish())
    visit <- function(prefix,inside,V) {
        k <- length(prefix)
        if (examined>=ctl$max_flats) return("max_flats")
        cost <- as.double(G)*(d-k+1L)*k*k
        if (work+cost>ctl$max_work) return("max_work")
        examined <<- examined+1L
        work <<- work+cost
        i <- prefix[k]
        if (k==1L) {
            V <- lapply(V,function(v) v-v[i])
        } else {
            h <- which(vapply(V,function(v) v[i]!=0L,logical(1L)))[1L]
            u <- V[[h]]
            V <- lapply(V[-h],function(v) v-u*(v[i]/u[i]))
        }
        outside <- which(!inside)
        ray <- .pn_flat_rays(V,outside)
        first <- outside[!duplicated(ray)]
        if (k %in% need) {
            mass <- sum(freq[inside])+tabulate(rep.int(ray,freq[outside]),length(first))
            best <- max(mass)
            value <- threshold(k,best)
            if (value>lo) {
                lo <<- value
                flats <<- list()
                dimensions <<- integer()
                seen <<- new.env(parent=emptyenv(),hash=TRUE)
                need <<- possible()
            }
            if (value==lo) for (j in which(mass==best))
                record(sort.int(c(which(inside),outside[ray==j])),k)
        }
        if (length(need) && k<max(need)) for (j in which(first>i)) {
            cover <- inside
            cover[outside[ray==j]] <- TRUE
            code <- visit(c(prefix,first[j]),cover,V)
            if (!is.null(code)) return(code)
            if (!length(need) || k>=max(need)) break
        }
        NULL
    }
    Z <- lapply(seq_len(d),function(j) q(X[,j]))
    for (i in seq_len(G)) {
        code <- visit(i,seq_len(G)==i,Z)
        if (!is.null(code)) return(finish(code))
        if (!length(need)) break
    }
    finish()
}

# At A=1/2 splitting means every complement is also tight. The list
# must be complete. Minimal tight sets then partition the labels into
# the augmented basis-exchange components (ER section 8).
.pms_split_blocks <- function(flats,G) {
    if (length(flats)>510L) return(NULL)
    key <- function(i) paste(i,collapse=",")
    keys <- vapply(flats,key,character(1L))
    complements <- vapply(flats,function(i) key(setdiff(seq_len(G),i)),character(1L))
    if (!all(complements %in% keys)) return(NULL)
    groups <- rep.int(1L,G)
    for (I in flats) {
        groups[I] <- groups[I]+max(groups)
        groups <- match(groups,unique(groups))
    }
    unname(split(seq_len(G),groups))
}

# Rational Student balance. A component on rank+1 distinct sites omits
# exactly one site per basis, with omission probabilities proportional
# to the reference omissions divided by its label weights.
.pms_balance <- function(X,freq,blocks,lev) {
    q <- gmp::as.bigq
    D <- ncol(X)+1L
    n <- sum(freq)
    t <- q(rep.int(1L,nrow(X)))
    for (I in blocks) {
        if (any(lev[I]*n!=D)) {
            r <- sum(freq[I])*D
            if (r!=(length(I)-1L)*n || any(freq[I]*D>=n)) return(NULL)
            t[I] <- (1L-lev[I]*freq[I])/(n-freq[I]*D)
        }
        t[I] <- t[I]/sum(t[I]*freq[I])
    }
    if (any(t<=0L)) return(NULL)
    check <- .pms_gram(X,t*freq)
    if (any(t*check$diagonal*n!=D)) return(NULL)
    ess <- sum(do.call(c,lapply(blocks,function(I) 1L/sum(freq[I]*t[I]^2L))))
    list(t=as.character(t),effective=as.character(ess),
         strict=3L*D*ess>n*(D+2L))
}

# Exact elimination, with free variables set to zero. The augmented
# system has at most 46 rows even when the labeled system is singular.
.pms_linear <- function(A) {
    k <- nrow(A)
    R <- lapply(seq_len(k),function(i) as.vector(A[i,]))
    pivot <- integer()
    for (j in seq_len(k)) {
        i <- length(pivot)+1L
        found <- which(vapply(R[i:k],function(x) x[j]!=0L,logical(1L)))
        if (!length(found)) next
        h <- found[1L]+i-1L
        u <- R[[h]]/R[[h]][j]
        R[[h]] <- R[[i]]
        R[[i]] <- u
        for (a in seq_len(k)) if (a!=i && R[[a]][j]!=0L)
            R[[a]] <- R[[a]]-u*R[[a]][j]
        pivot <- c(pivot,j)
    }
    y <- gmp::as.bigq(integer(k))
    for (i in seq_len(k)) {
        v <- R[[i]][k+1L]
        if (i<=length(pivot)) y[pivot[i]] <- v else if (v!=0L) return(NULL)
    }
    list(y=y,rank=length(pivot))
}

# Each step accepts the cheapest remaining column outside the span.
# Exact comparisons avoid relying on any ordering of doubles.
.pms_cheapest <- function(V,cost) {
    D <- ncol(V)
    active <- rep.int(TRUE,nrow(V))
    Z <- lapply(seq_len(D),function(j) as.vector(V[,j]))
    basis <- integer(D)
    for (k in seq_len(D)) {
        i <- which(active & (cost==min(cost[active])))[1L]
        basis[k] <- i
        if (k==D) break
        h <- which(vapply(Z,function(x) x[i]!=0L,logical(1L)))[1L]
        u <- Z[[h]]
        Z <- lapply(Z[-h],function(v) v-u*(v[i]/u[i]))
        active <- Reduce("|",lapply(Z,function(v) v!=0L))
    }
    basis
}

# Bound integer width before rational cross products and elimination.
.pms_qwidth <- function(x) {
    max(gmp::sizeinbase(gmp::numerator(x),2L),
        gmp::sizeinbase(gmp::denominator(x),2L))
}
.pms_lcmwidth <- function(x) {
    while (length(x)>1L) {
        if (length(x)%%2L) x <- c(x,gmp::as.bigz(1L))
        i <- seq_len(length(x)%/%2L)
        x <- gmp::lcm.bigz(x[i],x[i+length(i)])
    }
    gmp::sizeinbase(x,2L)
}

.pms_basis <- function(X,freq,lev,ctl) {
    q <- gmp::as.bigq
    n <- sum(freq)
    G <- nrow(X)
    D <- ncol(X)+1L
    k <- 1L+(D*(D+1L))%/%2L
    if (n>ctl$max_basis) return(list(status="max_basis",required=n))
    if (!ctl$max_bits) return(list(status="max_bits"))
    gram <- .pms_gram(X,q(freq))
    V <- gram$V
    TV <- gram$TV
    if (any(gram$diagonal!=lev))
        .bad("Inconsistent augmented Gram diagonal.","INTERNAL_ERROR")
    norm <- flint::det(flint::fmpq(matrix(as.character(gram$H),D,D)))
    b <- q(D)/n-lev
    eta <- q(D-1L)/(2L*(D+1L))
    cutoff <- eta^2L/(D+2L*eta)
    h <- .pms_qwidth(lev)
    v <- .pms_qwidth(V)
    t <- .pms_qwidth(TV)
    u <- max(h,2L*v,.pms_qwidth(b))
    w <- max(h,2L*t+1L)
    # Common denominator for W, (U,b) and 1/lev products. All entries
    # of V are dyadic. Allow every denominator of TV to be distinct.
    den <- 2*v+2*D*G*t+3*G*h+10
    width <- max(G*(u+w+10+h)+12,den+u+w+h+32)
    if (4*width>ctl$max_bits) return(list(status="max_bits",required=4*width))
    U <- W <- list(lev)
    for (i in seq_len(D)) for (j in i:D) {
        U[[length(U)+1L]] <- as.vector(V[,i]*V[,j])
        W[[length(W)+1L]] <- as.vector(TV[,i]*TV[,j])*(if (j==i) -1L else -2L)
    }
    U <- gmp::matrix(do.call(c,U),nrow=G,ncol=k)
    W <- gmp::matrix(do.call(c,W),nrow=G,ncol=k)
    Ub <- gmp::matrix(c(as.vector(U),b),nrow=G,ncol=k+1L)
    M <- gmp::crossprod(W,Ub*(freq/lev))
    main <- 1L+(0:(k-1L))*(k+1L)
    M[main] <- M[main]+1L
    # Each reduced entry is a ratio of minors after clearing this
    # denominator. Include products, residuals and costs.
    common <- .pms_lcmwidth(gmp::denominator(M))
    minor <- k*(.pms_qwidth(M)+common+6)
    width <- 4*minor+4*width
    if (width>ctl$max_bits) return(list(status="max_bits",required=width))
    solution <- .pms_linear(M)
    if (is.null(solution)) return(list(status="inconsistent",order=k))
    y <- solution$y
    Uy <- as.vector(gmp::`%*%`(U,y))
    cost <- (b-Uy)/lev
    if (any(as.vector(gmp::crossprod(W,cost*freq))!=y) ||
        any(lev*cost+Uy!=b) || sum(lev*cost*freq)!=0L)
        .bad("Invalid basis proposal residual.","INTERNAL_ERROR")
    # Recheck the original labeled equation without the packed triangle
    # representation. The outer product of the leverages annihilates c.
    middle <- gmp::crossprod(V,V*(cost*freq))
    product <- gmp::`%*%`(TV,middle)
    diagK <- Reduce("+",lapply(seq_len(D),function(j) product[,j]*TV[,j]))
    if (any(lev*cost-as.vector(diagK)!=b))
        .bad("Inconsistent labeled inclusion probabilities.","INTERNAL_ERROR")
    greedy <- .pms_cheapest(V,cost)
    minimum <- 1L+sum(cost[greedy])
    value <- n*sum(cost*b*freq)/2L
    if (value<0L) .bad("Negative basis discrepancy.","INTERNAL_ERROR")
    status <- if (minimum<0L) "negative" else if (value<=cutoff) "certified" else "above_cutoff"
    list(status=status,order=k,rank=solution$rank,normalizer=as.character(q(as.character(norm))),
         adjustment=as.character(cost),greedy=greedy,minimum=as.character(minimum),
         cost=as.character(value),cutoff=as.character(cutoff),bits=width)
}

.pms_geometry <- function(X,freq,geo,Q,ctl) {
    q <- gmp::as.bigq
    G <- nrow(X)
    n <- sum(freq)
    d <- ncol(X)
    D <- d+1L
    half <- q(1L)/2L
    lev <- (1L+2L*Q)/n
    upper <- (n*max(lev)-d)/2L
    lo <- q(geo$lower)
    hi <- min(q(geo$upper),upper)
    if (lo>hi || any(lev<=0L) || sum(lev*freq)!=D)
        .bad("Inconsistent projection bound.","INTERNAL_ERROR")
    components <- list()
    stops <- character()
    proof <- "projection_bound"
    pairs <- 0L
    found <- NULL
    # Simplex sites are components independently of any graph calculation.
    # A line with more sites has a connected graph.
    if (G==D || (d>1L && hi==upper)) {
        required <- if (G==D) 0L else (G*(G-1L))%/%2L
        if (required<=ctl$max_pairs) {
            pairs <- required
            components <- .pms_components(X)
            found <- .pms_projection_flats(components,lev,freq)
        } else stops <- c(stops,"max_pairs")
    }
    if (!is.null(found)) {
        if (hi!=upper) .bad("Conflicting projection bounds.","INTERNAL_ERROR")
        lo <- hi
        flats <- found$flats
        dimensions <- found$dimensions
        complete <- TRUE
        examined <- 0L
        work <- 0
        proof <- c(proof,"projection_equality")
    } else if (d==1L) {
        flats <- as.list(which(freq==max(freq)))
        dimensions <- integer(length(flats))
        complete <- TRUE
        examined <- 0L
        work <- 0
        proof <- c(proof,"line_points")
    } else {
        ties <- .pms_ties(X,freq,geo,lo,hi,ctl)
        lo <- ties$lo
        hi <- ties$hi
        flats <- ties$flats
        dimensions <- ties$dimensions
        complete <- ties$complete
        examined <- ties$examined
        work <- ties$work
        stops <- c(stops,ties$stops)
        if (complete) proof <- c(proof,"all_ties")
    }
    known <- lo==hi
    witness <- list(sites=flats[[1L]],dimension=dimensions[1L])
    if (!known) {
        flats <- list()
        dimensions <- integer()
    }
    split <- strict <- gaussian <- reference <- FALSE
    reference_r <- character()
    basis <- list(status="inapplicable")
    balance <- NULL
    if (known && lo==half) {
        if (complete) {
            blocks <- .pms_split_blocks(flats,G)
            split <- length(blocks)>0L
            if (split) {
                components <- blocks
                proof <- c(proof,"split_flats")
                if (3L*length(blocks)>=d+3L) {
                    strict <- TRUE
                    proof <- c(proof,"component_count")
                }
                if (n<=ctl$max_basis && ctl$max_bits>0L) {
                    balance <- .pms_balance(X,freq,blocks,lev)
                    if (isTRUE(balance$strict)) {
                        strict <- TRUE
                        proof <- c(proof,"component_balance")
                    }
                }
            }
        }
        basis <- .pms_basis(X,freq,lev,ctl)
        if (basis$status %in% c("max_basis","max_bits")) stops <- c(stops,basis$status)
        if (basis$status=="certified") {
            gaussian <- strict <- TRUE
            proof <- c(proof,"balanced_basis")
        }
    }
    if (known && lo>half && length(components)) {
        r <- (lo+d*half-n*lev*half)/(1L-half/lo)
        if (all(r>=0L) && all(vapply(components,function(i) all(r[i]==r[i[1L]]),logical(1L)))) {
            if (sum(r*freq)!=n*lo) .bad("Invalid reference weights.","INTERNAL_ERROR")
            reference <- TRUE
            reference_r <- as.character(r)
            proof <- c(proof,"reference_components")
        }
    }
    list(guard=if (known) as.character(lo) else NA_character_,
         lower=as.character(lo),upper=as.character(hi),complete=complete,
         flats=flats,dimensions=dimensions,points_only=complete && all(dimensions==0L),
         split=split,strict=strict,gaussian=gaussian,reference=reference,
         components=components,reference_r=reference_r,proof=proof,stops=stops,
         certificate=list(projection_upper=as.character(upper),pairs=pairs,
                          examined=examined,work=work,lower_witness=witness,
                          balance=balance,basis=basis))
}
