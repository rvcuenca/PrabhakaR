# Guard of the represented sample. No calls to a likelihood evaluator.
criticalGuardPN <- function(x,...,max_flats=10000L,max_work=10000000L) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(criticalGuardPN)),...length(),1L,
          c(max_flats=missing(max_flats),max_work=missing(max_work)))
    if (missing(x)) .bad("Supply the observations.")
    X <- unname(.c32_data(x))
    max_flats <- .fitpn_count(max_flats,"max_flats",1000000L)
    max_work <- .fitpn_count(max_work,"max_work",1000000000L)
    n <- nrow(X)
    d <- ncol(X)
    basis <- .pn_affine_basis(X)
    rank <- length(basis)-1L
    examined <- 0L
    work <- 0
    witness <- function(B,I)
        list(dimension=length(B)-1L,count=length(I),basis=B,rows=I)
    result <- function(status,reason,W,lo=NULL,hi=NULL) {
        computed <- status=="computed"
        lower <- if (is.null(lo)) NA_character_ else as.character(lo)
        upper <- if (is.null(hi)) NA_character_ else as.character(hi)
        # Compare with the existing restricted search's lower endpoint.
        restricted <- if (rank<d || 2L*lo>1L) "unbounded" else
            if (2L*hi<1L) "strict" else if (computed) "critical" else "undetermined"
        structure(list(status=status,reason=reason,complete=status!="unresolved",
                       n=n,d=d,affine_rank=rank,
                       guard=if (computed) lower else NA_character_,
                       lower=lower,upper=upper,witness=W,restricted=restricted,
                       examined=examined,work_units=work,
                       max_flats=max_flats,max_work=max_work),class="PN_guard")
    }
    if (rank<d)
        return(result("nonspanning","rank_deficient",witness(basis,seq_len(n))))

    # Sites in order of first occurrence. Never use formatted coordinates
    # as keys. A point gives a positive starting bound, exact for d = 1.
    ord <- do.call(order,c(lapply(seq_len(d),function(j) X[,j]),list(method="radix")))
    change <- c(TRUE,rowSums(X[ord[-1L],,drop=FALSE]!=X[ord[-n],,drop=FALSE])>0L)
    site <- integer(n)
    site[ord] <- cumsum(change)
    B <- which(!duplicated(site))
    m <- tabulate(site)
    i <- which.max(m)
    best <- witness(ord[change][i],which(site==i))
    threshold <- function(r,m) gmp::as.bigq(d*m-n*r)/(2L*(n-m))
    lo <- threshold(0L,m[i])
    if (d==1L) return(result("computed","point",best,lo,lo))

    # First bound distinct sites on each flat, then account for the
    # largest possible multiplicities, including those outside the flat.
    G <- length(B)
    if (G>=max(16L,2L*d+1L)) {
        r <- seq_len(d-1L)
        k <- ((G-1L)*r+d-1L)%/%d
        mass <- cumsum(sort.int(m,decreasing=TRUE))[k]
        if (all(d*(mass-m[i])<r*(n-m[i])) &&
            .pn_point_cover(X[B,,drop=FALSE]))
            return(result("computed","point_cover",best,lo,lo))
    }

    # An r-flat leaves at least d-r observations outside. Tighter
    # ceilings use the same exact block certificates as fitPN().
    r <- seq_len(d-1L)
    cap <- n-d+(seq_len(d)-1L)
    if (.pn_flat_cyclic(X))
        cap <- pmin(cap,(n*seq_len(d))%/%(d+2L))
    else cap <- .pn_flat_bounds(X,cap)
    ceilings <- threshold(r,cap[-1L])
    need <- r[ceilings>lo]
    if (!length(need)) return(result("computed","point",best,lo,lo))

    # A prefix of k independent sites spans a (k-1)-flat. In the quotient,
    # each projective ray gives its entire k-flat extension. Visit only
    # increasing representatives. Every flat spanned by rows is reached
    # along its greedy basis unless that dimension is already bounded.
    Z <- lapply(seq_len(d),function(j) gmp::as.bigq(X[,j]))
    visit <- function(prefix,inside,V) {
        k <- length(prefix)
        if (examined>=max_flats) return("flat_limit")
        cost <- as.double(n)*(d-k+1L)*k*k
        if (work+cost>max_work) return("work_limit")
        examined <<- examined+1L
        work <<- work+cost
        i <- prefix[k]
        if (k==1L) {
            V <- lapply(V,function(v) v-v[i])
        } else {
            pivot <- which(vapply(V,function(v) v[i]!=0L,logical(1L)))[1L]
            u <- V[[pivot]]
            V <- lapply(V[-pivot],function(v) v-u*(v[i]/u[i]))
        }
        outside <- which(!inside)
        g <- .pn_flat_rays(V,outside)
        first <- outside[!duplicated(g)]
        if (k %in% need) {
            mass <- sum(inside)+tabulate(g,length(first))
            j <- which.max(mass)
            value <- threshold(k,mass[j])
            if (value>lo) {
                lo <<- value
                best <<- witness(c(prefix,first[j]),sort.int(c(which(inside),outside[g==j])))
                need <<- r[ceilings>lo]
            }
        }
        for (j in which(first>i)) {
            if (!length(need) || k>=max(need)) break
            cover <- inside
            cover[outside[g==j]] <- TRUE
            stop_code <- visit(c(prefix,first[j]),cover,V)
            if (!is.null(stop_code)) return(stop_code)
        }
        NULL
    }
    for (i in B) {
        if (!length(need)) break
        code <- visit(i,site==site[i],Z)
        if (!is.null(code)) {
            hi <- lo
            for (j in need) if (ceilings[j]>hi) hi <- ceilings[j]
            return(result("unresolved",code,best,lo,hi))
        }
    }
    result("computed","flat_search",best,lo,lo)
}

print.PN_guard <- function(x,...) {
    cat("PN critical guard: ",x$status," (",x$reason,")\n",sep="")
    if (x$status=="computed") cat("A_X = ",x$guard,"\n",sep="")
    if (x$status=="unresolved")
        cat("Bounds on A_X: [",x$lower,", ",x$upper,"]\n",sep="")
    if (x$status=="nonspanning") cat("No finite guard. Gaussian scatter can collapse.\n")
    cat(sprintf("Affine rank %d of %d. Witness with %d of %d rows in dimension %d.\n",
                x$affine_rank,x$d,x$witness$count,x$n,x$witness$dimension))
    cat("Restricted geometry at a = 1/2: ",x$restricted,"\n",sep="")
    if (x$status!="nonspanning") cat("Attainment at the critical guard is undecided by this diagnostic.\n")
    invisible(x)
}
