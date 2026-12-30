# Guarded full domain. No checkpoint or numerical fit enters a proof.
.pms_caps <- c(max_flats=1000000L, max_work=1000000000L, max_windows=1000000L,
    max_pairs=1000000L, max_basis=1000L, max_prefix=1024L, max_direction=64L,
    max_centers=128L, max_moments=1024L, max_degree=64L, max_refine=4096L,
    max_bits=4194304L)

.pms_limits <- function(z) {
    if (typeof(z)!="list" || !identical(attributes(z),list(names=names(.pms_caps))))
        .bad("Invalid proof limits.")
    for (k in names(.pms_caps)) z[[k]] <- .fitpn_count(z[[k]],k,.pms_caps[[k]])
    z
}

.pms_assert <- function(ok) {
    if (!isTRUE(ok)) .bad("Inconsistent MLE evidence.","INTERNAL_ERROR")
}

.pms_sites <- function(X) {
    n <- nrow(X)
    ord <- do.call(order,c(lapply(seq_len(ncol(X)),function(i) X[,i]),list(method="radix")))
    first <- c(TRUE,rowSums(X[ord[-1L],,drop=FALSE]!=X[ord[-n],,drop=FALSE])>0L)
    id <- integer(n)
    id[ord] <- cumsum(first)
    w <- tabulate(id)
    g <- w[1L]
    for (v in unique(w)) {
        while (v>0L) {
            u <- g%%v
            g <- v
            v <- u
        }
    }
    list(x=unname(X[ord[first],,drop=FALSE]),site=id,counts=w,
         primitive=as.integer(w%/%g),replication=g)
}

.pms_empirical <- function(X,w) {
    q <- gmp::as.bigq
    n <- sum(w)
    d <- ncol(X)
    Z <- lapply(seq_len(d),function(k) q(X[,k]))
    mu <- lapply(Z,function(x) sum(x*w)/n)
    V <- Map("-",Z,mu)
    S <- lapply(seq_len(d),function(j)
        do.call(c,lapply(j:d,function(i) sum(V[[i]]*V[[j]]*w)/n)))
    scatter <- do.call(c,S)
    if (d==1L) {
        det <- scatter
        Q <- V[[1L]]^2L/(2L*det)
    } else {
        ix <- rep(seq_along(w),w)
        B <- .pna_scatter(lapply(Z,function(x) x[ix]))
        Q <- B$radii[!duplicated(ix)]
        det <- B$det
    }
    .pms_assert(det>0L && 2L*sum(Q*w)==n*d)
    list(mu=as.character(do.call(c,mu)),S=scatter,Q=Q,det=det)
}

.pms_moments <- function(A) {
    z <- gmp::as.bigq(1L)
    vapply(2:15,function(j) {
        z <<- z*(A+j-1L)/A
        as.character(z)
    },character(1L))
}

.pms_gaussian <- function(M,A,w) {
    q <- gmp::as.bigq
    n <- sum(w)
    G <- length(w)
    d <- length(M$mu)
    p <- q(d)/2L
    s <- p+A
    if (2L*A>=1L && A<=1L &&
        all(M$Q>=p/(2L*A) & 2L*M$Q<=2L*s-1L)) return("gaussian_radii")
    if (G==d+2L && all(w==w[1L])) {
        u <- min(G-1L-2L*M$Q)
        eta <- p/(2L*(1L+p))
        if (u>0L && n*(1L/u-1L)*(s+eta)<=eta^2L) return("one_relation")
    }
    character()
}

.pms_canonical <- function(sites,old,ctl) {
    id <- rep(seq_along(sites$primitive),sites$primitive)
    Y <- sites$x[id,,drop=FALSE]
    raw <- old$geometry
    W <- raw$witness
    ids <- sites$site
    W$basis <- match(ids[W$basis],id)
    W$rows <- which(id %in% ids[W$rows])
    W$count <- length(W$rows)
    raw$witness <- W
    raw$n <- length(id)
    same <- identical(unname(old$data),Y)
    current <- if (same || ncol(Y)==1L) raw else
        criticalGuardPN(Y,max_work=ctl$max_work,max_flats=ctl$max_flats)
    geo <- current
    if (raw$status=="computed" && current$status!="computed") geo <- raw
    q <- gmp::as.bigq
    if (q(raw$lower)>q(geo$lower)) geo <- raw
    geo$upper <- as.character(min(q(raw$upper),q(current$upper)))
    list(Y=Y,id=id,same=same,current=current,geo=geo,original=raw)
}

.pms_domain <- list(guard="critical_guard",shape="a>=A_X",
    families=c("Gaussian","Student","linked","beta","ordinary"),
    location="free",scatter="mean-one SPD, lower triangle by columns",
    moments=2:15)

.pms_base <- function(X,ctl,old,S) {
    structure(list(schema=1L,domain=.pms_domain,data=X,control=ctl,sites=S,
        guard=old$guard,guard_complete=old$geometry$status=="computed",
        guard_bounds=c(old$geometry$lower,old$geometry$upper),
        ties_complete=FALSE,points_only=NA,flats=list(),dimensions=integer(),
        attainment="unresolved",escape="unknown",student_escape="unknown",
        mle_set="unresolved",maximizers=NULL,coverage=character(),
        value=NULL,multiplicity=list(lower=0L,exact=NA_integer_,separation=NULL),
        excluded_families=character(),excluded_slices=character(),outer=NULL,
        student=NULL,cutoff=NULL,stops=character(),proof=list(limits=unlist(ctl),legacy=old)),
        class="PN_mle_set")
}

.pms_empty <- function(z,collapse) {
    z$attainment <- if (collapse) "unbounded" else "nonattained"
    z$escape <- if (collapse) "inapplicable" else "tie"
    z$student_escape <- if (collapse) "inapplicable" else "proved"
    z$mle_set <- "empty"
    z$maximizers <- list()
    z$multiplicity$exact <- 0L
    z$coverage <- z$excluded_families <- .pms_domain$families
    z$value <- list(nll_infimum=if (collapse) "-Inf" else "-log(B_St) + np log(2*pi)")
    z
}

.pms_geometry_proof <- function(z,M,ca,ctl) {
    Q <- gmp::as.bigq
    S <- z$sites
    z$proof$canonical <- ca$current
    G <- .pms_geometry(S$x,S$primitive,ca$geo,M$Q,ctl)
    z$proof$geometry <- G
    z$stops <- unique(c(z$stops,G$stops))
    lo <- max(Q(c(G$lower,ca$original$lower,ca$current$lower)))
    hi <- min(Q(c(G$upper,ca$original$upper,ca$current$upper)))
    .pms_assert(lo>0L && lo<=hi)
    z$guard_bounds <- as.character(c(lo,hi))
    if (lo<hi) {
        .pms_assert(is.na(G$guard) && !G$complete && !G$split && !G$gaussian)
        return(z)
    }
    z$guard_complete <- TRUE
    z$guard <- as.character(lo)
    if (!is.na(G$guard)) .pms_assert(G$guard==z$guard)
    z$ties_complete <- G$complete
    z$flats <- G$flats
    z$dimensions <- G$dimensions
    for (a in list(ca$original,ca$current)) if (a$lower==z$guard) {
        ids <- sort.int(unique(ca$id[a$witness$rows]))
        if (!any(vapply(z$flats,setequal,logical(1L),y=ids))) {
            .pms_assert(!G$complete)
            z$flats <- c(z$flats,list(ids))
            z$dimensions <- c(z$dimensions,a$witness$dimension)
        }
    }
    .pms_assert(length(z$flats)>0L)
    z$points_only <- if (any(z$dimensions>0L)) FALSE else
        if (G$complete || isTRUE(G$points_only) ||
            ca$original$reason=="point_cover" || ca$current$reason=="point_cover") TRUE else NA
    z
}

.pms_compute <- function(X,ctl,extended=FALSE,replay=FALSE,trial=NULL) {
    q <- gmp::as.bigq
    n <- nrow(X)
    d <- ncol(X)
    p <- q(d)/2L
    old <- attainmentPN(X,max_flats=ctl$max_flats,max_work=ctl$max_work,
                         max_windows=ctl$max_windows)
    S <- .pms_sites(X)
    z <- .pms_base(X,ctl,old,S)
    if (extended) z$schema <- 2L
    if (old$status=="unbounded") return(.pms_empty(z,TRUE))
    M <- .pms_empirical(S$x,S$primitive)
    ca <- .pms_canonical(S,old,ctl)
    limits <- c("flat_limit","work_limit","window_limit","product_limit","singular_window")
    stops <- c(old$reason,ca$current$reason)
    z$stops <- intersect(stops,limits)
    z <- .pms_geometry_proof(z,M,ca,ctl)
    if (!z$guard_complete) return(z)
    G <- z$proof$geometry
    A <- q(z$guard)
    s <- p+A
    moments <- .pms_moments(A)
    z$outer <- list(hull=S$x,Omega_upper=as.character((s/A)*M$S),
                    moments_lower=rep("1",14L),moments_upper=moments)
    z$proof$empirical <- list(mu=M$mu,S=as.character(M$S),
        det=as.character(M$det),Q=as.character(M$Q))

    # A complete proof that only points are tight enables the legacy
    # projection and cyclic bounds even if the old screen missed it.
    legacy <- old
    if (!ca$same || old$geometry$status!="computed" ||
        (d>1L && isTRUE(z$points_only) && old$reason=="no_certificate")) {
        a <- ca$geo
        a$status <- "computed"
        a$guard <- z$guard
        a$witness <- list(dimension=z$dimensions[1L],
                          rows=which(ca$id %in% z$flats[[1L]]))
        if (isTRUE(z$points_only)) a$reason <- "point_cover"
        legacy <- .pna_decide(ca$Y,a,ctl$max_windows)
        z$proof$normalized <- legacy
        z$stops <- union(z$stops,intersect(legacy$reason,limits))
    }
    codes <- unique(c(old$reason,legacy$reason,.pms_gaussian(M,A,S$primitive)))
    codim <- d-z$dimensions
    if (any(A*(A+1L)*codim^2L>=4L*p*s*s)) codes <- union(codes,"critical_codimension")
    z$proof$codes <- codes
    H <- .pms_rules(S$x,S$primitive,A,M$Q,z$flats,z$ties_complete,ctl)
    z$proof$rules <- H$proof
    z$cutoff <- H$proof$cutoff
    z$stops <- unique(c(z$stops,H$stops))
    gaussian <- G$gaussian || H$gaussian ||
        any(codes %in% c("gaussian_radii","one_relation","site_shell","symmetric_shell"))
    no <- H$nonattained || any(codes %in% c("critical_codimension","frequent_site",
                                           "site_threshold","symmetric_threshold"))
    strict <- gaussian || G$strict || H$strict ||
        any(codes %in% c("line_spacing","point_projection","line_derivative","gaussian_escape"))
    yes <- strict || G$split || old$status=="attained" || legacy$status=="attained"
    if (H$student_escape || d==1L) z$student_escape <- "proved"
    if (H$exclude_gaussian) z$excluded_families <- "Gaussian"
    if (H$exclude_student || (2L*A>1L && G$reference))
        z$excluded_families <- c(z$excluded_families,"Student")
    if (H$exclude_at_guard || (strict && 2L*A==1L && (G$split || "split_flats" %in% codes)))
        z$excluded_slices <- "Student at A_X"

    if (extended && d>=2L && !no && !gaussian) {
        if (!H$exclude_gaussian) {
            R <- .pms_radial(M$Q,A,p,ctl)
            z$stops <- union(z$stops,R$stop)
            if (!is.null(R$method)) {
                z$proof$radial <- R
                gaussian <- strict <- yes <- TRUE
            }
        }
        if (!yes) {
            B <- .pms_block(A,p,S$primitive,ctl)
            z$stops <- union(z$stops,B$stop)
            if (!is.null(B$numerator)) {
                z$proof$block <- B
                no <- TRUE
            }
        }
    }
    # Submodel evidence is deliberately separate from full-set transfer.
    line <- NULL
    if (d==1L) {
        line <- .pms_line(ca$Y[,1L],A,ctl,extended)
        z$proof$line <- line
        z$stops <- unique(c(z$stops,line$stops))
        z$student <- line$student
        if (line$student$status=="exact")
            z$student$winners <- lapply(line$student$winners,function(u) c(u,list(moments=moments)))
        no <- no || line$nonattained
        strict <- strict || line$strict
        yes <- yes || line$attained || strict
        if (extended && !no && !gaussian && !line$exact) {
            extra <- .pms_line4(S,M,ctl,replay,trial,search=!strict)
            z$proof$line4 <- extra$proof
            z$stops <- union(z$stops,extra$stops)
            if (extra$exclude_gaussian)
                z$excluded_families <- union(z$excluded_families,"Gaussian")
            if (extra$gaussian) gaussian <- TRUE
            if (extra$strict) strict <- yes <- TRUE
        }
        if (!is.null(line$separation)) z$multiplicity$separation <- line$separation
        if (line$student$status=="empty" || (strict && isFALSE(line$student$strict)))
            z$excluded_slices <- "Student at A_X"
        if (line$transfer) z$excluded_families <- union(z$excluded_families,
            setdiff(.pms_domain$families,"Student"))
    }
    .pms_assert(!(no && yes) && !(gaussian && ("Gaussian" %in% z$excluded_families ||
                isTRUE(line$exact) || isTRUE(line$lower>1L))))
    if (no) return(.pms_empty(z,FALSE))
    if (yes) {
        z$attainment <- "attained"
        z$multiplicity$lower <- max(1L,line$lower)
    }
    if (strict) z$escape <- "strict"
    if (gaussian) {
        z$maximizers <- list(list(family="Gaussian",mu=M$mu,Omega=as.character(M$S),
                                  moments=rep("1",14L)))
        z$value <- list(nll_min="np(1+log(2*pi)) + (n/2) log(det)",n=n,p=as.character(p),
                        det=as.character(M$det))
    } else if (isTRUE(line$exact)) {
        .pms_assert(line$transfer && yes && !length(z$excluded_slices) &&
                    !("Student" %in% z$excluded_families))
        if (!strict) {
            .pms_assert(isFALSE(line$student$strict))
            z$escape <- "tie"
        }
        z$maximizers <- z$student$winners
        z$value <- list(nll_min=paste("np log(2*pi) + (n/2) log(Omega) - n log(K_A/A^p)",
            "+ s sum_i log(1 + (x_i-mu)^2/(2 A Omega))"),
            n=n,p="1/2",s=as.character(s),A=z$guard,winner=1L)
    } else return(z)
    k <- length(z$maximizers)
    .pms_assert(k>=z$multiplicity$lower && k>0L && !anyDuplicated(z$maximizers))
    z$mle_set <- "exact"
    z$coverage <- .pms_domain$families
    z$excluded_families <- setdiff(z$coverage,z$maximizers[[1L]]$family)
    z$multiplicity$lower <- z$multiplicity$exact <- k
    z
}

mleSetPN <- function(x,...,max_flats=10000L,max_work=10000000L,max_windows=10000L,
    max_pairs=1000000L,max_basis=1000L,max_prefix=305L,max_direction=32L,
    max_centers=64L,max_moments=305L,max_degree=32L,max_refine=1024L,max_bits=2097152L) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(mleSetPN)),...length(),1L,
          c(max_flats=missing(max_flats),max_work=missing(max_work),
            max_windows=missing(max_windows),max_pairs=missing(max_pairs),
            max_basis=missing(max_basis),max_prefix=missing(max_prefix),
            max_direction=missing(max_direction),max_centers=missing(max_centers),
            max_moments=missing(max_moments),max_degree=missing(max_degree),
            max_refine=missing(max_refine),max_bits=missing(max_bits)))
    if (missing(x)) .bad("Supply the observations.")
    ctl <- .pms_limits(list(max_flats=max_flats,max_work=max_work,max_windows=max_windows,
        max_pairs=max_pairs,max_basis=max_basis,max_prefix=max_prefix,max_direction=max_direction,
        max_centers=max_centers,max_moments=max_moments,max_degree=max_degree,
        max_refine=max_refine,max_bits=max_bits))
    .pms_fibers(.pms_extend5(.pms_compute(.c32_data(x),ctl,extended=TRUE)))
}

print.PN_mle_set <- function(x,...) {
    cat("Guarded PN likelihood, proof version ",x$schema,"\n",sep="")
    if (x$guard_complete) cat("A_X = ",x$guard,", complete ties: ",x$ties_complete,"\n",sep="")
    cat("Attainment: ",x$attainment,", escape: ",x$escape,", set: ",x$mle_set,"\n",sep="")
    if (x$mle_set=="exact") cat(length(x$maximizers),x$maximizers[[1L]]$family,"law(s)\n")
    else if (x$multiplicity$lower>0L) cat("At least",x$multiplicity$lower,"law(s).\n")
    if (length(x$stops)) cat("Incomplete steps:",paste(x$stops,collapse=", "),"\n")
    invisible(x)
}
