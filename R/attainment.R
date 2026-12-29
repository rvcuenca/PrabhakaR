
.pna_decide <- function(x,geometry,max_windows) {
    Q <- gmp::as.bigq
    n <- nrow(x)
    d <- ncol(x)
    windows <- 0L
    answer <- function(status,reason,evidence=NULL)
        list(status=status,reason=reason,evidence=evidence,windows=windows)
    if (geometry$status=="nonspanning")
        return(answer("unbounded","rank_deficient",geometry$witness))
    if (geometry$status!="computed")
        return(answer("unresolved",geometry$reason))
    A <- Q(geometry$guard)
    p <- Q(d)/2L
    s <- A+p
    half <- Q(1L)/2L
    j <- d-geometry$witness$dimension
    if (A*(A+1L)*j*j>=4L*p*s*s)
        return(answer("nonattained","critical_codimension",geometry$witness))

    ord <- do.call(order,c(lapply(seq_len(d),function(i) x[,i]),list(method="radix")))
    change <- c(TRUE,rowSums(x[ord[-1L],,drop=FALSE]!=x[ord[-n],,drop=FALSE])>0L)
    sites <- integer(n)
    sites[ord] <- cumsum(change)
    freq <- tabulate(sites)
    first <- ord[change]
    m <- max(freq)
    N <- n-m
    centers <- first[freq==m]
    point <- d*m==2L*A*N
    Z <- lapply(seq_len(d),function(i) Q(x[,i]))
    S <- NULL
    scatter <- function() {
        if (is.null(S)) S <<- .pna_scatter(Z)
        S
    }
    if (point) {
        if (2L*A>=3L)
            return(answer("nonattained","frequent_site",list(row=centers[1L],count=m)))
        if (A>=1L && d<=4L) {
            z <- .pna_cuts[d+8L,]
            if (m*z[4L]>=n*z[3L])
                return(answer("nonattained","site_threshold",
                              list(row=centers[1L],count=m,cut=z[3:4])))
            if (m*z[2L]<=n*z[1L]) {
                S <- scatter()
                for (i in centers) {
                    off <- sites!=sites[i]
                    if (S$radii[i]!=p/(2L*A) || any(S$radii[off]!=s-half)) next
                    cross <- Reduce("+",lapply(seq_len(d),function(k)
                        S$V[[k]][off]*S$V[[k]][i]/S$norm[[k]]))
                    if (all(cross== -1L))
                        return(answer("attained","site_shell",list(row=i,count=m,cut=z[1:2])))
                }
            }
        }
        if (A>=half) {
            # Central reflection reverses lexicographic order, including ties.
            for (i in centers) {
                if (!all(vapply(Z,function(v) sum(v)==n*v[i],logical(1L)))) next
                if (!all(vapply(Z,function(v)
                    all(v[ord]+v[rev(ord)]==2L*v[i]),logical(1L)))) next
                z <- .pna_cuts[d,]
                if (m*z[4L]>=n*z[3L])
                    return(answer("nonattained","symmetric_threshold",
                                  list(row=i,count=m,cut=z[3:4])))
                if (m*z[2L]<=n*z[1L] && all(scatter()$radii[sites!=sites[i]]==s))
                    return(answer("attained","symmetric_shell",list(row=i,count=m,cut=z[1:2])))
            }
        }
    }
    if (A>=half && A<=1L) {
        y <- scatter()$radii
        if (all(y>=p/(2L*A) & y<=s-half))
            return(answer("attained","gaussian_radii",
                          list(range=c(as.character(min(y)),as.character(max(y))))))
    }
    if (A==half && .pna_split(x[first,,drop=FALSE],freq))
        return(answer("attained","split_flats",list(sites=length(first))))
    if (length(first)==d+2L && all(freq==m)) {
        G <- d+2L
        eta <- p/(2L*(1L+p))
        prob <- 1L-(1L+2L*scatter()$radii[first])/G
        if (min(prob)>0L) {
            cost <- Q(n)/2L*(1L/(G*min(prob))-1L)
            if (cost<=eta^2L/(2L*(s+eta)))
                return(answer("attained","one_relation",list(cost=as.character(cost))))
        }
    }
    if (!point || (geometry$reason!="point_cover" && !.pna_points_only(x,m)))
        return(answer("unresolved","no_certificate"))
    # e < 11/4. The univariate gap bound needs no per-site enumeration.
    if (d==1L && .pna_gap(Z[[1L]][ord],m,scatter()$det*.pna_K2(A,d)*Q(11L)/2L))
        return(answer("attained","line_spacing",list(count=m)))

    needed <- N*length(centers)
    if (needed>max_windows)
        return(answer("unresolved","window_limit",list(required=needed)))
    projection <- .pna_projections(Z,sites,centers)
    if (!is.null(projection))
        return(answer("attained","point_projection",projection))

    # Charge one batch of N windows per attempted point. A successful
    # comparison must bound every point that can realize the escape.
    best <- NULL
    for (i in centers) {
        delta <- .pna_cycle(x,i,which(sites!=sites[i]),Z)
        windows <- windows+N
        if (is.null(delta)) return(answer("unresolved","product_limit"))
        if (delta==0L) return(answer("unresolved","singular_window"))
        if (is.null(best) || delta<best) {
            best <- delta
            active <- i
        }
    }
    if (d==1L) {
        t <- 1L/(Z[[1L]][sites!=sites[active]]-Z[[1L]][active])
        if (.pna_bits(t)<=65536 && sum(t)^2L>m*sum(t*t))
            return(answer("attained","line_derivative",list(row=active,count=m)))
    }
    S <- scatter()
    bound <- S$det*.pna_K2(A,d)*(Q(11L)/2L)^d
    if (N*.pna_bits(bound)<=2^21 && best>=bound^N)
        return(answer("attained","gaussian_escape",list(row=active,count=m)))
    # Student precision with shape A and scatter S/f. The normalizing
    # gamma ratio cancels. Smaller scatters help on clustered samples.
    for (f in c(1L,16L,256L)) {
        v <- S$det*(2L*A/f)^d
        t <- 1L+f*S$radii/A
        if (N*.pna_bits(v)+d*.pna_bits(t)>2^21)
            return(answer("unresolved","product_limit"))
        if (best>=v^N*prod(t)^d)
            return(answer("attained","student_escape",list(row=active,count=m,factor=f)))
    }
    answer("unresolved","no_certificate")
}

attainmentPN <- function(x,...,max_flats=10000L,max_work=10000000L,max_windows=10000L) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(attainmentPN)),...length(),1L,
          c(max_flats=missing(max_flats),max_work=missing(max_work),
            max_windows=missing(max_windows)))
    if (missing(x)) .bad("Supply the observations.")
    X <- .c32_data(x)
    max_windows <- .fitpn_count(max_windows,"max_windows",1000000L)
    geo <- criticalGuardPN(X,max_flats=max_flats,max_work=max_work)
    decision <- .pna_decide(unname(X),geo,max_windows)
    structure(c(list(schema=1L,domain="critical_guard",guard=geo$guard),
                decision,list(max_windows=max_windows,geometry=geo,data=X)),
              class="PN_attainment")
}

verifyAttainmentPN <- function(x,certificate,...) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(verifyAttainmentPN)),...length(),2L)
    if (missing(x) || missing(certificate)) .bad("Supply observations and a certificate.")
    X <- .c32_data(x)
    if (!identical(class(certificate),"PN_attainment") || !is.list(certificate))
        return(FALSE)
    z <- unclass(certificate)
    if (!identical(z[["data"]],X) || !identical(z[["schema"]],1L) ||
        identical(z[["status"]],"unresolved")) return(FALSE)
    tryCatch({
        g <- z[["geometry"]]
        identical(certificate,attainmentPN(X,max_flats=g[["max_flats"]],
            max_work=g[["max_work"]],max_windows=z[["max_windows"]]))
    },error=function(e) FALSE)
}

print.PN_attainment <- function(x,...) {
    cat("PN likelihood at the critical guard\n")
    if (!is.na(x$guard)) cat("A_X = ",x$guard,"\n",sep="")
    cat(switch(x$status,
        attained="A finite global MLE exists.",
        nonattained="The likelihood supremum is finite and unattained.",
        unbounded="No finite guard prevents Gaussian scatter collapse.",
        unresolved="No attainment decision.")," (",x$reason,")\n",sep="")
    invisible(x)
}
