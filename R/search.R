# Compare exact active values after reduction of valid aliases. Varying
# a may change a derived quantity such as b, even at fixed delta.
.sp_values <- function(law) {
    Q <- gmp::as.bigq
    out <- list(a=Q(law$a))
    if (law$family=="linked") out$c <- Q(law$weight)/out$a
    if (law$family=="ordinary") out$alpha <- Q(law$alpha)
    if (law$family %in% c("ordinary","beta")) out$delta <- Q(law$delta)
    out
}

.sp_plans <- function(m,law,scope,bounds,starts,auto) {
    if (m$family=="gaussian") .bad("Use fitPN for the Gaussian closed form.")
    out <- list(initial=m)
    if (is.null(starts)) return(out)
    if (!is.list(starts) || length(starts)+auto>63L)
        .bad("Use a named list with at most 64 starts in total.")
    keys <- .fields(starts)
    if (any(!nzchar(trimws(keys))) || any(keys=="initial" | grepl("^auto[0-9]+$",keys)))
        .bad("Blank, initial and auto-numbered names are reserved.")
    val <- .sp_values(law)
    fixed <- setdiff(names(val),names(bounds))
    for (key in keys) {
        z <- .resolve(starts[[key]],compact=TRUE)
        p <- z$record
        if (!identical(m$family,p$family) || !identical(m$d,p$d) ||
            !identical(m$variables,p$variables))
            .bad("Every start needs the same family, dimension and labels.")
        .fitpn_box(p,z$law,scope,bounds)
        v <- .sp_values(z$law)
        for (k in fixed) if (v[[k]]!=val[[k]])
            .bad(paste("Different fixed coordinate",k))
        out[[key]] <- p
    }
    out
}

# Farthest-first seeds in standardized coordinates. Sort first to resolve
# distance ties deterministically. Scale before subtracting to avoid
# overflow for data of opposite signs. Only proposals use these distances.
.sp_generate <- function(X,m,bounds,auto,expired=NULL) {
    d <- ncol(X)
    n <- nrow(X)
    X <- unname(X)
    plans <- setNames(vector("list",auto),paste0("auto",seq_len(auto)))
    idx <- do.call(order,c(lapply(seq_len(d),function(j) X[,j]),list(method="radix")))
    X <- X[idx,,drop=FALSE]
    scale <- vapply(seq_len(d),function(j) max(abs(X[,j])),0)
    if (any(scale==0)) return(plans)
    V <- sweep(X,2L,scale,"/")
    Z <- sweep(V,2L,colMeans(V),"-")
    sd <- sqrt(colMeans(Z^2))
    if (any(sd==0)) return(plans)
    Z <- sweep(Z,2L,sd,"/")
    dist <- rowSums(Z^2)
    for (i in seq_len(auto)) {
        if (!is.null(expired) && expired()) break
        j <- which.max(dist)
        if (dist[j]<=0) j <- 1L+floor(n*(i-1L)/auto)
        score <- rowSums(sweep(Z,2L,Z[j,],"-")^2)
        dist <- if (i==1L) score else pmin(dist,score)
        size <- min(n,max(d+1L,ceiling(n/if (i<=2L) 2 else 4)))
        if (d==1L && i==3L) {
            # Smallest integer mass strictly above the point-collapse
            # threshold. Search *nearby* points, never alter the data.
            a0 <- if ("a" %in% names(bounds)) gmp::as.bigq(bounds$a[1L]) else
                gmp::as.bigq(.resolve(m,compact=TRUE)$law$a)
            nu <- 2L*a0
            size <- max(2L,1L+as.integer(floor(n*nu/(1L+nu))))
            left <- seq_len(n-size+1L)
            widths <- V[left+size-1L,1L]-V[left,1L]
            j <- which.min(widths)
            rows <- j+seq_len(size)-1L
        } else rows <- order(score,method="radix")[seq_len(size)]
        block <- V[rows,,drop=FALSE]
        u <- colMeans(block)
        A <- sweep(sweep(block,2L,u,"-"),2L,scale,"*")/sqrt(size)
        S <- crossprod(A)
        sh <- if (.num(m$shape)) m$shape else as.list(m$shape)
        if (i>2L && length(bounds)) {
            # Cycle through the 2^k corners in a fixed order.
            for (h in seq_along(bounds)) {
                k <- names(bounds)[h]
                sh[[k]] <- bounds[[k]][1L+((i-3L)%/%(2^(h-1L)))%%2L]
            }
        }
        loc <- u*scale
        p <- .fitpn_spec(m,loc,S,sh)
        if (is.null(p)) {
            # A collapsed neighborhood can still suggest a useful center.
            p <- .fitpn_spec(m,X[j,],m$Omega,sh)
        }
        plans[i] <- list(p)
    }
    plans
}

.sp_rank <- function(fits) {
    n <- length(fits)
    tab <- data.frame(start=as.character(names(fits)),
        status=unname(vapply(fits,function(f) f$status,"")),
        reason=unname(vapply(fits,function(f) f$reason,"")),
        nll=rep(NA_real_,n),abs_error=rep(NA_real_,n),lower=rep(NA_character_,n),
        upper=rep(NA_character_,n),comparison=rep("unresolved",n),stringsAsFactors=FALSE)
    ok <- which(tab$status=="candidate")
    selected <- NULL
    strict <- FALSE
    result <- "no_candidate"
    if (length(ok)) {
        cols <- c("nll","abs_error","lower","upper")
        for (k in ok) {
            f <- fits[[k]]
            stopifnot(identical(f$evaluation$status,"certified"),
                      identical(attr(f$evaluation,"model"),f$model))
            tab[k,cols] <- f$trace[nrow(f$trace),cols,drop=FALSE]
        }
        lo <- gmp::as.bigq(tab$lower[ok])
        hi <- gmp::as.bigq(tab$upper[ok])
        stopifnot(all(lo<=hi))
        j <- which(hi==min(hi))[1L]
        worse <- lo>hi[j]
        tab$comparison[ok] <- ifelse(worse,"strictly_worse","overlap")
        tab$comparison[ok[j]] <- "selected"
        selected <- tab$start[ok[j]]
        strict <- n>1L && length(ok)==n && all(worse[-j])
        result <- if (length(ok)<n) "partial" else if (n==1L) "single" else
            if (strict) "strict" else "overlap"
    }
    list(comparison=tab,ranking=result,selected=selected,
         strict_best_among_returned_points=strict)
}

# Both policies admit the same starts. They differ in how they spend
# evaluations and which candidate they protect when intervals overlap.
.sp_setup <- function(x,model,scope,bounds,max_iter,max_flats,rel_tol,tol,starts,auto,polish) {
    auto <- .fitpn_count(auto,"auto",63L)
    polish <- .fitpn_count(polish,"polish",20L)
    ctx <- .fitpn_setup(x,model,scope,bounds,max_iter,max_flats,rel_tol,tol,
                        multi=TRUE,starts=starts,auto=auto)
    ctx$auto <- auto
    ctx$polish <- polish
    ctx
}

.sp_result <- function(out,rank,fits) {
    state <- out$existence$status
    win <- if (!is.null(rank$selected)) fits[[rank$selected]]
    status <- if (state!="attained") state else if (is.null(win)) "unresolved" else "candidate"
    c(out,rank,list(status=status,model=win$model,evaluation=win$evaluation,
                    optimality=win$optimality,fits=fits))
}

searchPN <- function(x,model,...,scope="fixed",bounds=NULL,starts=NULL,
                     auto=4L,max_iter=50L,max_flats=10000L,rel_tol=1e-8,
                     tol="1e-10",polish=3L,finish=NULL) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
        names(formals(searchPN)),...length(),2L,
        c(scope=missing(scope),bounds=missing(bounds),starts=missing(starts),
          auto=missing(auto),max_iter=missing(max_iter),max_flats=missing(max_flats),
          rel_tol=missing(rel_tol),tol=missing(tol),polish=missing(polish),
          finish=missing(finish)))
    if (missing(x) || missing(model)) .bad("Supply x and model.")
    opt <- .fn_options(finish)
    ctx <- .sp_setup(x,model,scope,bounds,max_iter,max_flats,rel_tol,tol,starts,auto,polish)
    auto <- ctx$auto
    polish <- ctx$polish
    .fitpn_cached(ctx,{
        out <- ctx$out
        X <- ctx$X
        fits <- list()
        state <- out$existence$status
        if (state=="attained") {
            plans <- ctx$plans
            if (auto>0L) plans <- c(plans,.sp_generate(X,out$start,out$bounds,auto))
            fits <- lapply(plans,function(p) {
                info <- out
                if (is.null(p)) {
                    info["start"] <- list(NULL)
                    return(c(info,.ap_blank("unresolved")))
                }
                info$start <- p
                z <- .fitpn_search(X,.fitpn_labels(p,X),out$bounds,ctx$max_iter,rel_tol,ctx$batch)
                if (z$status=="candidate") z <- .sp_refine(X,z,out$bounds,ctx$batch,polish)
                c(info,z)
            })
        }
        rank <- .sp_rank(fits)
        result <- .sp_result(out,rank,fits)
        if (!is.null(opt)) result$finish <- .fn_finish(ctx,result,opt)
        result
    })
}
