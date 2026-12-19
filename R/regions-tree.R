# A closed OUTER cover of shapes in a recorded prototype search. The public
# caller checks the certificate. This is a read-only query, never a pruning
# decision for a later search. All scalar tests use the stored binary values.
.tree_region_gap <- function(gap) {
    if (!.exact(gap) || length(gap)!=1L) .bad("Expected a single nonnegative gap.")
    if (is.character(gap)) {
        if (nchar(gap,type="bytes")>400L ||
            !grepl("\\A[0-9]+(?:[.][0-9]+|/[1-9][0-9]*)?\\z",gap,perl=TRUE,useBytes=TRUE))
            .bad("Supply an unsigned decimal or a nonnegative fraction with positive denominator.")
        v <- strsplit(gap,".",fixed=TRUE)[[1L]]
        if (length(v)==2L)
            gap <- paste0(v[1L],v[2L],"/1",strrep("0",nchar(v[2L])))
        # A leading zero can make the GMP parser treat an integer as octal.
        gap <- sub("^0+(?=[0-9])","",gap,perl=TRUE)
    }
    g <- gmp::as.bigq(unname(gap))
    if (is.na(g) || g<0L) .bad("The gap must be nonnegative.")
    g
}

.tree_qmax <- function(x,y) {
    i <- x<y
    if (any(i)) x[i] <- y[i]
    x
}

# At fixed alpha, max(1/32,r_lo*alpha) must be no larger than every
# active upper bound 32, r_hi*alpha and (g+1)*alpha-1. The h cut is
# already in r_hi. Project these pairwise linear inequalities exactly,
# retaining shared faces, singleton intervals and degenerate intersections.
.tree_region_clip <- function(d) {
    q <- gmp::as.bigq
    possible <- d$r_hi>=d$r_lo & (d$g<0 | q(d$r_lo)<q(d$g)+1L)
    d <- d[possible,,drop=FALSE]
    if (!nrow(d)) {
        d$alpha_lo <- d$alpha_hi <- character()
        return(d)
    }
    lo <- .tree_qmax(q(d$alpha_lo),q(1/32)/q(d$r_hi))
    hi <- -.tree_qmax(-q(d$alpha_hi),q(-32)/q(d$r_lo))
    i <- which(d$g>=0)
    if (length(i)) {
        slope <- q(d$g[i])+1L
        lo[i] <- .tree_qmax(lo[i],q(33/32)/slope)
        lo[i] <- .tree_qmax(lo[i],q(1)/(slope-q(d$r_lo[i])))
    }
    d$alpha_lo <- as.character(lo)
    d$alpha_hi <- as.character(hi)
    d[lo<=hi,,drop=FALSE]
}

.tree_regions <- function(z,gap) {
    q <- gmp::as.bigq
    e <- .tree_region_gap(gap)
    ties <- e==0L
    threshold <- q(z$upper)-e
    keep <- function(x) if (ties) q(x)<=threshold else q(x)<threshold
    f <- z$proof$family_lower[.families]
    s <- as.data.frame(z$proof$cover)
    if (any(!is.finite(f)) || !is.finite(z$upper) || min(f)!=z$lower ||
        z$lower>z$upper || nrow(s)!=96L ||
        !all(c("a_min","a_max","all_shapes_above","ordinary","beta","h","h_floor",
               "g","g_floor") %in% names(s)) || any(!is.finite(as.matrix(s))) ||
        any(s$a_min>=s$a_max) || s$a_min[1L]!=.5 || s$a_max[96L]!=32 ||
        any(s$a_min[-1L]!=s$a_max[-96L])) .bad("Invalid prototype bounds.")
    s$slab <- seq_len(nrow(s))
    s$h_active <- s$h>=0 & !keep(s$h_floor)
    s$g_active <- s$g>=0 & !keep(s$g_floor)
    h <- ifelse(s$h_active,s$h,256)
    g <- ifelse(s$g_active,s$g,-1)
    family_ok <- setNames(keep(f),.families)
    gaussian <- family_ok[["gaussian"]]
    first <- data.frame(family="gaussian",leaf=0,lower=f[["gaussian"]],slabs=0L,
                        candidates=as.integer(gaussian),pieces=as.integer(gaussian),
                        reason=if (gaussian) "retained" else "family_floor")
    project <- function(fam) {
        m <- z$proof$trees[[fam]]$nodes
        if (!is.matrix(m) || !any(m[,"leaf"]==1L)) .bad("Missing certificate leaves.")
        v <- as.data.frame(m[m[,"leaf"]==1L,,drop=FALSE])
        n <- nrow(v)
        floor <- pmax(v$lower,f[[fam]])
        # Find all closed slab intersections without a leaves x slabs array.
        left <- findInterval(v$a_lo,s$a_max,left.open=TRUE)+1L
        width <- findInterval(v$a_hi,s$a_min)-left+1L
        if (any(width<1L)) .bad("Leaf outside the prototype.")
        alive <- keep(floor)
        rows <- which(alive)
        i <- rep.int(rows,width[rows])
        j <- sequence(width[rows],from=left[rows])
        base <- s$all_shapes_above
        if (fam %in% c("ordinary","beta")) base <- pmax(base,s[[fam]])
        valid <- keep(base)[j]
        i <- i[valid]
        j <- j[valid]
        candidates <- tabulate(i,nbins=n)
        d <- data.frame(leaf=v$id[i],slab=j,a_lo=pmax(v$a_lo[i],s$a_min[j]),
                        a_hi=pmin(v$a_hi[i],s$a_max[j]),lower=pmax(floor[i],base[j]))
        if (fam=="linked") {
            d$ac_lo <- v$y_lo[i]
            d$ac_hi <- v$y_hi[i]
        } else if (fam=="beta") {
            # PRUNE.md, (2) at alpha=1. Either mandatory factor applies
            # as soon as delta reaches its own nonnegative cut.
            d$delta_lo <- v$y_lo[i]
            d$delta_hi <- pmin(v$y_hi[i],h[j],ifelse(g[j]>=0,g[j],32))
            d <- d[d$delta_lo<=d$delta_hi,,drop=FALSE]
        } else if (fam=="ordinary") {
            d$r_lo <- v$r_lo[i]
            d$r_hi <- pmin(v$r_hi[i],h[j])
            d$g <- g[j]
            d$alpha_lo <- v$alpha_lo[i]
            d$alpha_hi <- v$alpha_hi[i]
            d <- .tree_region_clip(d)
        }
        d <- d[order(d$lower,d$leaf,d$slab),,drop=FALSE]
        rownames(d) <- NULL
        count <- tabulate(match(d$leaf,v$id),nbins=n)
        why <- rep("retained",n)
        why[count==0L] <- "empty_intersection"
        why[candidates==0L] <- "slab_floor"
        why[!alive] <- "leaf_floor"
        if (!family_ok[[fam]]) why[] <- "family_floor"
        ledger <- data.frame(family=fam,leaf=v$id,lower=floor,slabs=width,
                             candidates=candidates,pieces=count,reason=why)
        list(pieces=d,ledger=ledger)
    }
    parts <- lapply(setNames(.families[-1L],.families[-1L]),project)
    sheets <- c(list(gaussian=first),lapply(parts,`[[`,"ledger"))
    ledger <- do.call(rbind,unname(sheets))
    rownames(ledger) <- NULL
    families <- data.frame(family=.families,lower=unname(f),
        leaves=unname(vapply(sheets,nrow,integer(1L))),
        retained_leaves=unname(vapply(sheets,function(a) sum(a$pieces>0L),integer(1L))),
        pieces=unname(vapply(sheets,function(a) sum(a$pieces),integer(1L))))
    families$retain <- families$pieces>0L
    if (ties && !any(families$retain))
        .bad("The recorded bounds exclude the incumbent.","INTERNAL_ERROR")
    c(list(gap=as.character(e),upper=z$upper,threshold=as.character(threshold),
           families=families,gaussian=gaussian),
      lapply(parts,`[[`,"pieces"),list(ledger=ledger,cuts=s,weights=z$proof$weights,
                                    geometry=.tree_geometry(z)))
}

# Exact images of the universal stationary weight box. See tree-geometry.md.
.tree_geometry <- function(z) {
    q <- gmp::as.bigq
    X <- z$proof$data
    n <- nrow(X)
    d <- ncol(X)
    W <- z$proof$weights
    L <- q(W[,1L])
    H <- q(W[,2L])
    h <- H-L
    cols <- lapply(seq_len(d),function(j) q(X[,j]))
    mu <- matrix("",d,2L,dimnames=list(colnames(X),c("lower","upper")))
    for (j in seq_len(d)) {
        x <- cols[[j]]
        i <- order(X[,j])
        dx <- cumsum((x*h)[i])
        dw <- cumsum(h[i])
        mu[j,1L] <- as.character(min((sum(x*L)+dx)/(sum(L)+dw)))
        mu[j,2L] <- as.character(max((sum(x*H)-dx)/(sum(H)-dw)))
    }
    scatter <- function(w) {
        s <- sum(w)
        xs <- lapply(cols,function(x) x*w)
        m <- lapply(xs,sum)
        out <- matrix("",d,d,dimnames=list(colnames(X),colnames(X)))
        for (j in seq_len(d)) for (k in seq_len(j))
            out[j,k] <- out[k,j] <- as.character((sum(xs[[j]]*cols[[k]])-m[[j]]*m[[k]]/s)/n)
        out
    }
    list(mu=mu,Omega_lower=scatter(L),Omega_upper=scatter(H))
}
