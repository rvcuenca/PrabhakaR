# A direction is a tangent vector in the canonical family chart. Never
# re-order or partially match labels, or promote a decimal string to double.
.nll_directions <- function(x, coord) {
    if (is.object(x) || !(typeof(x) %in% c("integer","double","character")))
        .bad("Use a plain direction vector or matrix.")
    if (is.null(dim(x))) {
        if (!identical(names(x),coord)) .bad("Direction names must equal coordinate_names in order.")
        x <- matrix(x,ncol=1L,dimnames=list(coord,NULL))
    }
    if (!is.matrix(x) || !ncol(x) || !identical(rownames(x),coord))
        .bad("Supply ordered coordinate_names as direction row names.")
    if (ncol(x)>64L) .bad("At most 64 directions per call.","RESOURCE_EXHAUSTED")
    .labels(colnames(x))
    if (anyNA(x) || (!is.character(x) && any(!is.finite(x))))
        .bad("Nonfinite direction.")
    if (is.character(x) && any(nchar(x,type="bytes")>392L))
        .bad("Direction text exceeds the input budget.","RESOURCE_EXHAUSTED")
    x
}

.nll_corrupt <- function() .bad("Inconsistent derivative receipt.","INTERNAL_ERROR")

# Independently reconstruct the complete signed dyadic payload. The chunk
# size limits the memory needed for exact GMP comparisons with large powers.
.nll_read_mpfr <- function(raw,bits) {
    raw <- as.vector(raw)
    if (any(!grepl("^(0|-?1[01]*@-?[0-9]+)$",raw)) ||
        any(nchar(raw,type="bytes")>bits+24L)) .nll_corrupt()
    text <- raw
    text[raw=="0"] <- "0@0"
    e <- suppressWarnings(as.integer(sub(".*@","",text)))
    if (anyNA(e) || any(e < -262144L | e > 262144L))
        .bad("Derivative readback exponent exceeds its budget.","UNRESOLVED")
    mantissa <- sub("@.*","",text)
    if (any(nchar(sub("^-","",mantissa))>bits+8L)) .nll_corrupt()
    mp <- shape_jet_mpfr(raw,bits)
    for (i in seq.int(1L,length(raw),by=512L)) {
        j <- i:min(length(raw),i+511L)
        z <- gmp::as.bigz(paste0("0b",sub("^-","",mantissa[j])))
        neg <- startsWith(mantissa[j],"-")
        if (any(neg)) z[neg] <- -z[neg]
        q <- gmp::as.bigq(z)*gmp::as.bigq(2L)^e[j]
        if (!isTRUE(all(.pcm_mpfr_as_bigq(mp[j],362160L)==q)))
            .bad("MPFR readback changed a derivative component.","UNRESOLVED")
    }
    mp
}

.nll_jet_values <- function(a,spec,coords,dirs,tolerance) {
    k <- length(coords)
    layout <- list(nll=NULL,gradient=NULL)
    if (spec$dense) layout$hessian <- c(k,k)
    if (!is.null(dirs)) layout$hvp <- c(k,ncol(dirs))
    routes <- switch(spec$stratum,
        gaussian="gaussian",student="student_gamma",linked="linked_gamma_mixture",
        c("direct_moments","fused_moment_series","fused_mellin",
          "recovered_derivative_residues","shifted_mellin_residues",
          if (spec$stratum=="beta") c("beta_integer_moments","recovered_derivative_kummer")))
    if (spec$stratum=="beta" && isTRUE(spec$fast_derivatives) && isTRUE(spec$recover) &&
        spec$order %in% 1:2 && identical(spec$shape_chart,"intrinsic") &&
        identical(spec$geometry_input,"scatter") && is.null(spec[["upper"]]))
        routes <- c(routes,"beta_kummer_series","beta_early_residues")
    if (spec$stratum=="ordinary" && isTRUE(spec$fast_derivatives))
        routes <- c(routes,"derivative_series","guarded_derivative_series",
                    "recovered_derivative_series","recovered_unrotated_residues")
    extended <- identical(spec$mellin_nodes,8192L) && !spec$binary64 &&
        spec$stratum=="ordinary" && isTRUE(spec$fast_derivatives) && spec$d<=16L
    if (extended) routes <- c(routes,"recovered_derivative_mellin")
    if (!is.integer(a$bits) || length(a$bits)!=1L || is.na(a$bits) ||
        a$bits<spec$start || a$bits>spec$max_bits ||
        (a$bits!=spec$max_bits && (a$bits-spec$start)%%spec$step!=0L) ||
        !identical(names(a$value),names(layout)) ||
        !identical(names(a$abs_error),names(layout)) ||
        !is.character(a$method) || length(a$method)!=spec$n ||
        anyNA(a$method) || any(!a$method %in% routes) ||
        !is.integer(a$terms) || length(a$terms)!=spec$n ||
        anyNA(a$terms) || any(a$terms<0L | a$terms>ifelse(a$method=="recovered_derivative_kummer",24576L,
            ifelse(a$method=="recovered_derivative_mellin",8192L,spec$max_terms))) ||
        any(a$method=="recovered_derivative_mellin" &
            (a$terms<=4096L | a$bits<320L | a$bits>640L)) ||
        any(a$terms[a$method %in% c("gaussian","student_gamma","linked_gamma_mixture",
                                    "beta_integer_moments")]!=0L)) .nll_corrupt()
    # The positive beta series tests its tail only at multiples of 64.
    beta <- a$method=="beta_kummer_series"
    if (any(beta) && (a$bits<96L || a$bits>512L ||
        any(a$terms[beta]<64L | a$terms[beta]>1024L | a$terms[beta]%%64L!=0L)))
        .nll_corrupt()
    tail <- a$method %in% c("recovered_unrotated_residues","beta_early_residues")
    if (any(tail)) {
        n <- a$terms[tail]
        cap <- min(spec$max_terms,192L)
        # The final capped check may be off the normal even/16-step grid.
        if (spec$stratum=="ordinary" && (!spec$binary64 || spec$n>4096L || spec$d>16L ||
            a$bits<128L || a$bits>192L)) .nll_corrupt()
        if (a$bits<96L || a$bits>512L || any(n<2L | n>cap) ||
            any(n!=cap & n%%ifelse(n<=48L,2L,16L)!=0L)) .nll_corrupt()
    }
    fast <- a$method %in% c("derivative_series","guarded_derivative_series",
                            "recovered_derivative_series")
    if (any(fast)) {
        guarded <- a$method %in% c("guarded_derivative_series","recovered_derivative_series")
        rescued <- a$method=="recovered_derivative_series"
        # All successful prefix rows use one degree. At least one upper
        # endpoint was excluded and no original guarded table survived.
        if (any(rescued)) {
            n <- unique(a$terms[rescued])
            if (all(rescued) || any(guarded & !rescued) || length(n)!=1L ||
                n<1L || n>1024L || a$bits<128L || a$bits>512L) .nll_corrupt()
            # On the upper band R>3. Jensen's inequality implies the first
            # omitted absolute term exceeds 3^n/n! since E[T]=1.
            if (gmp::as.bigz(3L)^n * gmp::as.bigz(2L)^(a$bits%/%2L+32L) >=
                gmp::factorialZ(n)) .nll_corrupt()
        }
        if (spec$n>4096L || spec$d>16L || a$bits<96L || a$bits>512L ||
            any(a$terms[fast]<1L | a$terms[fast]>1024L) ||
            (any(guarded) && a$bits>=spec$max_bits) ||
            (a$bits<spec$max_bits && any(a$terms[fast & !guarded]>384L)))
            .nll_corrupt()
    }
    if (spec$dense && spec$diagnostics) {
        c0 <- a$curvature
        if (!identical(names(c0),c("classification","positive_pivots","negative_pivots","remaining")) ||
            !all(vapply(c0[-1L], function(x)
                is.integer(x) && length(x)==1L && !is.na(x) && x>=0 && x<=k, logical(1L))) ||
            sum(unlist(c0[-1L]))!=k) .nll_corrupt()
        pos <- c0$positive_pivots
        neg <- c0$negative_pivots
        cl <- if(k>128L) "size_limit" else if(pos==k) "positive_definite" else
            if(neg==k) "negative_definite" else if(pos>0 && neg>0) "indefinite" else "inconclusive"
        if (!identical(c0$classification,cl) || (k>128L && pos+neg!=0)) .nll_corrupt()
    }
    storage <- if (spec$binary64) "double" else "character"
    for (nm in names(layout)) {
        dims <- layout[[nm]]
        count <- if (nm=="nll") 1L else if (nm=="gradient") k else prod(dims)
        for (key in c("value","abs_error")) {
            x <- a[[key]][[nm]]
            if (is.object(x) || length(x)!=count || !identical(dim(x),dims) ||
                anyNA(x) || typeof(x)!=storage)
                .nll_corrupt()
            if (nm=="hessian" && !identical(x,t(x))) .nll_corrupt()
            if (spec$binary64) {
                if (any(!is.finite(x))) .nll_corrupt()
            } else {
                x <- .nll_read_mpfr(x,a$bits)
                if (!is.null(dims)) dim(x) <- dims
            }
            if (key=="abs_error") {
                if (any(x<0)) .nll_corrupt()
                hi <- if (spec$binary64) gmp::as.bigq(max(x)) else
                    .pcm_mpfr_as_bigq(max(x),362160L)
                if (!isTRUE(hi<=tolerance)) .nll_corrupt()
            }
            if (nm=="gradient") names(x) <- coords
            if (nm=="hessian") dimnames(x) <- list(coords,coords)
            if (nm=="hvp") dimnames(x) <- list(coords,colnames(dirs))
            a[[key]][[nm]] <- x
        }
    }
    a
}

.nll_derivatives <- function(a,spec,z,coord,dirs,tolerance,diagnostics) {
    bits <- if (is.null(a$bits)) 0L else a$bits
    reason <- NA_character_
    if (identical(a$status,"CERTIFIED_POINT")) {
        checked <- tryCatch(.nll_jet_values(a,spec,coord,dirs,tolerance),
            PN_error=function(e) {
                if (!e$status %in% c("UNRESOLVED","REPRESENTATION_LIMIT")) stop(e)
                e
            })
        if (inherits(checked,"PN_error")) reason <- conditionMessage(checked)
        else a <- checked
    } else {
        reason <- .nll_refusal(a)
    }
    ok <- is.na(reason)
    if (!ok && !diagnostics) pcm_abort("UNRESOLVED",reason)
    out <- list(status=if(ok) "certified" else "unresolved",reason=reason,
        n=spec$n,d=spec$d,order=spec$order,family=spec$stratum,
        coordinate_names=coord,shape_chart="intrinsic",directions=dirs,
        value=if(ok) a$value,abs_error=if(ok) a$abs_error,precision_bits=bits,
        storage=if(!ok) NA_character_ else if(spec$binary64) "double" else "mpfr")
    if (diagnostics) {
        out$unified <- stats::setNames(spec$theta,.nj_coords)
        if (ok) {
            out$method <- a$method
            out$terms <- a$terms
            out$recovered <- which(startsWith(a$method,"recovered_"))
            g <- a$value$gradient
            e <- a$abs_error$gradient
            sign <- integer(length(coord))
            sign[g>e] <- 1L
            sign[g< -e] <- -1L
            sign[sign==0L & e!=0] <- NA_integer_
            out$gradient_sign <- stats::setNames(sign,coord)
            out$stationarity <- if (any(sign!=0L,na.rm=TRUE)) "excluded" else
                if (anyNA(sign)) "inconclusive" else "exact_zero"
            if (spec$dense) out$curvature <- a$curvature
        }
    }
    .model_result(out,diagnostics,z$record,z$conversion)
}
