# The native joint engine sends a signed binary integer followed by @ and
# a decimal power of two. Reconstruct the rational independently of MPFR.
.nll_dyadic <- function(text) {
    if (identical(text,"0")) return(gmp::as.bigq(0L))
    fields <- strsplit(text,"@",fixed=TRUE)[[1L]]
    if (length(fields)!=2L || endsWith(text,"@") || !grepl("^-?1[01]*$",fields[1L]) ||
        !grepl("^-?[0-9]+$",fields[2L]))
        .bad("Malformed NLL receipt.","INTERNAL_ERROR")
    power <- suppressWarnings(as.integer(fields[2L]))
    if (is.na(power) || abs(power)>262144L)
        .bad("NLL readback exponent exceeds its budget.","UNRESOLVED")
    mantissa <- gmp::as.bigz(paste0("0b",sub("^-","",fields[1L])))
    if (startsWith(fields[1L],"-")) mantissa <- -mantissa
    gmp::as.bigq(mantissa) * gmp::as.bigq(2L)^power
}

.nll_pair <- function(a, spec, tolerance) {
    binary <- spec$binary64
    bits <- a$bits
    # Validate the two fields before concatenation. A missing radius must
    # never be masked by an extra center, or an implicit type conversion.
    if (!is.integer(bits) || length(bits)!=1L || is.na(bits) ||
        bits<spec$start || bits>spec$max_bits ||
        (bits!=spec$max_bits && (bits-spec$start)%%spec$step!=0L) ||
        !is.list(a$value) || !is.list(a$abs_error) ||
        !identical(names(a$value),"nll") || !identical(names(a$abs_error),"nll") ||
        length(a$value$nll)!=1L || length(a$abs_error$nll)!=1L ||
        !identical(typeof(a$value$nll),typeof(a$abs_error$nll)) ||
        !is.null(attributes(a$value$nll)) || !is.null(attributes(a$abs_error$nll)))
        .bad("Inconsistent scalar NLL receipt.","INTERNAL_ERROR")
    pair <- c(a$value$nll,a$abs_error$nll)
    # Directed endpoints encode the same underlying Arb interval separately.
    # An overlap check can detect inconsistent serialization, not a common
    # error in both encodings.
    iv <- a$nll_interval
    if (length(pair)!=2L || anyNA(pair) || !is.list(iv) ||
        !identical(names(iv),c("lower","upper")) ||
        length(iv$lower)!=1L || length(iv$upper)!=1L ||
        typeof(iv$lower)!=typeof(pair) || typeof(iv$upper)!=typeof(pair) ||
        is.na(iv$lower) || is.na(iv$upper) || !is.null(attributes(iv$lower)) ||
        !is.null(attributes(iv$upper)))
        .bad("Incomplete NLL receipt.","INTERNAL_ERROR")
    if (binary) {
        if (!is.double(pair) || any(!is.finite(pair)) || iv$lower>iv$upper ||
            pair[1L]+pair[2L]<iv$lower || pair[1L]-pair[2L]>iv$upper)
            .bad("Invalid binary64 NLL output.","INTERNAL_ERROR")
        bound <- gmp::as.bigq(pair[2L])
    } else {
        if (!is.character(pair) ||
            any(nchar(c(pair,iv$lower,iv$upper),type="bytes")>bits+24L))
            .bad("Malformed MPFR NLL output.","INTERNAL_ERROR")
        exact <- c(.nll_dyadic(pair[[1L]]),.nll_dyadic(pair[[2L]]))
        lo <- .nll_dyadic(iv$lower)
        hi <- .nll_dyadic(iv$upper)
        # Each outward endpoint is returned with bits+8 binary digits.
        # Allow two ulps for endpoint rounding. The center and radius
        # must still cover the resulting inner interval, even if a
        # spuriously tiny radius would suffice for a mere overlap.
        unit <- gmp::as.bigq(2L)^(-bits-6L)
        left <- exact[1L]-exact[2L]
        right <- exact[1L]+exact[2L]
        if (lo>hi || right<lo || left>hi ||
            left>lo+abs(lo)*unit || right<hi-abs(hi)*unit ||
            (exact[2L]==0L && lo!=hi))
            .bad("Inconsistent MPFR NLL enclosures.","INTERNAL_ERROR")
        pair <- shape_jet_mpfr(pair,a$bits)
        if (!isTRUE(all(.pcm_mpfr_as_bigq(pair,362160L)==exact)))
            .bad("The MPFR NLL receipt changed on readback.","UNRESOLVED")
        bound <- exact[2L]
    }
    if (!isTRUE(bound>=0L && bound<=tolerance))
        .bad("The stored NLL bound is inconsistent with tol.","INTERNAL_ERROR")
    pair
}

# Accumulate every contribution inside the Arb calculation. A binary64
# representation failure may require a second pass with an MPFR result.
nllPN <- function(x, model, ..., order=0L, tol="1e-12", precision="auto",
                  diagnostics=FALSE, control=NULL, directions=NULL,
                  accelerated=FALSE, fast_derivatives=FALSE) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(nllPN)),...length(),2L,
          c(order=missing(order),tol=missing(tol),precision=missing(precision),
            diagnostics=missing(diagnostics),control=missing(control),
            directions=missing(directions),accelerated=missing(accelerated),
            fast_derivatives=missing(fast_derivatives)))
    if (missing(x) || missing(model)) .bad("Supply x and model.")
    if (!.finite_scalar(order) || !order %in% 0:2) .bad("order must be 0, 1 or 2.")
    order <- as.integer(order)
    if (order!=2L && !is.null(directions)) .bad("directions requires order = 2.")
    .flag(diagnostics,"diagnostics")
    .flag(accelerated,"accelerated")
    .flag(fast_derivatives,"fast_derivatives")
    if (fast_derivatives && !order) .bad("fast_derivatives requires order = 1 or 2.")
    if (accelerated && order!=0L) .bad("Acceleration requires order = 0.")
    precision <- .choice(precision,.precision_modes,"precision")
    if (!.exact(tol) || length(tol)!=1L) .bad("Expected a positive scalar tolerance.")
    tolerance <- if (identical(tol,"1e-12")) gmp::as.bigq("1/1000000000000") else
        if (identical(tol,"1e-10")) gmp::as.bigq("1/10000000000") else
        .fg_gmp_q(pcm_pnd_scalar(unname(tol),"tol"))
    if (tolerance<=0L) .bad("tol must be positive.")
    limits <- .batch_limits(control)
    z <- .resolve(model,compact=TRUE)
    m <- z$record
    X <- .radius_rows(x,m)
    n <- nrow(X)
    if (!n) .bad("At least one observation is required.")
    coord <- .nj_names(m$d,.nj_active[[m$family]])
    if (!is.null(directions)) directions <- .nll_directions(directions,coord)
    .nll_run(as.vector(X),n,z,coord,tol,tolerance,limits,order,directions,
             precision,diagnostics,accelerated,fast_derivatives,
             native=prabhakar_nll_joint_cpp)
}

# Both public requests and validated search points take this route.
.nll_run <- function(data,n,z,coord,tol,tolerance,limits,order,directions,
                     precision,diagnostics,accelerated,fast_derivatives,
                     theta=unname(.pnd_shape_info(z$law,unified_only=TRUE)),
                     native=prabhakar_nll_joint_cpp,mpfr_first=FALSE) {
    m <- z$record
    spec <- list(x=data,n=n,d=m$d,
        theta=theta,location=as.vector(m$mu),
        geometry=as.vector(m$Omega),geometry_input="scatter",
        shape_chart="intrinsic",stratum=m$family,order=order,
        dense=order==2L && is.null(directions),diagnostics=diagnostics,
        directions=as.vector(directions),eps=unname(tol),binary64=precision!="mpfr",
        start=limits$precision_start,step=limits$precision_step,
        max_bits=limits$precision_max,max_terms=4096L,workers=1L,
        seconds=limits$max_seconds,recover=TRUE,accelerated=accelerated,
        fast_derivatives=fast_derivatives)
    if (fast_derivatives && m$family=="ordinary" && m$d<=16L &&
        limits$precision_max>=320L && precision!="double" &&
        tolerance<gmp::as.bigq(2L)^(-80L))
        spec$mellin_nodes <- 8192L
    # Only high-precision scalar finish requests opt in. A strict tolerance
    # predicts a binary64 miss but does not prove one. Preserve both routes
    # under a single soft clock, even near a representable value.
    direct <- mpfr_first && precision=="auto" && !order && accelerated &&
              tolerance<=gmp::as.bigq(10L)^(-26L)
    if (direct) spec$binary64 <- FALSE
    start <- proc.time()[["elapsed"]]
    a <- tryCatch(native(spec),error=native_failure)
    if (precision=="auto" &&
        a$status %in% c("REPRESENTATION_LIMIT","PRECISION_LIMIT")) {
        spec$seconds <- limits$max_seconds-(proc.time()[["elapsed"]]-start)
        if (spec$seconds>0) {
            spec$binary64 <- direct
            a <- tryCatch(native(spec),error=native_failure)
        } else {
            a$status <- "RESOURCE_EXHAUSTED"
            a$reason <- if (direct) "Soft time budget exhausted before binary64 retry." else
                "Soft time budget exhausted before MPFR retry."
        }
    }
    if (order>0L) return(.nll_derivatives(a,spec,z,coord,directions,tolerance,diagnostics))
    recovered <- integer()
    bits <- if (is.null(a$bits)) 0L else a$bits
    reason <- NA_character_
    if (a$status=="CERTIFIED_POINT") {
        pair <- tryCatch(.nll_pair(a,spec,tolerance),PN_error=function(e) {
            if (!e$status %in% c("UNRESOLVED","REPRESENTATION_LIMIT")) stop(e)
            e
        })
        if (inherits(pair,"PN_error")) reason <- conditionMessage(pair)
        else if (diagnostics) recovered <- which(startsWith(a$method,"recovered_"))
    } else {
        reason <- .nll_refusal(a)
    }
    ok <- is.na(reason)
    if (!ok) {
        if (!diagnostics) pcm_abort("UNRESOLVED",reason)
        pair <- c(NA_real_,NA_real_)
        if (precision=="mpfr") pair <- Rmpfr::mpfr(pair,precBits=max(64L,bits))
    }
    if (diagnostics) {
        cols <- list(n=n,d=m$d,order=0L,value=pair[1L],abs_error=pair[2L],
                     status=if (ok) "certified" else "unresolved",reason=reason,
                     precision_bits=bits,recovered=if (ok) length(recovered) else NA_integer_)
        out <- structure(cols,row.names=1L,class=c("prabhakar_evaluation","data.frame"))
        if (length(recovered)) {
            # One diagnostic row represents the entire sample. Keep its
            # source observation indices separate from diagnostic row indices.
            attr(out,"fallback") <- data.frame(index=1L,observations=I(list(recovered)),
                                                 methods=I(list(a$method[recovered])))
        }
    } else out <- pair[1L]
    .model_result(out,diagnostics,m,z$conversion)
}


# Orders zero through two share the same native refusal policy. Preserve
# each order's separate checks for the returned numerical enclosure.
.nll_refusal <- function(a) {
    if (!a$status %in% c("RESOURCE_EXHAUSTED","PRECISION_LIMIT",
                         "REPRESENTATION_LIMIT","UNRESOLVED","SPD_UNRESOLVED",
                         "POSITIVITY_UNRESOLVED")) pcm_abort(a$status,a$reason)
    paste(a$status,a$reason)
}
