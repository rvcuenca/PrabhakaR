.bad <- function(message, code = "INVALID_INPUT") {
    stop(structure(list(message = paste0(code, ": ", message), call = NULL,
                        status = code, reason = message, index = NULL, detail = NULL), class = c("PN_error","error","condition")))
}
# R can reassign a positional value to an empty named slot. Count the
# original required slots, with dots expanded, before drawing from the RNG.
.args <- function(call, allowed, extras, positional=NULL, absent=NULL) {
    nm <- names(as.list(call)[-1L])
    if (extras || any(nzchar(nm) & !nm %in% allowed))
        .bad("Use the documented argument names in full.")
    if (is.null(positional)) return(invisible(NULL))
    if (is.null(nm)) {
        if (length(call)!=positional+1L) .bad("Supply every required input once.")
    } else {
        if (sum(nm=="" | nm %in% allowed[seq_len(positional)])!=positional ||
            anyDuplicated(nm[nzchar(nm)]) ||
            (length(nm)>positional && any(nm %in% names(absent)[absent])))
            .bad("Supply each required input once and omit unused options.")
    }
}
.flag <- function(x, key) {
    if (!is.logical(x) || length(x)!=1L || is.object(x) ||
        !is.null(dim(x)) || is.na(x)) .bad(paste(key, "must be TRUE or FALSE"))
}
.choice <- function(x, choices, key) {
    if (!is.character(x) || length(x)!=1L || is.object(x) ||
        !is.null(dim(x)) || !(x %in% choices)) .bad(paste("Invalid",key))
    unname(x)
}
.num <- function(x) pcm_plain_numeric(x)
.finite_scalar <- function(x)
    .num(x) && is.null(dim(x)) && length(x)==1L && is.finite(x)
.check_draw_count <- function(n) {
    if (!.finite_scalar(n) || n<0 || n>1e6 || n!=floor(n)) .bad("Use a sample size from 0 to 1000000.")
}
.exact <- function(x) !is.object(x) && is.null(dim(x)) &&
    typeof(x) %in% c("integer","double","character") && !anyNA(x) &&
    (is.character(x) || all(is.finite(x)))
.fields <- function(x) {
    k <- names(x)
    if (!length(x) || is.null(k) || anyNA(k) || any(!nzchar(k)) ||
        anyDuplicated(k) || !is.null(dim(x)) || is.object(x))
        .bad("Expected unique, nonempty fields on a plain list or vector.")
    k
}
.labels <- function(...) {
    candidates <- Filter(Negate(is.null), list(...))
    if (!length(candidates)) return(NULL)
    k <- as.vector(candidates[[1L]], mode="character")
    if (anyNA(k) || any(!nzchar(trimws(k))) || anyDuplicated(k) ||
        any(!vapply(candidates,function(x) identical(k,as.vector(x,mode="character")),logical(1))))
        .bad("Coordinate names must be unique, nonempty and in identical order.")
    k
}
.rows <- function(x, d=NULL, variables=NULL, finite=FALSE) {
    if (is.data.frame(x)) {
        if (!ncol(x) || !all(vapply(x, function(v)
            .num(v) && is.null(dim(v)) && length(v)==nrow(x), logical(1L))))
            .bad("Use only plain numeric columns.")
        .labels(names(x))
        # Convert columns without data frame subclass dispatch.
        rn <- if (.row_names_info(x, 1L)>0L) rownames(x)
        cols <- unclass(x)
        x <- matrix(unlist(cols, use.names=FALSE), nrow=nrow(x),
                    ncol=length(cols), dimnames=list(rn,names(cols)))
    }
    if (!.num(x) || (!is.null(dim(x)) && !is.matrix(x)))
        .bad("Expected a numeric vector, matrix or numeric data frame.")
    if (is.null(dim(x))) {
        if (is.null(d) || d==1L) {
            x <- matrix(x,ncol=1L,dimnames=list(names(x),NULL))
        } else {
            if (length(x)!=d) .bad("A multivariate vector must have length d.")
            x <- matrix(x,nrow=1L,dimnames=list(NULL,names(x)))
        }
    }
    if (ncol(x)<1L || ncol(x)>64L || (!is.null(d) && ncol(x)!=d))
        .bad("Incompatible observation dimension.")
    if (!is.null(variables) || !is.null(colnames(x))) .labels(variables, colnames(x))
    if (anyNA(x) || (finite && any(!is.finite(x))))
        .bad("Missing or unsupported nonfinite coordinates.")
    x
}
.tol <- function(tol) {
    if (!.exact(tol) || length(tol)!=1L) .bad("Expected a scalar tolerance.")
    # A zero-length kernel request validates exact positive tolerance text
    # without advancing the generator or converting to binary64.
    invisible(evaluate_prabhakar(numeric(),1,1,1,tol=tol,precision="mpfr"))
}
# Values in each chart are listed in the order expected by native_prepare.
# Validate the names as a set but keep the user's order in the model record.
.shape_keys <- list(student="a", linked=c("a","k"), linked_c=c("a","c"),
                    beta=c("a","delta"), ordinary=c("a","alpha","delta"),
                    ordinary_b=c("a","alpha","b"))
.shape_chart_id <- function(family, fields) {
    if (family=="ordinary" && "b" %in% fields) return("ordinary_b")
    if (family=="linked" && "c" %in% fields) return("linked_c")
    family
}
.shape <- function(s, family) {
    if (family=="gaussian") {
        if (!is.null(s)) .bad("Gaussian has no active shape.")
        return(NULL)
    }
    if (!is.list(s) && !.exact(s)) .bad("Expected named shape coordinates.")
    fields <- .fields(s)
    if (is.list(s) && !all(vapply(as.list(s),function(q) length(q)==1L && .exact(q),logical(1))))
        .bad("Every active coordinate must be a single exact input.")
    keys <- .shape_keys[[.shape_chart_id(family,fields)]]
    if (!identical(fields,keys) && !setequal(fields,keys))
        .bad("Use active coordinates for the chosen family, never a rounded abc triple.")
    s
}
