# Exact binary64 input, decimal/rational text, and the GMP/MPFR interface used
# by the R fitter. GMP parses leading zeros as octal, so normalize decimal
# digits before passing user-supplied strings to it.
.fg_gmp_q <- function(x, max_digits = 16384L, max_exponent = 4096L) {
  if (gmp::is.bigq(x)) return(x)
  if (gmp::is.bigz(x)) return(gmp::as.bigq(x))
  if (!is.object(x) && typeof(x) %in% c("integer", "double") && all(is.finite(x)))
    return(gmp::as.bigq(x))
  # Existing qualification or downstream callers may pass an FLINT object.
  # Only this optional conversion touches it, never ordinary user inputs.
  if (methods::is(x, "fmpq")) {
    s <- paste0(trimws(as.character(flint::Num(x))), "/", trimws(as.character(flint::Den(x))))
    q <- gmp::as.bigq(s)
    if (!is.null(dim(x))) q <- gmp::matrix(q, nrow = nrow(x), ncol = ncol(x))
    return(q)
  }
  if (!is.character(x) || anyNA(x)) stop("Expected a finite numeric or exact rational value.")
  fast <- grepl("^-?(0|[1-9][0-9]*)(/[1-9][0-9]*)?$", x)
  parse <- function(s) {
    if (nchar(s, type = "bytes") > 2 * max_digits + 32) stop("Exact encoding exceeds byte limit.")
    s <- trimws(s)
    norm <- function(v) {
      z <- sub("^0+", "", sub("^[+-]", "", v))
      if (!nzchar(z)) "0" else if (startsWith(v, "-")) paste0("-", z) else z
    }
    if (grepl("^[+-]?[0-9]+/[+-]?[0-9]+$", s)) {
      nd <- strsplit(s, "/", fixed = TRUE)[[1L]]
      if (any(nchar(nd) > max_digits)) stop("Exact rational exceeds digit limit.")
      n <- norm(nd[1L]); d <- norm(nd[2L])
      if (d == "0") stop("Zero denominator.")
      return(as.character(gmp::as.bigq(n) / gmp::as.bigq(d)))
    }
    m <- regmatches(s, regexec("^([+-]?)([0-9]*)(?:[.]([0-9]*))?(?:[eE]([+-]?[0-9]+))?$", s,
                               perl = TRUE))[[1L]]
    if (!length(m)) stop("Invalid decimal.")
    if (length(m) < 5L) m <- c(m, rep("", 5L - length(m)))
    if (!nzchar(paste0(m[3L], m[4L]))) stop("Missing decimal digits.")
    digits <- norm(paste0(m[3L], m[4L]))
    if (nchar(digits) > max_digits) stop("Exact decimal exceeds digit limit.")
    e <- if (nzchar(m[5L])) suppressWarnings(as.numeric(m[5L])) else 0
    if (!is.finite(e) || abs(e) > max_exponent) stop("Decimal exponent exceeds limit.")
    numerator <- gmp::as.bigq(if (m[2L] == "-") paste0("-", digits) else digits)
    as.character(numerator * gmp::as.bigq(10L) ^ as.integer(e - nchar(m[4L])))
  }
  v <- as.vector(x)
  if (any(!fast)) v[!fast] <- vapply(v[!fast], parse, character(1L), USE.NAMES = FALSE)
  out <- gmp::as.bigq(v)
  if (!is.null(dim(x))) out <- gmp::matrix(out, nrow = nrow(x), ncol = ncol(x))
  out
}

.fg_bound <- function(x, op, upper, bits = 256L) {
  q <- .fg_gmp_q(x)
  if (!length(q)) return(q)
  endpoint <- function(z, name, up)
    gmp::as.bigq(fit_mpfr_endpoint(as.vector(as.character(z)), name, up, as.integer(bits)))
  if (identical(op, "lgamma")) {
    if (any(q <= 0L)) stop("Log gamma bound requires positive arguments.")
    # log Gamma(z+2) is increasing on the translated domain. Subtract
    # oppositely rounded logarithms of the two positive recurrence factors.
    return(endpoint(q + 2L, "lgamma2", upper) -
             endpoint(q, "log", !upper) - endpoint(q + 1L, "log", !upper))
  }
  endpoint(q, op, upper)
}

# Symmetric exact elimination. All divisors are tested before division. A
# positive semidefinite Gram matrix with a zero pivot is necessarily singular.
.fg_gmp_factor <- function(Omega, residuals = NULL) {
  d <- nrow(Omega)
  rows <- lapply(seq_len(d), function(j) as.vector(Omega[j, ]))
  det <- gmp::as.bigq(1L)
  if (!is.null(residuals)) distance <- gmp::as.bigq(rep(0L, length(residuals[[1L]])))
  for (j in seq_len(d)) {
    pivot <- rows[[j]][j]
    if (pivot <= 0L) return(NULL)
    det <- det * pivot
    if (!is.null(residuals)) distance <- distance + residuals[[j]] ^ 2L / pivot
    if (j < d) for (k in seq.int(j + 1L, d)) {
      if (rows[[k]][j] != 0L) {
        ratio <- rows[[k]][j] / pivot
        rows[[k]] <- rows[[k]] - ratio * rows[[j]]
        if (!is.null(residuals)) residuals[[k]] <- residuals[[k]] - ratio * residuals[[j]]
      }
    }
  }
  list(determinant = det, u = if (!is.null(residuals)) distance / 2L else NULL)
}
