.pnd_law_text <- function(law) {
  shape <- switch(law$family,
                  gaussian = list(),
                  student = list(a = law$a, weight = 0L),
                  linked = list(a = law$a, weight = law$a / law$k),
                  law[c("alpha", "a", "b", "delta")])
  c(list(family = law$family), lapply(shape, as.character))
}

# Reduce one exact shape specification for both mean-one precision APIs.
.pnd_unified_shape <- function(shape, family = NULL) {
  invalid <- function(reason) pcm_abort("INVALID_INPUT", reason)
  if (!is.null(family)) {
    if (!is.character(family) || is.object(family) || !is.null(dim(family)) ||
        length(family) != 1L || is.na(family) || !family %in% .fg_chart_families)
      invalid("family must be gaussian, student, linked, beta, or ordinary")
    family <- unname(family)
  }
  if (!is.null(shape) &&
      (is.object(shape) || !is.null(dim(shape)) ||
       !(pcm_exact_vector(shape) || is.list(shape))))
    invalid("shape must be a named numeric or character vector or list")
  fields <- names(shape)
  if (length(shape) &&
      (is.null(fields) || anyNA(fields) || any(!nzchar(fields)) || anyDuplicated(fields)))
    invalid("each shape coordinate must have a unique, nonempty name")
  q <- lapply(as.list(shape), function(x) {
    if (!pcm_exact_vector(x) || length(x) != 1L || is.na(x) ||
        (is.numeric(x) && !is.finite(x)))
      invalid("each shape coordinate must be a finite scalar number or exact string")
    if (!is.character(x)) return(.fg_gmp_q(unname(x)))
    # Preserve the inexpensive canonical GMP route. Other public text uses
    # the portable kernel grammar, including significant-digit accounting.
    x <- unname(x)
    if (nchar(x,type="bytes")<=180L &&
        grepl("^-?(0|[1-9][0-9]*)(/[1-9][0-9]*)?$",x))
      return(.fg_gmp_q(x))
    .fg_gmp_q(pcm_pnd_scalar(x, "shape"))
  })
  # Article coordinates are namespaced by the family. Work before rounding.
  if (setequal(fields, c("a","b","c"))) {
    if (q$a <= 0L || q$b < 0L || q$c < 0L ||
        q$a*q$c > 1L || q$b*q$c > 1L)
      invalid("extended shape needs a > 0, b,c >= 0 and c*max(a,b) <= 1")
    alpha <- q$b*q$c
    q <- list(rho=1L/q$a, u=alpha*q$c, v=(1L-alpha)*q$c)
    fields <- names(q)
  } else if (identical(family, "ordinary") && setequal(fields, c("a","b","alpha"))) {
    q$delta <- q$b - q$a*q$alpha
    q$b <- NULL
    fields <- names(q)
  } else if (identical(family, "linked") && setequal(fields, c("a","c"))) {
    if (q$c <= 0L) invalid("linked requires 0 < c and a*c < 1")
    q$k <- 1L/q$c
    q$c <- NULL
    fields <- names(q)
  }
  if (setequal(fields, c("rho", "u", "v"))) {
    if (q$u < 0L || q$v < 0L || q$u + q$v > q$rho)
      invalid("unified coordinates require u >= 0, v >= 0, and u + v <= rho")
    law <- .fg_reduced_law(q$rho, q$u, q$v)
    if (!is.null(family) && family != law$family)
      invalid("family disagrees with the supplied unified coordinates")
    return(.pnd_law_text(law))
  }
  if (is.null(family))
    invalid("supply named rho, u, v coordinates or specify a family and its reduced shape")
  required <- switch(family, gaussian = character(), student = "a",
                     linked = c("a", "k"), beta = c("a", "delta"),
                     ordinary = c("alpha", "a", "delta"))
  if (family == "beta" && "alpha" %in% fields) required <- c("alpha", required)
  if (!setequal(fields, required))
    invalid(if (family == "gaussian") "the Gaussian family has no reduced shape coordinates"
            else paste(family, "requires the shape coordinates", paste(required, collapse = ", ")))
  if (family != "gaussian" && q$a <= 0L) invalid("a must be positive")
  if (family == "linked" && q$k <= q$a) invalid("linked requires k > a")
  if (family %in% c("beta", "ordinary")) {
    if (is.null(q$alpha)) q$alpha <- gmp::as.bigq(1L)
    if (family == "beta" && q$alpha != 1L) invalid("beta precision requires alpha = 1")
    if (family == "ordinary" && (q$alpha <= 0L || q$alpha >= 1L))
      invalid("ordinary requires 0 < alpha < 1")
    if (q$delta <= 0L) invalid("delta must be positive")
    q$b <- q$alpha * q$a + q$delta
  }
  .pnd_law_text(c(list(family = family), q))
}
