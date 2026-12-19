# Public exact-input contracts shared with the radial and regional interfaces.
.nj_invalid <- function(reason) pcm_abort("INVALID_INPUT", reason)

.nj_choice <- function(value, choices, label) {
  if (is.object(value) || !is.character(value) || !is.null(dim(value)) ||
      length(value) != 1L || is.na(value) || !value %in% choices)
    .nj_invalid(paste(label, "must be one of", paste(choices, collapse = ", ")))
  unname(value)
}

.nj_exact <- function(x, label) {
  if (is.object(x) || !(typeof(x) %in% c("integer", "double", "character")) ||
      !length(x) || anyNA(x) || (is.numeric(x) && any(!is.finite(x))))
    .nj_invalid(paste(label, "requires finite numbers or exact decimal/rational strings"))
  y <- as.vector(x)
  if (is.character(y)) {
    if (any(nchar(y, type = "bytes") > 392L))
      pcm_abort("RESOURCE_EXHAUSTED", paste(label, "exceeds the exact input byte limit"))
    # Fast canonical GMP parsing otherwise skips the per-component digit limit.
    z <- trimws(y)
    if (any(grepl("^[+-]?[0-9]{181,}(/|$)|/[+-]?[0-9]{181,}$", z)))
      pcm_abort("RESOURCE_EXHAUSTED", paste(label, "exceeds the rational digit limit"))
  }
  result <- tryCatch(as.character(.fg_gmp_q(y, max_digits = 180L)),
                     error = function(e) .nj_invalid(paste(label, conditionMessage(e))))
  if (is.null(dim(x))) names(result) <- names(x) else {
    dim(result) <- dim(x)
    dimnames(result) <- dimnames(x)
  }
  result
}

# Binary64 and integer payloads already denote exact dyadics. The native
# parser reads those bits directly. Only textual or transformed operands
# require normalization to a base-ten rational string.
.nj_payload <- function(x, label) {
  if (pcm_plain_numeric(x)) {
    if (!length(x) || any(!is.finite(x))) .nj_invalid(paste(label, "requires finite numbers"))
    return(x)
  }
  .nj_exact(x, label)
}

.nj_scalar <- function(x, label) {
  if (!is.null(dim(x)) || length(x) != 1L) .nj_invalid(paste(label, "must be scalar"))
  unname(.nj_exact(x, label))
}

.nj_data <- function(X) {
  if (is.data.frame(X)) {
    if (!nrow(X) || !ncol(X) ||
        any(!vapply(X, function(z) pcm_plain_numeric(z) && is.null(dim(z)), logical(1L))))
      .nj_invalid("X must have observations and only plain numeric data-frame columns")
    X <- as.matrix(X)
  }
  if (!is.matrix(X) || !nrow(X) || !ncol(X))
    .nj_invalid("X must be a nonempty observation-by-coordinate matrix or numeric data frame")
  if (nrow(X) > 1000000L || ncol(X) > 64L)
    pcm_abort("RESOURCE_EXHAUSTED", "the native derivative engine accepts at most 1000000 rows and 64 columns")
  .nj_payload(X, "X")
}

.nj_mu_names <- paste0("mu_", seq_len(64L))
.nj_lower_names <- unlist(lapply(seq_len(64L), function(i) {
  off <- if (i > 1L) paste0("L_", i, "_", seq_len(i - 1L))
  c(off, paste0("eta_", i))
}), use.names = FALSE)

.nj_names <- function(d, active) {
  c(active, .nj_mu_names[seq_len(d)], .nj_lower_names[seq_len(d * (d + 1L) / 2L)])
}

.nj_guard <- function(A, n, d) {
  if (is.null(A)) {
    if (n <= 1L) .nj_invalid("a simplex call with one observation requires an explicit positive A")
    return(as.character(gmp::as.bigq(d) / (2L * (n - 1L))))
  }
  scalar <- .nj_scalar(A, "A")
  if (.fg_gmp_q(scalar) <= 0L) .nj_invalid("A must be positive")
  scalar
}

.nj_options <- function(order, output, eps, max_bits, max_terms) {
  output <- .nj_choice(output, c("double", "mpfr"), "output")
  if (identical(eps, "1e-12")) {
    tolerance <- "1/1000000000000"
  } else {
    # Density tolerances use the public significant-digit grammar, including
    # when a portable log-density calculation switches to the joint engine.
    tolerance <- if (is.character(eps))
      as.character(.fg_gmp_q(pcm_pnd_scalar(eps, "eps"))) else .nj_scalar(eps, "eps")
    if (.fg_gmp_q(tolerance) <= 0L) .nj_invalid("eps must be strictly positive")
  }
  list(order = shape_jet_integer(order, "order", 0L, 2L),
       output = output, eps = eps, tolerance = tolerance,
       max_bits = shape_jet_integer(max_bits, "max_bits", 64L, 1048576L),
       max_terms = shape_jet_integer(max_terms, "max_terms", 1L, 1000000L))
}

.nj_coords <- c("rho", "u", "v")
.nj_active <- list(gaussian = character(), student = "rho", beta = c("rho", "u"),
                   linked = c("rho", "v"), ordinary = .nj_coords)

.nj_shape <- function(shape, chart, guard, internal = FALSE) {
  fields <- names(shape)
  if ((!is.list(shape) && !pcm_exact_vector(shape)) || is.object(shape) || !is.null(dim(shape)) ||
      length(shape) != 3L || length(fields) != 3L || anyNA(fields) || anyDuplicated(fields))
    .nj_invalid("shape requires three uniquely named coordinates")
  # For representable rho, a strictly smaller correctly rounded sum is
  # sufficient for strict inequality of the exact sum. Rounded equality
  # with two positive summands can hide an interior point or an invalid
  # one, so that case always falls through to exact rational arithmetic.
  if (is.null(guard) && (identical(fields, .nj_coords) || setequal(fields, .nj_coords))) {
    numbers <- if (pcm_plain_numeric(shape)) shape else if (is.list(shape) &&
        all(vapply(shape, function(s) pcm_plain_numeric(s) && is.null(dim(s)) &&
                   length(s) == 1L, logical(1L)))) unlist(shape, use.names = FALSE)
    if (!is.null(numbers)) {
      names(numbers) <- fields
      theta <- if (identical(fields, .nj_coords)) numbers else numbers[.nj_coords]
      if (any(!is.finite(theta)) || any(theta < 0)) .nj_invalid("shape coordinates must be finite and nonnegative")
      rho <- theta[[1L]]
      u <- theta[[2L]]
      v <- theta[[3L]]
      w <- as.double(u) + as.double(v)
      if (w > rho) .nj_invalid("shape requires rho >= u + v")
      if (w < rho || rho == 0) {
        family <- if (rho == 0) "gaussian" else if (u == 0) {
          if (v == 0) "student" else "linked"
        } else if (v == 0) "beta" else "ordinary"
        return(list(source = numbers, canonical = theta, alias = FALSE,
                    family = family, active = .nj_active[[family]]))
      }
    }
  }
  text <- if (is.character(shape)) shape else if (is.list(shape) &&
      all(vapply(shape, function(s) is.character(s) && !is.object(s) &&
                 is.null(dim(s)) && length(s) == 1L, logical(1L)))) unlist(shape, use.names = FALSE)
  exact <- if (is.null(text)) {
    vapply(seq_along(shape), function(i) .nj_scalar(shape[[i]], fields[i]), "")
  } else {
    if (internal) {
      # A directly represented double or legal exponent can expand into
      # hundreds of digits. Only exact triples built by .pnd_shape_info
      # may use the native canonical parser's separate resource budget.
      if (!identical(fields, .nj_coords) || anyNA(text) ||
          any(nchar(text,type="bytes") > 65536L))
        pcm_abort("RESOURCE_EXHAUSTED", "Internal shape expansion too long")
      if (!all(grepl("^(0|[1-9][0-9]*)(/[1-9][0-9]*)?$", text)))
        .nj_invalid("Invalid canonical shape.")
      text
    } else .nj_exact(text, "shape")
  }
  names(exact) <- fields
  coords <- c("rho", "u", "v")
  if (setequal(fields, coords)) {
    theta <- .fg_gmp_q(exact[coords])
  } else if (chart == "simplex" && setequal(fields, c("lambdaS", "lambdaB", "lambdaL"))) {
    lambda <- .fg_gmp_q(exact[c("lambdaS", "lambdaB", "lambdaL")])
    if (any(lambda < 0L) || sum(lambda) > 1L) .nj_invalid("simplex weights must be nonnegative and sum to at most one")
    theta <- c(sum(lambda), lambda[2:3]) / .fg_gmp_q(guard)
  } else {
    .nj_invalid("supply rho,u,v or, with shape_chart='simplex', lambdaS,lambdaB,lambdaL")
  }
  rho <- theta[1L]
  u <- theta[2L]
  v <- theta[3L]
  w <- u + v
  if (any(theta < 0L) || w > rho) .nj_invalid("shape requires rho >= u + v, u >= 0 and v >= 0")
  if (!is.null(guard) && rho * .fg_gmp_q(guard) > 1L)
    .nj_invalid("shape exceeds the simplex guard")
  alias <- rho > 0L && w == rho
  # Cancellation is an equality of laws. Its canonical image supports a
  # value call. Derivative calls on the alias require a separate pullback.
  if (alias) {
    law <- .fg_reduced_law(rho, u, v, w)
    family <- law$family
    zero <- gmp::as.bigq(0L)
    theta <- switch(family,
      gaussian = rep(zero, 3L),
      student = c(1L / law$a, zero, zero),
      ordinary = c(1L / law$a, law$alpha^2L / law$b,
                   (1L - law$alpha) * law$alpha / law$b))
  } else {
    family <- if (rho == 0L) "gaussian" else if (u == 0L) {
      if (v == 0L) "student" else "linked"
    } else if (v == 0L) "beta" else "ordinary"
  }
  canonical <- as.character(theta)
  names(canonical) <- coords
  list(source = exact, canonical = canonical, alias = as.logical(alias), family = family,
       active = .nj_active[[family]])
}

.nj_reason <- function(e) {
  if (inherits(e, "prabhakar_error")) {
    if (e$status == "INVALID_INPUT") stop(e)
    return(list(status = e$status, reason = e$reason))
  }
  msg <- conditionMessage(e)
  prefix <- sub(":.*$", "", msg)
  codes <- c("INVALID_INPUT", "PRECISION_LIMIT", "RESOURCE_EXHAUSTED", "REPRESENTATION_LIMIT",
             "UNRESOLVED", "UNRESOLVED_REGION", "POSITIVITY_UNRESOLVED", "SPD_UNRESOLVED",
             "DERIVATIVE_UNDEFINED", "HESSIAN_UNAVAILABLE", "UNSUPPORTED_CHART")
  if (!(prefix %in% codes)) stop(e)
  reason <- substring(msg, nchar(prefix) + 3L)
  if (prefix == "INVALID_INPUT") .nj_invalid(reason)
  list(status = prefix, reason = reason)
}

.nj_unavailable <- function(model, chart, order) {
  if (order == 0L) return(NULL)
  if (model$alias) return("derivatives with respect to a redundant cancellation-face input require a separate pullback")
  if (chart != "intrinsic" && model$family != "ordinary")
    return("transverse derivatives on this stratum are outside the certified joint chart; use the intrinsic chart")
  NULL
}

.nj_geometry <- function(d, scatter, log_cholesky) {
  if (is.null(scatter) == is.null(log_cholesky))
    .nj_invalid("supply exactly one of scatter or log_cholesky")
  if (!is.null(scatter)) {
    if (!is.matrix(scatter) || !identical(dim(scatter), c(d, d)))
      .nj_invalid("scatter must be a d by d matrix")
    g <- .nj_payload(scatter, "scatter")
    if (any(g != t(g))) .nj_invalid("scatter must be exactly symmetric")
    return(list(type = "scatter", value = g))
  }
  coord <- .nj_lower_names[seq_len(d * (d + 1L) / 2L)]
  if (is.matrix(log_cholesky)) {
    if (!identical(dim(log_cholesky), c(d, d))) .nj_invalid("wrong log_cholesky matrix dimension")
    g <- .nj_payload(log_cholesky, "log_cholesky")
    zero <- if (is.numeric(g)) 0 else "0"
    if (any(g[upper.tri(g)] != zero)) .nj_invalid("log_cholesky matrix must be lower triangular")
    gt <- t(g)
    g <- gt[upper.tri(gt, diag = TRUE)]
  } else {
    if (!is.null(dim(log_cholesky)) || length(log_cholesky) != length(coord))
      .nj_invalid("wrong packed log_cholesky length")
    if (!is.null(names(log_cholesky)) && !identical(names(log_cholesky), coord))
      .nj_invalid("named log_cholesky must follow the documented coordinate order")
    g <- .nj_payload(log_cholesky, "log_cholesky")
  }
  names(g) <- coord
  list(type = "log_cholesky", value = g)
}

.nj_directions <- function(directions, coord) {
  if (is.null(dim(directions))) {
    if (!pcm_exact_vector(directions))
      .nj_invalid("a direction vector requires plain numbers or exact strings")
    if (!identical(names(directions), coord)) .nj_invalid("direction names and order must match coordinate_names exactly")
    directions <- matrix(directions, ncol = 1L, dimnames = list(coord, NULL))
  }
  if (!is.matrix(directions) || !ncol(directions) || !identical(rownames(directions), coord))
    .nj_invalid("each direction column must have the exact ordered coordinate row names")
  labs <- colnames(directions)
  if (!is.null(labs) && (anyNA(labs) || any(!nzchar(labs)) || anyDuplicated(labs)))
    .nj_invalid("direction column labels must be unique and nonempty when supplied")
  .nj_payload(directions, "directions")
}

.nj_joint <- function(X, shape, location, scatter, log_cholesky, chart, A,
                      options, dense, directions, workers, internal = FALSE) {
  start <- proc.time()[["elapsed"]]
  workers <- shape_jet_integer(workers, "workers", 1L, 64L)
  X <- .nj_data(X)
  n <- nrow(X)
  d <- ncol(X)
  if (!is.null(dim(location)) || length(location) != d) .nj_invalid("location must be a vector of length d")
  mu <- .nj_payload(location, "location")
  if (chart != "simplex" && !is.null(A)) .nj_invalid("A applies only to simplex coordinates")
  guard <- if (chart == "simplex") .nj_guard(A, n, d)
  model <- .nj_shape(shape, chart, guard, internal)
  if (chart == "cancellation" && !model$alias)
    .nj_invalid("the cancellation chart requires exact rho = u + v > 0")
  geometry <- .nj_geometry(d, scatter, log_cholesky)
  active <- switch(chart, intrinsic = model$active, unified = c("rho", "u", "v"),
                   simplex = c("lambdaS", "lambdaB", "lambdaL"),
                   cancellation = if (model$family == "ordinary") c("rho", "u") else "rho")
  coords <- .nj_names(d, active)
  if (!is.null(directions)) directions <- .nj_directions(directions, coords)
  check_flag(dense, "dense_hessian")
  dense <- dense && options$order == 2L
  metadata <- list(scope = "point", scaling = "total", shape_chart = chart,
    stratum = model$family, geometry_convention = "mean-one precision; log-Cholesky derivatives",
    coordinate_names = coords,
    tangent_dimension = if (chart == "cancellation") length(active) else length(model$active),
    A = guard,
    derivative_order = options$order, dense_hessian = dense,
    source = list(X = X, shape = model$source, canonical_shape = model$canonical,
                  cancellation_alias = model$alias, location = mu, geometry_input = geometry$type,
                  geometry = geometry$value, directions = directions),
    controls = options, workers_requested = workers)
  reason <- if (chart != "cancellation") .nj_unavailable(model, chart, options$order)
  if (!is.null(reason)) return(c(list(status = "UNSUPPORTED_CHART", reason = reason), metadata))
  spec <- list(x = as.vector(X), n = n, d = d, theta = as.vector(model$canonical),
               location = as.vector(mu), geometry = as.vector(geometry$value),
               geometry_input = geometry$type, shape_chart = chart, stratum = model$family,
               guard = guard, source_cancellation = if (chart == "cancellation")
                 unname(model$source[c("rho", "u", "v")]),
               order = options$order, dense = dense, directions = as.vector(directions),
               eps = options$eps, binary64 = options$output == "double",
               max_bits = options$max_bits, max_terms = options$max_terms, workers = workers)
  native_start <- proc.time()[["elapsed"]]
  result <- tryCatch(prabhakar_nll_joint_cpp(spec), error = .nj_reason)
  native_end <- proc.time()[["elapsed"]]
  if (identical(result$status, "INVALID_INPUT")) .nj_invalid(result$reason)
  if (identical(result$status, "CERTIFIED_POINT")) {
    format_block <- function(block) {
      for (nm in names(block)) {
        x <- block[[nm]]
        if (is.null(x)) next
        dims <- dim(x)
        if (options$output == "mpfr") {
          x <- shape_jet_mpfr(x, result$bits)
          if (!is.null(dims)) dim(x) <- dims
        }
        if (nm == "gradient") names(x) <- coords
        if (nm == "hessian") dimnames(x) <- list(coords, coords)
        if (nm == "hvp") dimnames(x) <- list(coords, colnames(directions))
        block[[nm]] <- x
      }
      block
    }
    if (options$output == "mpfr") {
      ends <- Rmpfr::mpfr(unlist(result$nll_interval, use.names = FALSE),
                          precBits = result$bits + 8L, base = 2L)
      result$nll_interval <- list(lower = ends[1L], upper = ends[2L])
    }
    result$value <- format_block(result$value)
    result$abs_error <- format_block(result$abs_error)
    if (length(result$method) == n) names(result$method) <- rownames(X)
    if (length(result$terms) == n) names(result$terms) <- rownames(X)
  }
  metadata$elapsed_seconds <- c(input = native_start - start, native = native_end - native_start,
                                 output = proc.time()[["elapsed"]] - native_end)
  c(result, metadata)
}

evaluate_pnd_nll_jet <- function(X, shape, location, scatter = NULL, log_cholesky = NULL,
                                 shape_chart = c("intrinsic", "unified", "simplex", "cancellation"), A = NULL,
                                 order = 2L, dense_hessian = TRUE, eps = "1e-12",
                                 output = c("double", "mpfr"), max_bits = 1024L, max_terms = 4096L, workers = 1L) {
  chart <- if (missing(shape_chart)) "intrinsic" else
    .nj_choice(shape_chart, c("intrinsic", "unified", "simplex", "cancellation"), "shape_chart")
  output <- if (missing(output)) "double" else output
  .nj_joint(X, shape, location, scatter, log_cholesky, chart, A,
            .nj_options(order, output, eps, max_bits, max_terms), dense_hessian, NULL, workers)
}
