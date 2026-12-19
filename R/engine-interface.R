pcm_abort <- function(status, reason, index = NULL, detail = NULL) {
  at <- if (is.null(index)) "" else paste0(" at element ", index)
  stop(structure(
    list(message = paste0(status, at, ": ", reason), call = NULL,
         status = status, reason = reason, index = index, detail = detail),
    class = c("prabhakar_error", "PN_error", "error", "condition")
  ))
}

pcm_plain_numeric <- function(x) {
  !is.object(x) && typeof(x) %in% c("integer", "double")
}

pcm_exact_vector <- function(x) {
  is.null(dim(x)) && !is.object(x) &&
    (pcm_plain_numeric(x) || is.character(x))
}

check_flag <- function(x, name) {
  if (!is.logical(x) || is.object(x) || !is.null(dim(x)) ||
      length(x) != 1L || is.na(x)) {
    pcm_abort("INVALID_INPUT", paste(name, "must be TRUE or FALSE"))
  }
}

check_controls <- function(control) {
  tryCatch(pcm_limits(control),
           error = function(e) pcm_abort("INVALID_INPUT", conditionMessage(e)))
}

# Preserve the exact stored numbers in MPFR columns. Base data.frame()
# otherwise tries to split their S4 representation into ordinary list elements.
evaluation_table <- function(value, abs_error, labels = NULL, receipts = NULL) {
  out <- structure(
    list(value = unname(value), abs_error = unname(abs_error)),
    row.names = .set_row_names(length(value)),
    class = "data.frame"
  )
  if (!is.null(labels)) out$label <- labels
  if (!is.null(receipts)) out$receipt <- receipts
  class(out) <- c("prabhakar_evaluation", "data.frame")
  out
}

print.prabhakar_evaluation <- function(x, ..., digits = getOption("digits")) {
  display <- x
  class(display) <- "data.frame"
  # A rounded decimal can look exactly like an excluded boundary.
  if (all(c("order","target","exists") %in% names(display)) &&
      is.numeric(display$order) && nrow(display)>0L)
    display$order <- sprintf("%.17g", display$order)
  if (all(c("lower.tail","log.p","iterations") %in% names(display)) &&
      nrow(display)>0L)
    for (key in intersect(c("p","q"),names(display)))
      if (is.numeric(display[[key]])) display[[key]] <- sprintf("%.17g",display[[key]])
  for (name in names(display)) {
    if (methods::is(display[[name]], "mpfr") && nrow(display) > 0L) {
      display[[name]] <- Rmpfr::formatMpfr(display[[name]], digits = digits, scientific = TRUE)
    }
  }
  if (!is.null(display$receipt)) {
    display$receipt <- vapply(display$receipt, function(row) {
      if (is.null(row)) return(NA_character_)
      paste0(row$method, " (", row$precision_bits, " bits)")
    }, character(1L))
  }
  print(display, ..., digits = digits)
  invisible(x)
}

native_failure <- function(e) {
  message <- conditionMessage(e)
  states <- c("INVALID_INPUT", "UNRESOLVED", "RESOURCE_EXHAUSTED", "INTERNAL_ERROR",
              "DERIVATIVE_UNDEFINED", "HESSIAN_UNAVAILABLE", "REPRESENTATION_LIMIT")
  for (state in states) {
    prefix <- paste0(state, ": ")
    if (startsWith(message, prefix)) {
      pcm_abort(state, substring(message, nchar(prefix) + 1L))
    }
  }
  stop(e)
}

# Combine scalar receipts without losing any mantissa bits on promotion.
receipt_vector <- function(rows, field, mpfr) {
  if (!mpfr) return(vapply(rows, `[[`, numeric(1L), field, USE.NAMES = FALSE))
  if (!length(rows)) return(Rmpfr::mpfr(numeric(), 53L))
  entries <- lapply(rows, function(row) {
    value <- row[[field]]
    if (methods::is(value, "mpfr")) value else Rmpfr::mpfr(value, 53L)
  })
  do.call(c, unname(entries))
}

evaluate_prabhakar <- function(x, alpha, beta, gamma, ..., log = FALSE,
                               tol = "1e-12", diagnostics = FALSE,
                               precision = c("double", "mpfr", "auto"),
                               control = NULL) {
  if (...length()) pcm_abort("INVALID_INPUT", "unexpected arguments in ...")
  if (!missing(log)) check_flag(log, "log")
  if (!missing(diagnostics)) check_flag(diagnostics, "diagnostics")
  precision <- if (missing(precision)) "double" else match.arg(precision)
  if (precision == "double" && is.null(control)) {
    result <- native_kernel(x, alpha, beta, gamma, tol, log, diagnostics)
    if (!is.null(result)) {
      if (!diagnostics) return(result)
      labels <- if (length(x) == length(result$value)) names(x)
      return(evaluation_table(result$value, result$abs_error, labels))
    }
  }
  args <- list(x = x, alpha = alpha, beta = beta, gamma = gamma, tol = tol)
  for (name in names(args)) {
    if (!pcm_exact_vector(args[[name]])) {
      pcm_abort("INVALID_INPUT", paste(name, "must be a numeric or exact character vector"))
    }
  }
  sizes <- lengths(args)
  size <- if (length(x)) max(sizes) else 0L
  if (any(sizes != 1L & sizes != size) || (!size && any(sizes[-1L] != 1L))) {
    pcm_abort("INVALID_INPUT", "supply scalar parameters or vectors of a common size")
  }
  labels <- if (length(x) == size) names(x)
  limits <- check_controls(control)
  pcm_need()
  old_prec <- options("flint.prec")
  on.exit(options(old_prec), add = TRUE)
  if (!size) {
    a <- pcm_pnd_scalar(alpha, "alpha")
    b <- pcm_pnd_scalar(beta, "beta")
    g <- pcm_pnd_scalar(gamma, "gamma")
    err <- pcm_pnd_scalar(tol, "tol")
    if (!pcm_lt(pcm_zero(), a) || !pcm_le(a, pcm_one()) ||
        !pcm_lt(pcm_zero(), g) || !pcm_le(a*g, b) || !pcm_lt(pcm_zero(), err)) {
      pcm_abort("INVALID_INPUT", "outside the CM domain or nonpositive tolerance")
    }
  }
  deadline <- proc.time()[["elapsed"]] + limits$max_seconds
  check <- function() proc.time()[["elapsed"]] < deadline
  format <- switch(precision, double = "binary64", mpfr = "mpfr", auto = "auto")
  rows <- lapply(seq_len(size), function(i) {
    pick <- function(z) z[[if (length(z) == 1L) 1L else i]]
    # The absolute value of a CM kernel is less than four. In log mode,
    # only the absolute error of the returned log is constrained by tol.
    row <- pcm_eval_one(pick(alpha), pick(beta), pick(gamma), pick(x),
                        if (log) 4L else pick(tol), if (log) pick(tol),
                        format, limits, check)
    if (!identical(row$status, "CERTIFIED_SUCCESS_CONDITIONAL_ON_IMPLEMENTATION_VALIDATION")) {
      pcm_abort(row$status, row$reason, i, row)
    }
    if (!check()) pcm_abort("RESOURCE_EXHAUSTED", "soft elapsed time limit", i)
    row
  })
  mpfr <- precision == "mpfr" || any(vapply(rows, function(row) {
    identical(row$precision_format, "mpfr")
  }, logical(1L)))
  value <- receipt_vector(rows, if (log) "log_value" else "value", mpfr)
  names(value) <- labels
  if (!diagnostics) return(value)
  error <- receipt_vector(rows, if (log) "log_bound" else "bound", mpfr)
  evaluation_table(value, error, labels, if (precision != "double") rows)
}

# All downstream density calculations use the same observations-by-rows layout.
coordinate_matrix <- function(x, location, scatter) {
  if (is.data.frame(x)) {
    valid <- vapply(x, function(z) pcm_plain_numeric(z) && is.null(dim(z)), logical(1L))
    if (!ncol(x) || !all(valid)) {
      pcm_abort("INVALID_INPUT", "every data-frame column must be numeric")
    }
    labels <- if (.row_names_info(x, 1L) > 0L) rownames(x)
    x <- as.matrix(x)
    rownames(x) <- labels
  }
  if (!pcm_plain_numeric(x) || (!is.null(dim(x)) && !is.matrix(x))) {
    pcm_abort("INVALID_INPUT", "x must be a numeric vector, matrix, or numeric data frame")
  }
  if (is.matrix(x)) {
    if (ncol(x) == 0L) pcm_abort("INVALID_INPUT", "x must have at least one column")
    return(x)
  }
  d <- if (!is.null(location)) length(location) else if (is.matrix(scatter)) nrow(scatter) else 1L
  if (d == 1L) return(matrix(x, ncol = 1L, dimnames = list(names(x), NULL)))
  if (!length(x) && d > 0L) return(matrix(numeric(), 0L, d))
  if (!d || length(x) != d) pcm_abort("INVALID_INPUT", "a multivariate point must have length d")
  matrix(x, nrow = 1L)
}

evaluate_pnd_density <- function(x, alpha = 0.5, beta = NULL, gamma = NULL,
                                 location = NULL, scatter = NULL, ..., log = FALSE,
                                 tol = "1e-12", diagnostics = FALSE, control = NULL,
                                 shape = NULL, family = NULL,
                                 method = c("density", "row_nll"), model = NULL) {
  if (!is.null(model)) {
    if (!missing(alpha) || !missing(beta) || !missing(gamma) ||
        !missing(location) || !missing(scatter) || !missing(shape) || !missing(family))
      pcm_abort("INVALID_INPUT", "model already specifies the geometry and shape")
    .pnd_check_model(model)
    shape <- model$input$shape
    family <- model$input$family
    location <- model$mu
    scatter <- model$Omega
  }
  .pnd_replay_guard(scatter, !is.null(shape) || !is.null(family), beta, gamma)
  method <- if (missing(method)) "density" else
    .nj_choice(method, c("density", "row_nll"), "method")
  if (method == "row_nll" && ((!isTRUE(log)) || (is.null(shape) && is.null(family))))
    pcm_abort("INVALID_INPUT", "row_nll requires log = TRUE and shape or family")
  if (...length()) pcm_abort("INVALID_INPUT", "unexpected arguments in ...")
  if (!missing(log)) check_flag(log, "log")
  if (!missing(diagnostics)) check_flag(diagnostics, "diagnostics")
  if (!is.null(shape) || !is.null(family)) {
    if (!missing(alpha) || !missing(beta) || !missing(gamma))
      pcm_abort("INVALID_INPUT", "choose either unified shape/family or legacy alpha, beta, gamma")
    law <- .pnd_unified_shape(shape, family)
    points <- coordinate_matrix(x, location, scatter)
    if (anyNA(points)) pcm_abort("INVALID_INPUT", "x must not contain NA or NaN")
    if (method == "row_nll")
      return(.pnd_row_log(points, location, scatter, law, tol, diagnostics, control))
    return(.pnd_unified_density(points, location, scatter, law, tol, log, diagnostics, control))
  }
  if (is.data.frame(x)) x <- coordinate_matrix(x, location, scatter)
  if (is.null(control) && !is.null(tol)) {
    result <- native_density(x, alpha, beta, gamma, location, scatter, tol, log, diagnostics)
    if (!is.null(result)) {
      if (!diagnostics) return(result)
      return(evaluation_table(result$value, result$abs_error, names(result$value)))
    }
  }
  points <- coordinate_matrix(x, location, scatter)
  if (anyNA(points)) pcm_abort("INVALID_INPUT", "x must not contain NA or NaN")
  evaluate_density_portable(points, location, scatter, alpha, beta, gamma,
                            tol, log, diagnostics, control)
}

sample_pnd <- function(n, alpha = 0.5, beta = NULL, gamma = NULL, location = NULL,
                       scatter = NULL, ..., dimension = NULL, shape = NULL, family = NULL, model = NULL) {
  if (!is.null(model)) {
    if (!missing(alpha) || !missing(beta) || !missing(gamma) ||
        !missing(location) || !missing(scatter) || !missing(shape) || !missing(family) || !missing(dimension))
      pcm_abort("INVALID_INPUT", "model already specifies the geometry and shape")
    .pnd_check_model(model)
    shape <- model$input$shape
    family <- model$input$family
    location <- model$mu
    scatter <- model$Omega
  }
  .pnd_replay_guard(scatter, !is.null(shape) || !is.null(family), beta, gamma)
  if (...length()) pcm_abort("INVALID_INPUT", "unexpected arguments in ...")
  if (!is.null(shape) || !is.null(family)) {
    if (!missing(alpha) || !missing(beta) || !missing(gamma))
      pcm_abort("INVALID_INPUT", "choose either unified shape/family or legacy alpha, beta, gamma")
    law <- .pnd_unified_shape(shape, family)
    sample <- tryCatch(native_unified_sample(n, dimension, location, scatter, law$family,
                                             law$a, law$alpha, law$delta, law$weight),
                       error = native_failure)
  } else {
    sample <- tryCatch(native_sample(n, dimension, location, scatter, alpha, beta, gamma),
                       error = native_failure)
  }
  labels <- names(location)
  if (is.null(labels)) labels <- colnames(scatter)
  if (!is.null(labels)) colnames(sample) <- labels
  sample
}

# A row selection keeps a receipt only when every column remains intact.
# Data-frame coercion and replacement turn the result into user-owned data.
.strip_eval_attrs <- function(x) {
    for (key in c("rounded_zero","log_zero_indices","model","conversion","method","fallback"))
        attr(x,key) <- NULL
    x
}

.plain_eval <- function(x) {
    if (!inherits(x,"prabhakar_evaluation")) return(x)
    class(x) <- "data.frame"
    .strip_eval_attrs(x)
}

"names<-.prabhakar_evaluation" <- function(x, value) {
    x <- .plain_eval(x)
    names(x) <- value
    x
}
"dimnames<-.prabhakar_evaluation" <- function(x, value) {
    x <- .plain_eval(x)
    dimnames(x) <- value
    x
}
"row.names<-.prabhakar_evaluation" <- function(x, value) {
    x <- .plain_eval(x)
    row.names(x) <- value
    x
}
as.data.frame.prabhakar_evaluation <- function(x, row.names=NULL, optional=FALSE, ...) {
    as.data.frame(.plain_eval(x),row.names=row.names,optional=optional,...)
}

"[.prabhakar_evaluation" <- function(x, i, j, ..., drop) {
    rows <- (nargs() - !missing(drop)) >= 3L && !missing(i)
    out <- NextMethod("[")
    if (!inherits(out,"prabhakar_evaluation")) {
        # With drop=TRUE a single row can turn into a list that still
        # carries stale data.frame attributes from before the selection.
        if (is.list(out) && !is.object(out)) out <- .strip_eval_attrs(out)
        return(out)
    }
    if (!identical(names(out),names(x))) return(.plain_eval(out))
    # Match data.frame row selection, including partial row names. Missing or
    # out-of-range subscripts introduce rows which have never been evaluated.
    pos <- seq_len(nrow(x))
    if (rows) {
        if (is.character(i)) i <- pmatch(i,row.names(x),duplicates.ok=TRUE)
        pos <- pos[i]
        if (length(pos)!=nrow(out) || anyNA(pos)) return(.plain_eval(out))
    }
    # [.data.frame can drop extra attributes when j selects every column.
    for (key in c("model","conversion","method"))
        attr(out,key) <- attr(x,key,exact=TRUE)
    for (key in c("rounded_zero","log_zero_indices")) {
        idx <- attr(x,key,exact=TRUE)
        if (!is.null(idx)) {
            hit <- which(pos %in% idx)
            attr(out,key) <- if (length(hit)) hit else NULL
        }
    }
    fb <- attr(x,"fallback",exact=TRUE)
    if (!is.null(fb)) {
        at <- match(pos,fb[["index"]])
        keep <- which(!is.na(at))
        if (length(keep)) {
            fb <- fb[at[keep],,drop=FALSE]
            fb[["index"]] <- keep
            row.names(fb) <- NULL
        } else fb <- NULL
        attr(out,"fallback") <- fb
    }
    out
}

rbind.prabhakar_evaluation <- function(..., deparse.level = 1) {
    args <- list(...)
    intact <- all(vapply(args, function(z)
        is.null(z) || inherits(z,"prabhakar_evaluation"), logical(1L)))
    dots <- lapply(args, .plain_eval)
    # R ordinarily rounds doubles when a character batch is present.
    # Preserve exact dyadics, or refuse if their text would exceed the
    # public input cap. Never change an order across a strict boundary.
    for (field in c("order","x","p","q")) {
        if (any(vapply(dots, function(u) is.data.frame(u) &&
                       is.character(u[[field]]),logical(1L)))) {
            for(i in seq_along(dots)) {
                u <- dots[[i]]
                if (!is.data.frame(u) || !is.numeric(u[[field]])) next
                o <- u[[field]]
                if (any(!is.finite(o))) .bad("Mixed exact columns require finite numeric input.")
                txt <- if (length(o)) as.character(gmp::as.bigq(o)) else character()
                if (any(nchar(sub("/.*$", "", txt)) > 180L |
                        nchar(sub("^.*/", "", txt)) > 180L))
                    .bad("Mixed inputs exceed exact text limits.", "RESOURCE_EXHAUSTED")
                dots[[i]][[field]] <- txt
            }
        }
    }
    # Base rbind.data.frame chooses its storage from the first batch.
    # A double column followed by MPFR can otherwise become a list of
    # unwrapped mpfr1 elements. Promote before combining in either order.
    for (key in c("value","abs_error")) {
        multi <- vapply(dots, function(u)
            is.data.frame(u) && methods::is(u[[key]],"mpfr"), logical(1L))
        if (any(multi)) for (i in which(!multi)) {
            if (is.data.frame(dots[[i]]) && is.numeric(dots[[i]][[key]]))
                dots[[i]][[key]] <- Rmpfr::mpfr(dots[[i]][[key]],53L)
        }
    }
    out <- do.call(base::rbind.data.frame, c(dots,list(deparse.level=deparse.level)))
    # Retain dispatch for nested evaluation table binds. The order, scale and
    # status travel with each row. No combined batch owns a law receipt.
    if (intact && all(c("value","abs_error") %in% names(out)) &&
        ("receipt" %in% names(out) ||
         all(c("n","d","order","status","precision_bits","recovered") %in% names(out)) ||
         all(c("x","squared","log","status") %in% names(out)) ||
         all(c("index","squared","log","status") %in% names(out)) ||
         (any(c("p","q") %in% names(out)) &&
          all(c("lower.tail","log.p","status","iterations") %in% names(out))) ||
         all(c("order","target","log","exists","status") %in% names(out))))
        class(out) <- c("prabhakar_evaluation","data.frame")
    out
}
"$<-.prabhakar_evaluation" <- function(x, name, value) {
    x <- .plain_eval(x)
    x[[name]] <- value
    x
}
"[<-.prabhakar_evaluation" <- function(x, i, j, ..., value) {
    x <- .plain_eval(x)
    NextMethod("[<-")
}
"[[<-.prabhakar_evaluation" <- function(x, ..., value) {
    x <- .plain_eval(x)
    NextMethod("[[<-")
}
