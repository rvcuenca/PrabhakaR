shape_jet_mpfr <- function(x, bits) {
  x <- as.vector(x)
  z <- Rmpfr::mpfr(x, precBits = bits + 8L, base = 2L)
  if (any(!is.finite(z)) || any((z == 0) != (x == "0")))
    pcm_abort("REPRESENTATION_LIMIT", "MPFR conversion changed the certified dyadic payload")
  z
}

shape_jet_integer <- function(x, name, lower, upper) {
  if (!pcm_plain_numeric(x) || !is.null(dim(x)) || length(x) != 1L ||
      !is.finite(x) || x < lower || x > upper || x != trunc(x))
    pcm_abort("INVALID_INPUT", paste(name, "must be an integer in", lower, "through", upper))
  as.integer(x)
}
