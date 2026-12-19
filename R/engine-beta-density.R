# Certified beta integral in the portable density path. For c=z+k-1 and
# y=ct, log(1-y/c) <= -y/c bounds the rescaled integrand by y^(s-1)exp(-y).
# Integrating in log-density units also avoids dyadic conversion of a tiny
# regularized kernel or its potentially enormous reciprocal normalization.
pcm_pnd_beta_point <- function(radius, shape, get_norm, tolerance, log_scale,
                               precisions, check) {
  zero <- pcm_zero()
  one <- pcm_one()
  k <- shape$b - shape$g
  left <- one / pcm_two()^32L
  right <- flint::fmpq(128L)
  for (bits in unique(c(precisions[1L], utils::tail(precisions, 1L)))) {
    if (!check()) return(NULL)
    flint::flintPrec(bits)
    answer <- tryCatch({
      norm <- get_norm(bits, FALSE)
      z <- if (is.null(norm$mean)) radius else radius / norm$mean$lo
      # On the beta face the mean is the exact rational a/b.
      c0 <- z + k - one
      s <- pcm_ball(shape$g)
      kb <- pcm_ball(k)
      cc <- flint::acb(real = pcm_ball(c0))
      slope <- flint::acb(real = pcm_ball(z / c0))
      s1 <- flint::acb(real = s - 1L)
      k1 <- flint::acb(real = kb - 1L)
      integrand <- function(y, param, order, prec) {
        shift <- -y / cc
        # Both principal logarithms are holomorphic on these balls.
        if (!check() || !pcm_true(flint::Real(y) > 0L) ||
            !pcm_true(1L + flint::Real(shift) > 0L))
          return(flint::acb(real = flint::arb(NaN)))
        exp(s1 * log(y) - slope * y + k1 * log1p(shift))
      }
      goal <- 2^-min(96L, bits %/% 2L)
      value <- suppressWarnings(flint::acb_integrate(integrand,
        flint::acb(real = pcm_ball(left)), flint::acb(real = pcm_ball(right)),
        param = integer(1L), rtol = goal, atol = goal,
        control = list(eval.limit = 2500L), prec = bits))
      if (!pcm_true(all(is.finite(value)))) stop("beta quadrature did not enclose a finite value")
      imaginary <- pcm_interval(flint::Imag(value))
      if (!pcm_le(imaginary$lo, zero) || !pcm_le(zero, imaginary$hi))
        stop("beta quadrature imaginary interval excludes zero")
      # The omitted positive integral is bounded by l^s/s below l and by
      # exp(-64) * 2^s Gamma(s) above 128. Here k>=172 gives c>=171.
      tail <- exp(s * log(pcm_ball(left))) / s +
        exp(s * log(flint::arb(2L)) + lgamma(s) - 64L)
      positive <- pcm_interval(flint::Real(value))
      positive$hi <- positive$hi + pcm_interval(tail)$hi
      if (!pcm_lt(zero, positive$lo)) stop("beta integral lower bound did not establish positivity")
      log_j <- pcm_log_interval(positive, bits)
      prefactor <- pcm_interval(norm$log_ball - s * log(pcm_ball(c0)) - lgamma(s) - lgamma(kb))
      interval <- list(lo = prefactor$lo + log_j$lo, hi = prefactor$hi + log_j$hi)
      if (!log_scale) {
        exp_endpoint <- function(x) pcm_pnd_exp_enclosure(pcm_ball(x), list(lo = x, hi = x))
        interval <- list(lo = exp_endpoint(interval$lo)$lo, hi = exp_endpoint(interval$hi)$hi)
      }
      pair <- pcm_certify_pair(interval, tolerance, "binary64", bits)
      if (isTRUE(pair$ok)) list(value = pair$value, abs_error = pair$bound)
    }, error = function(e) NULL)
    if (!is.null(answer) && check()) return(answer)
  }
  NULL
}
