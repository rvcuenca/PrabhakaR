# Large points on the CM domain. See inst/validation/large-ray.md.
pcm_large_ray <- function(inp, fmt, p, counts) {
  Q <- flint::fmpq
  B <- flint::arb
  a <- inp$a
  g <- inp$g
  delta <- inp$b - a*g
  half <- Q("1/2")
  z <- B(inp$x)
  threshold <- Q(10L)^(-20L)
  target <- if (is.null(inp$elog)) inp$eps else inp$elog
  n <- if (pcm_lt(target,threshold)) 64L else 16L
  k <- Q(seq_len(n) - 1L)
  t <- delta - a*k
  rg <- flint::arb_hypgeom_rgamma(B(t))
  ix <- which(t <= 0L)
  if (length(ix)) {
    # Exact distance to the nearest pole before rounding.
    h <- floor(t[ix] + half)
    s <- sin(flint::arb_const_pi() * B(t[ix] - h))
    sign <- B(1L - 2L*(h %% 2L))
    rg[ix] <- sign*s*flint::arb_hypgeom_gamma(B(1L-t[ix]))/flint::arb_const_pi()
  }
  acoef <- cumprod(B(g+k)/z)
  start <- rg[1L] + sum(rg[-1L]*cumprod(-B((g+k)/(1L+k))/z)[-n])
  if (pcm_le(delta,half)) {
    error <- 4L*B(delta + n*pcm_min(a,1L-a))*acoef[n] + B(Q(2L)^(-50000L))
  } else {
    error <- 792L*rg[1L]*acoef[n]*B(pcm_max(delta,Q(1L))+65L)^n
  }
  if (!pcm_true(start > error)) return(NULL)
  logscale <- -B(g)*log(z)
  lo <- log(start-error) + logscale
  hi <- log(start+error) + logscale
  J <- list(lo=pcm_interval(lo)$lo,hi=pcm_interval(hi)$hi)
  if (!pcm_le(J$lo,J$hi)) stop("inconsistent large-ray endpoints")
  counts$large_ray_terms <- n
  if (!is.null(inp$elog) && identical(fmt,"binary64")) {
    mid <- (J$lo+J$hi)/2L
    best <- pcm_return_q(pcm_binary64_nearest(mid,p))
    if (pcm_lt(inp$elog + (J$hi-J$lo)/2L, abs(mid-best))) {
      return(pcm_fail("REPRESENTATION_LIMIT",
        "no binary64 log center can attain tol; use precision = 'mpfr' or 'auto'",
        method="large_ray_log",enclosure=pcm_interval_text(J),counters=counts))
    }
  }
  # Avoid forming enormous exact denominators on underflow. The log and
  # value brackets are separately valid for the identical input.
  if (pcm_le(J$hi,Q(-800L)) && pcm_le(Q(2L)^(-1075L),inp$eps)) {
    I <- list(lo=Q(0L),hi=Q(2L)^(-1075L))
  } else {
    I <- list(lo=pcm_max(Q(0L),pcm_interval(exp(lo))$lo),
              hi=pcm_interval(exp(hi))$hi)
  }
  value <- pcm_certify_pair(I,inp$eps,fmt,p)
  if (!value$ok) return(NULL)
  ld <- NULL
  if (!is.null(inp$elog)) {
    ld <- pcm_certify_pair(J,inp$elog,value$format,p)
    if (!ld$ok && identical(fmt,"auto") && identical(value$format,"binary64")) {
      value <- pcm_certify_pair(I,inp$eps,"mpfr",p)
      ld <- pcm_certify_pair(J,inp$elog,"mpfr",p)
    }
    if (!ld$ok || !value$ok) return(NULL)
  }
  verified <- list(value=value,log=ld,log_interval=if(!is.null(inp$elog)) J)
  pcm_public_success(verified,I,a,inp$b,g,inp$x,"large_ray",p,counts,
                     inp$eps,inp$elog,fmt)
}
