# Adaptive FLINT/MPFR enclosure engine from PrabhakarCM 0.1.32.9104.
pcm_fail <- function(status, reason, method = NA_character_,
                     enclosure = NULL, counters = NULL) {
  structure(list(status = status, reason = reason, method = method,
                 enclosure = enclosure, counters = counters),
            class = "prabhakar_receipt")
}

pcm_resource_stop <- function(message) {
  cond <- structure(list(message=message,call=NULL),
                    class=c("pcm_resource_exhausted","error","condition"))
  stop(cond)
}

pcm_need <- function() {
  for (pkg in c("flint", "Rmpfr")) {
    if (!requireNamespace(pkg, quietly = TRUE))
      stop(sprintf("DEPENDENCY_UNAVAILABLE: %s", pkg))
  }
  if (utils::packageVersion("flint") < "0.1.5")
    stop("DEPENDENCY_UNAVAILABLE: requires flint >= 0.1.5")
  if (utils::packageVersion("Rmpfr") < "1.1.3")
    stop("DEPENDENCY_UNAVAILABLE: requires Rmpfr >= 1.1-3")
  invisible(TRUE)
}

# Exact rational comparisons must never mix in an R double.
pcm_q <- function(x, max_digits = 180L, max_exponent = 4096L) {
  if (methods::is(x, "fmpq")) {
    if (length(x) != 1L) stop("rational input must be scalar")
    return(x)
  }
  if (is.numeric(x) && !is.complex(x)) {
    if (length(x) != 1L || !is.finite(x)) stop("invalid numeric input")
    # Binary64 input names mean their exact stored binary64 value.
    return(flint::fmpq(x))
  }
  if (!is.character(x) || length(x) != 1L || is.na(x))
    stop("exact input must be a decimal/rational string or finite scalar double")
  if (nchar(x,type="bytes") > 2L*max_digits + 32L)
    pcm_resource_stop("exact encoding exceeds resource byte cap")
  s <- trimws(x)
  if (grepl("^[+-]?[0-9]+/[+-]?[0-9]+$", s)) {
    nd <- strsplit(s, "/", fixed = TRUE)[[1L]]
    if (nchar(nd[1L]) > max_digits || nchar(nd[2L]) > max_digits)
      pcm_resource_stop("valid rational exceeds digit limit")
    # FLINT's integer-string constructor may interpret leading zero as an
    # alternative radix (e.g. "017" becomes 15), or reject "008".
    # Normalize *both* signed integers as BASE TEN before invoking FLINT.
    # Preserve the original encoding-length resource policy above.
    pcm_decimal_integer <- function(t) {
      neg <- startsWith(t, "-")
      digits <- sub("^[+-]", "", t)
      digits <- sub("^0+", "", digits)
      if (!nzchar(digits)) return("0")
      if (neg) paste0("-", digits) else digits
    }
    numerator <- pcm_decimal_integer(nd[1L])
    denominator <- pcm_decimal_integer(nd[2L])
    if (identical(denominator, "0")) stop("zero denominator")
    # Canonical denominator positive. This also removes -0 on numerator.
    if (startsWith(denominator, "-")) {
      denominator <- substring(denominator, 2L)
      if (!identical(numerator, "0")) {
        if (startsWith(numerator, "-")) {
          numerator <- substring(numerator, 2L)
        } else {
          numerator <- paste0("-", numerator)
        }
      }
    }
    return(flint::fmpq(num = numerator, den = denominator))
  }
  pat <- "^([+-]?)([0-9]*)(?:\\.([0-9]*))?(?:[eE]([+-]?[0-9]+))?$"
  m <- regmatches(s, regexec(pat, s, perl = TRUE))[[1L]]
  if (!length(m)) stop("invalid decimal input")
  if (length(m) < 5L) m <- c(m,rep("",5L-length(m)))
  int <- m[3L]; frac <- m[4L]
  if (!(nchar(int) + nchar(frac) > 0L)) stop("missing decimal digits")
  e_txt <- m[5L]
  e <- if (identical(e_txt, "")) 0L else suppressWarnings(as.integer(e_txt))
  if (is.na(e) || abs(e) > max_exponent)
    pcm_resource_stop("valid decimal exponent exceeds resource limit")
  digits <- paste0(int, frac)
  digits <- sub("^0+", "", digits)
  if (!nzchar(digits)) digits <- "0"
  if (nchar(digits) > max_digits)
    pcm_resource_stop("valid decimal exceeds digit limit")
  if (identical(m[2L], "-")) digits <- paste0("-", digits)
  q <- flint::fmpq(num = digits, den = "1")
  shift <- as.integer(e - nchar(frac))
  if (shift > 0L) q <- q * flint::fmpq(10L)^shift
  if (shift < 0L) q <- q / (flint::fmpq(10L)^(-shift))
  q
}


# Parse exact canonical *internal certificate* strings, never user inputs.
# The public pcm_q() 180-digit/392-byte resource policy remains unchanged.
pcm_internal_q <- function(s, max_bytes = 16384L) {
  if (!is.character(s) || length(s) != 1L || is.na(s) ||
      nchar(s,type="bytes") > max_bytes)
    stop("internal rational certificate resource cap")
  fields <- strsplit(s,"/",fixed=TRUE)[[1L]]
  if (length(fields) != 2L ||
      !grepl("^-?(0|[1-9][0-9]*)$",fields[[1L]]) ||
      !grepl("^[1-9][0-9]*$",fields[[2L]]) ||
      identical(fields[[1L]],"-0"))
    stop("noncanonical internal rational certificate")
  z <- flint::fmpq(num=fields[[1L]],den=fields[[2L]])
  if (!identical(pcm_string(z),s))
    stop("internal certificate not in lowest terms")
  z
}
pcm_true <- function(x) {
  b <- as.logical(x)
  length(b) == 1L && !is.na(b) && b
}
pcm_eq <- function(x, y) pcm_true(x == y)
pcm_lt <- function(x, y) pcm_true(x < y)
pcm_le <- function(x, y) pcm_true(x <= y)
pcm_max <- function(a, b) if (pcm_lt(a, b)) b else a
pcm_min <- function(a, b) if (pcm_lt(a, b)) a else b
pcm_zero <- function() flint::fmpq(0L)
pcm_one <- function() flint::fmpq(1L)
pcm_two <- function() flint::fmpq(2L)
pcm_string <- function(q) {
  paste0(trimws(as.character(flint::Num(q))), "/", trimws(as.character(flint::Den(q))))
}

# Bound the exponent before turning an Arb midpoint or radius into a
# rational. Even a tiny nonzero radius can require an enormous denominator.
# A mag converted directly to double may saturate at 2^-1000. Convert it
# to arf at sufficient precision first. With directed rounding, even an
# arbitrary underflow can give a nonzero subnormal. Only use the fast
# check strictly inside the normal binary64 range.
pcm_dyadic_conversion_guard <- function(v, max_abs_exp10 = 2048L,
                                        radius_bits = 0L) {
  if (methods::is(v,"mag")) v <- flint::arf(v,prec=64L,rnd="N")
  if (!methods::is(v,"arf") || length(v)!=1L)
    pcm_resource_stop("dyadic conversion class unsupported")
  d <- suppressWarnings(as.numeric(v))
  if (max_abs_exp10 >= 324L && is.finite(d) &&
      abs(d) > .Machine$double.xmin && abs(d) < .Machine$double.xmax)
    return(invisible(TRUE))
  if (pcm_true(v == flint::arf(0L))) return(invisible(TRUE))
  # Compare the original magnitude with inward-rounded decimal limits.
  # Neither a printed exponent nor a binary64 approximation is a bound.
  ten <- flint::fmpq(10L)
  cutoff <- ten^(-max_abs_exp10)
  if (radius_bits > 0L) cutoff <- cutoff / pcm_two()^radius_bits
  lower <- flint::arf(cutoff,prec=64L,rnd="U")
  upper <- flint::arf(ten^(max_abs_exp10+1L),prec=64L,rnd="D")
  magnitude <- abs(v)
  if (!pcm_le(lower,magnitude) || !pcm_lt(magnitude,upper)) {
    # Distinct from nonfinite/invalid input: a valid represented value may
    # simply exceed the exact-rational resource contract.
    cond <- structure(list(message="DYADIC_RATIONAL_EXPONENT_BUDGET", call=NULL),
                      class=c("pcm_dyadic_budget", "pcm_resource_exhausted",
                              "error", "condition"))
    stop(cond)
  }
  invisible(TRUE)
}

pcm_interval <- function(z) {
  if (!pcm_true(all(is.finite(z)))) stop("nonfinite Arb ball")
  midpoint <- flint::Mid(z)
  radius <- flint::Rad(z)
  pcm_dyadic_conversion_guard(midpoint)
  # A p-bit ball can have radius at the scale of its midpoint times
  # 2^-p. Allow this bounded shift only for the lower radius cutoff,
  # with the same 100000-bit ceiling as the working precision controls.
  pcm_dyadic_conversion_guard(radius,
      radius_bits=min(100000L,flint::flintPrec()))
  m <- flint::fmpq(midpoint)
  r <- flint::fmpq(radius)
  if (!pcm_le(pcm_zero(), r)) stop("negative ball radius")
  list(lo = m-r, hi = m+r)
}
pcm_intersect <- function(A, B) {
  L <- pcm_max(A$lo, B$lo)
  U <- pcm_min(A$hi, B$hi)
  if (pcm_lt(U, L)) stop("EMPTY_CERTIFIED_INTERSECTION")
  list(lo = L, hi = U)
}
pcm_interval_text <- function(I) {
  if (is.null(I)) return(NULL)
  list(lower = pcm_string(I$lo), upper = pcm_string(I$hi))
}

pcm_ball <- function(q) {
  # With flint 0.1.5 fmpq -> arb uses GLOBAL flintPrec(), not prec=.
  # A caller must establish the precision scope first.
  if (!methods::is(q, "fmpq")) stop("pcm_ball requires exact fmpq")
  flint::arb(q)
}

pcm_defaults <- function() {
  list(precision_start = 128L, precision_step = 128L,
       precision_max = 640L, taylor_pairs = 96L, kummer_terms = 512L,
       max_nodes = 96L, opc_log_refine_nodes = 8L,
       max_plans = 8L, max_seconds = 35,
       opc = TRUE, opc_universal = TRUE,
       opc_m4 = FALSE, # opt-in: M2 x-dependent strips and minimal N
       opc_fixed = TRUE, # guarded rational fixed-plan budget
       opc_universal_max_nodes = 256L,
       fallback = FALSE, hankel = FALSE,
       hankel_max_power = 16L, hankel_eval_limit = 600L,
       hankel_dispatch = "hankel_first",
       dispatch_taylor_prefer_pairs = 16L)
}
pcm_limits <- function(z) {
  defaults <- pcm_defaults()
  if (is.null(z)) return(defaults)
  if (!is.list(z) || is.null(names(z)) || anyDuplicated(names(z)) ||
      any(!names(z) %in% names(defaults))) stop("invalid resource-limit names")
  for (nm in names(z)) defaults[[nm]] <- z[[nm]]
  for (nm in c("precision_start", "precision_step", "precision_max",
               "taylor_pairs", "kummer_terms", "max_nodes",
               "opc_universal_max_nodes", "opc_log_refine_nodes", "max_plans",
               "hankel_max_power", "hankel_eval_limit",
               "dispatch_taylor_prefer_pairs")) {
    v <- defaults[[nm]]
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) ||
        v != floor(v) ||
        v < (if (identical(nm, "opc_log_refine_nodes")) 0L else 1L) ||
        v > 100000L)
      stop(paste("invalid limit:", nm))
    defaults[[nm]] <- as.integer(v)
  }
  if (defaults$precision_start < 64L ||
      defaults$precision_max < defaults$precision_start)
    stop("precision limits inconsistent")
  if (!is.numeric(defaults$max_seconds) ||
      length(defaults$max_seconds) != 1L ||
      !is.finite(defaults$max_seconds) || defaults$max_seconds <= 0 ||
      defaults$max_seconds > 3600) stop("invalid max_seconds")
  if (!is.character(defaults$hankel_dispatch) ||
      length(defaults$hankel_dispatch) != 1L ||
      is.na(defaults$hankel_dispatch) ||
      !(defaults$hankel_dispatch %in% c("hankel_first", "cost_aware", "guarded")))
    stop("invalid Hankel dispatch policy")
  if (defaults$dispatch_taylor_prefer_pairs > 256L)
    stop("invalid Taylor preference threshold")
  if (defaults$hankel_max_power > 32L ||
      defaults$hankel_eval_limit > 2000L)
    stop("invalid Hankel work limit")
  for (nm in c("opc", "opc_universal", "opc_m4", "opc_fixed", "fallback", "hankel"))
    if (!is.logical(defaults[[nm]]) || length(defaults[[nm]]) != 1L ||
        is.na(defaults[[nm]])) stop(paste("invalid limit:", nm))
  defaults
}

pcm_source_jensen <- function(a, b, g, x, p) {
  ba <- pcm_ball(a); bb <- pcm_ball(b); bg <- pcm_ball(g); bx <- pcm_ball(x)
  U0 <- flint::arb_hypgeom_rgamma(bb, prec = p)
  ratio <- bg * flint::arb_hypgeom_gamma(bb, prec = p) *
    flint::arb_hypgeom_rgamma(bb+ba, prec = p)
  J <- U0 * exp(-bx * ratio)
  # The zero lower bound follows directly from complete monotonicity.
  # It may be weaker than Jensen but does not require materializing an
  # astronomical exact-rational denominator. Catch ONLY this budget error.
  Ji <- tryCatch(pcm_interval(J), pcm_dyadic_budget=function(e) NULL)
  Ui <- pcm_interval(U0)
  if (is.null(Ji)) return(list(lo=pcm_zero(), hi=Ui$hi))
  if (pcm_lt(Ui$hi, Ji$lo)) stop("Jensen bounds inconsistent")
  list(lo = pcm_max(pcm_zero(), Ji$lo), hi = Ui$hi)
}

pcm_source_special <- function(a, b, g, x, p) {
  bb <- pcm_ball(b)
  if (pcm_eq(x, pcm_zero()))
    return(pcm_interval(flint::arb_hypgeom_rgamma(bb, prec=p)))
  if (pcm_eq(a, pcm_one()) && pcm_eq(b,g)) {
    z <- exp(-pcm_ball(x)) * flint::arb_hypgeom_rgamma(bb, prec=p)
    return(pcm_interval(z))
  }
  NULL
}

# max_terms is a TRUE total-term cap, counting k=0 as the first term.
# The gate only skips an expensive output check when an exact necessary
# SOURCE-WIDTH test fails. It never infers a successful certificate itself.
pcm_source_kummer_budgeted <- function(I,b,g,x,p,max_terms,check,
                                       on_step,eps_abs,eps_log) {
  if (!pcm_lt(g,b) || !pcm_lt(pcm_zero(),g))
    stop("positive Kummer branch requires beta>gamma>0")
  if (!is.numeric(max_terms) || length(max_terms) != 1L ||
      !is.finite(max_terms) || max_terms != floor(max_terms) ||
      max_terms < 1L || max_terms > 100000L)
    stop("invalid Kummer term cap")
  # For n=0,...,max_terms-1, a geometric tail is admissible only when
  # x/(n+2)<1. If x>=max_terms+1, no iteration in this bounded arm can
  # construct such a certificate. Do not spend work forming huge terms.
  if (!pcm_lt(x, flint::fmpq(as.integer(max_terms)+1L)))
    return(list(interval=I, terms=0L, accepted=NULL,
                gate_skips=0L, certification_attempts=0L))
  delta <- b-g
  t <- pcm_one(); S <- pcm_one()
  completed <- 0L; gate_skips <- 0L; certification_attempts <- 0L
  scale <- exp(-pcm_ball(x))*flint::arb_hypgeom_rgamma(pcm_ball(b),prec=p)
  for (n in seq.int(0L,as.integer(max_terms)-1L)) {
    if (!check()) break
    next_term <- t*(delta+flint::fmpq(n))*x /
      ((b+flint::fmpq(n))*flint::fmpq(n+1L))
    ratio_bound <- x/flint::fmpq(n+2L)
    if (pcm_lt(ratio_bound,pcm_one())) {
      tail <- next_term/(pcm_one()-ratio_bound)
      L <- pcm_interval(scale*pcm_ball(S))$lo
      U <- pcm_interval(scale*pcm_ball(S+tail))$hi
      I <- pcm_intersect(I,list(lo=L,hi=U))
      W <- I$hi-I$lo
      absolute_possible <- pcm_le(W,pcm_two()*eps_abs)
      # If logarithmic success were possible, then necessarily
      #   W/U <= log(U/L) <= 2*eps_log.
      # This is used only to avoid futile output conversions.
      log_possible <- is.null(eps_log) ||
        (pcm_lt(pcm_zero(),I$lo) &&
           pcm_le(W/I$hi,pcm_two()*eps_log))
      if (absolute_possible && log_possible) {
        certification_attempts <- certification_attempts+1L
        accepted <- on_step(I)
        if (!is.null(accepted))
          return(list(interval=I,terms=as.integer(n+1L),
                      accepted=accepted,gate_skips=gate_skips,
                      certification_attempts=certification_attempts))
      } else {
        gate_skips <- gate_skips+1L
      }
    }
    S <- S+next_term; t <- next_term
    completed <- completed+1L
  }
  list(interval=I,terms=completed,accepted=NULL,
       gate_skips=gate_skips,certification_attempts=certification_attempts)
}

# ------------------------------------------------------------------------
# Optional positive Hankel real-integral method (general parameter region)
# ------------------------------------------------------------------------
# A precise identity for 0<alpha<1, 0<beta<=1, beta>=alpha*gamma, x>0:
#   delta = beta-alpha*gamma in [0,1)
#   F = 1/pi * integral_0^infty exp(-r) r^(-delta)
#        sin(pi*delta+gamma*theta(r)) / |x+r^alpha exp(i*pi*alpha)|^gamma dr
#   theta(r) = Arg(x+r^alpha exp(i*pi*alpha)) in (0,pi*alpha).
# Its integrand is NONNEGATIVE since 0<=delta+gamma*theta/pi<=beta<=1.
# This follows by deforming the exact Prabhakar inverse-Laplace Hankel
# integral, for which (s^alpha+x) has no zeros on the principal cut
# domain when alpha<1. No residue term occurs. Integrability at 0 uses
# delta<1; infinity uses exp(-r). This is an identity, not an asymptotic.
#
# For alpha<=1/2, |x+r^alpha exp(i*pi*alpha)| >= x. Hence for R>=1:
#   0 <= integral_R^infty integrand dr
#      <= exp(-R) R^(-delta)/(pi*x^gamma).
# The right-hand bound holds because r^(-delta) is nonincreasing.
#
# For rational alpha,delta, find an INTEGER q<=max_power such that
# m=q*alpha, k=q*(1-delta)-1 are NONNEGATIVE INTEGERS.
# Under r=u^q, the integrand is analytic at u=0. For complex u:
#   h(u) = q/(2*pi*i) exp(-u^q) u^k
#        *[ exp(i*pi*delta)/(x+u^m exp(-i*pi*alpha))^gamma
#          -exp(-i*pi*delta)/(x+u^m exp(i*pi*alpha))^gamma ].
# On the positive real axis this is exactly the positive real integrand.
# For arb/acb integration, all complex powers are principal and the
# callback refuses ellipse evaluations unless the log arguments have
# strictly positive real parts; this is a SUFFICIENT holomorphy guard.
# An indeterminate callback ball leads to conservative bisection/refusal.
# No use of |z|, Im(z), Arg(z) in the analytic integrand callback.
#
# The finite integral is enclosed by FLINT acb_integrate (Petras-type
# validated quadrature), NOT a two-resolution heuristic. Its complex
# result is projected onto the real part only after integration. Native
# quadrature nonconvergence yields an enclosure, not a success, and this
# arm is strictly opt-in until independently executed and audited.
pcm_hankel_transform_power <- function(a, delta, max_power) {
  one <- pcm_one()
  for (q in seq_len(max_power)) {
    qq <- flint::fmpq(q)
    m <- qq*a
    kk1 <- qq*(one-delta)
    if (pcm_eq(flint::Den(m), flint::fmpz(1L)) &&
        pcm_eq(flint::Den(kk1), flint::fmpz(1L)) &&
        pcm_le(one, m) && pcm_le(one, kk1)) {
      mi <- as.integer(as.character(flint::Num(m)))
      ki <- as.integer(as.character(flint::Num(kk1))) - 1L
      if (!is.na(mi) && !is.na(ki) && mi >= 1L && ki >= 0L)
        return(list(q=as.integer(q),m=mi,k=ki))
    }
  }
  NULL
}

# A certified strictly-positive anchor from the same Hankel integral.
# Valid for 0<alpha<=1/2, gamma>0, alpha*gamma<=beta<=1, x>0.
# Set delta=beta-alpha*gamma and theta(r)=arg(x+r^alpha exp(i*pi*alpha)).
# For 1<=r<=2: 0<theta(1)<=theta(r)<=theta(2)<pi*alpha;
# hence pi*delta+gamma*theta(r) lies in [0,pi], and sin is concave there.
# Consequently sin(phase(r)) >= min(sin(phase(1)),sin(phase(2))).
# Other factors: exp(-r)>=exp(-2), r^(-delta)>=2^(-delta), and
# |x+r^alpha exp(i*pi*alpha)|<=(x+2^alpha).
# Integration over [1,2] therefore gives the *rigorous* lower bound
# exp(-2)*2^(-delta)*sin_min / (pi*(x+2^alpha)^gamma).
# Every transcendental constituent is outward-rounded by FLINT and only
# the certified lower endpoint is used. No asymptotic approximation.
# For under-resolved trig/very-small balls: retain I, NEVER a guessed L.
pcm_source_hankel_positive_anchor <- function(I,a,b,g,x,p) {
  if (!pcm_lt(pcm_zero(),a) ||
      !pcm_le(a,pcm_one()/pcm_two()) ||
      !pcm_lt(pcm_zero(),g) ||
      !pcm_lt(pcm_zero(),x) ||
      !pcm_lt(pcm_zero(),b) || !pcm_le(b,pcm_one()) ||
      !pcm_le(a*g,b)) return(I)
  delta <- b-a*g
  pi_ball <- flint::arb_const_pi(prec=p)
  aa <- pcm_ball(a)
  ang <- pi_ball*aa
  sa <- sin(ang)
  ca <- cos(ang)
  two_ball <- pcm_ball(pcm_two())
  power_two <- exp(aa*log(two_ball))
  xb <- pcm_ball(x)
  first_denom <- xb+ca
  last_denom <- xb+power_two*ca
  if (!pcm_lt(pcm_zero(),pcm_interval(first_denom)$lo) ||
      !pcm_lt(pcm_zero(),pcm_interval(last_denom)$lo)) return(I)
  theta1 <- atan(sa/first_denom)
  theta2 <- atan(power_two*sa/last_denom)
  phase1 <- pi_ball*pcm_ball(delta)+pcm_ball(g)*theta1
  phase2 <- pi_ball*pcm_ball(delta)+pcm_ball(g)*theta2
  smin <- pcm_min(pcm_interval(sin(phase1))$lo,
                  pcm_interval(sin(phase2))$lo)
  if (!pcm_lt(pcm_zero(),smin)) return(I)
  anchored <- exp(-two_ball-pcm_ball(delta)*log(two_ball)) *
    pcm_ball(smin)/pi_ball *
    exp(-pcm_ball(g)*log(xb+power_two))
  L <- pcm_interval(anchored)$lo
  if (!pcm_lt(pcm_zero(),L)) return(I)
  pcm_intersect(I,list(lo=L,hi=I$hi))
}

pcm_source_hankel_positive <- function(I,a,b,g,x,p,eps_abs,check,
                                       max_power=16L,eval_limit=600L,
                                       eps_log=NULL) {
  refused <- function(reason,n=0L) list(interval=I,accepted=FALSE,
                                         reason=reason, callbacks=n)
  # Restrict to the mathematically verified positive-integral subdomain.
  if (!pcm_lt(pcm_zero(),a) || !pcm_le(a,pcm_one()/flint::fmpq(2L)) ||
      !pcm_lt(pcm_zero(),b) || !pcm_le(b,pcm_one()) ||
      !pcm_lt(pcm_zero(),g) || !pcm_le(a*g,b) ||
      !pcm_lt(pcm_zero(),x)) return(refused("INELIGIBLE"))
  delta <- b-a*g
  tr <- pcm_hankel_transform_power(a,delta,max_power)
  if (is.null(tr)) return(refused("TRANSFORM_POWER_LIMIT"))
  if (!check()) return(refused("ELAPSED_LIMIT"))
  # Certified lower L0=I$lo gives log(U/L) <= (U-L)/L0 for any
  # refined positive interval contained in I. Use an error-budget scale
  # responsive to BOTH requested contracts. This only schedules effort:
  # acb_integrate may return a wider ball; final pcm_certify determines
  # success using the actual FLINT interval and returned R objects.
  work_budget <- eps_abs/flint::fmpq(8L)
  if (!is.null(eps_log) && pcm_lt(pcm_zero(),I$lo))
    work_budget <- pcm_min(work_budget,
      I$lo*eps_log/flint::fmpq(16L))
  # A DOUBLE only nominates an endpoint. Every bound below is recomputed
  # using exact rationals and outward-rounded FLINT transcendental balls.
  ed <- suppressWarnings(as.numeric(work_budget))
  if (!is.finite(ed) || ed <= 0) return(refused("ENDPOINT_PROPOSAL_UNAVAILABLE"))
  # Propose a shorter/longer R using the x^(-gamma) factor already
  # present in the rigorous tail bound. This is only a scheduling guess.
  # The subsequent FLINT interval test is the ONLY admission criterion.
  target_r <- -log(ed)+6
  xd <- suppressWarnings(as.numeric(x))
  gd <- suppressWarnings(as.numeric(g))
  if (is.finite(xd) && xd > 0 && is.finite(gd) && gd > 0 &&
      is.finite(gd*log(xd)))
    target_r <- target_r-gd*log(xd)
  target_r <- max(20,target_r)
  if (!is.finite(target_r) || target_r > 76)
    return(refused("TAIL_BUDGET_EXCEEDS_SAFE_RANGE"))
  start_num <- max(64L,as.integer(ceiling(64*target_r^(1/tr$q))))
  pi_ball <- flint::arb_const_pi(prec=p)
  upper_tail <- NULL
  end_q <- NULL
  # Limited outward endpoint search; admissibility is proved by the
  # tail enclosure, never by the floating-point proposal.
  for (ii in seq.int(start_num, start_num+24L)) {
    if (!check()) break
    end_candidate <- flint::fmpq(ii)/flint::fmpq(64L)
    r <- end_candidate^tr$q
    if (!pcm_le(r,flint::fmpq(80L))) break
    tail_ball <- exp(-pcm_ball(r) - pcm_ball(delta)*log(pcm_ball(r)) -
                     pcm_ball(g)*log(pcm_ball(x))) / pi_ball
    tI <- pcm_interval(tail_ball)
    if (pcm_le(tI$hi,work_budget)) {
      upper_tail <- tI$hi
      end_q <- end_candidate
      break
    }
  }
  if (is.null(end_q)) return(refused("TAIL_BUDGET_NOT_MET"))
  if (!check()) return(refused("ELAPSED_LIMIT"))
  zero_arb <- flint::arb(0L)
  imag_unit <- flint::acb(real=zero_arb,imag=flint::arb(1L))
  imaginary_pi <- imag_unit*flint::acb(real=pi_ball)
  exp_a_plus <- exp(imaginary_pi*flint::acb(real=pcm_ball(a)))
  exp_a_minus <- exp(-imaginary_pi*flint::acb(real=pcm_ball(a)))
  exp_d_plus <- exp(imaginary_pi*flint::acb(real=pcm_ball(delta)))
  exp_d_minus <- exp(-imaginary_pi*flint::acb(real=pcm_ball(delta)))
  complex_x <- flint::acb(real=pcm_ball(x))
  complex_gamma <- flint::acb(real=pcm_ball(g))
  coeff <- flint::acb(real=zero_arb,
                       imag=-pcm_ball(flint::fmpq(tr$q))/(flint::arb(2L)*pi_ball))
  calls <- 0L
  integrand <- function(z,param,order,prec) {
    calls <<- calls + 1L
    if (calls > eval_limit || !check())
      return(flint::acb(real=flint::arb(NaN)))
    zm <- z^tr$m
    pos <- complex_x+exp_a_plus*zm
    neg <- complex_x+exp_a_minus*zm
    # Enforce a simple, CHECKABLE complex domain of holomorphy for both
    # logarithms over EVERY requested ball, including order=1 ellipses.
    if (!pcm_true(flint::Real(pos) > zero_arb) ||
        !pcm_true(flint::Real(neg) > zero_arb))
      return(flint::acb(real=flint::arb(NaN)))
    result <- coeff*exp(-(z^tr$q))*(z^tr$k)*(
      exp_d_plus*exp(-complex_gamma*log(neg)) -
      exp_d_minus*exp(-complex_gamma*log(pos)))
    if (!pcm_true(all(is.finite(result))))
      return(flint::acb(real=flint::arb(NaN)))
    result
  }
  # FLINT 0.1.5's native callback mistakenly writes to its third
  # argument (the user-supplied param) using INTEGER(CADDDR(call)).
  # An omitted/NULL param fails *before* integrand() executes. Supply
  # an independent, writable integer scalar. The integrand deliberately
  # ignores param and order, and checks holomorphy on every callback ball.
  quad <- suppressWarnings(flint::acb_integrate(
    integrand, flint::acb(real=zero_arb),
    flint::acb(real=pcm_ball(end_q)), param=integer(1L),
    atol=flint::mag(pcm_ball(work_budget)),
    control=list(eval.limit=as.integer(eval_limit)),prec=p))
  if (!pcm_true(all(is.finite(quad))))
    return(refused("QUADRATURE_ENCLOSURE_NONFINITE",calls))
  # Mathematically the entire integral is real; this check detects a
  # gross implementation or branch-conjugacy error, not a proof thereof.
  qi <- pcm_interval(flint::Imag(quad))
  if (!pcm_le(qi$lo,pcm_zero()) || !pcm_le(pcm_zero(),qi$hi))
    stop("HANKEL_CONJUGACY_CONTRADICTION")
  qI <- pcm_interval(flint::Real(quad))
  result <- pcm_intersect(I,list(lo=qI$lo,hi=qI$hi+upper_tail))
  list(interval=result,accepted=TRUE,reason="BOUNDED_POSITIVE_INTEGRAL",
       callbacks=calls,transform_power=tr$q)
}

pcm_source_taylor <- function(I, a, b, g, x, p, pair_limit, check, on_pair) {
  # CM Bernstein measure and integrated Taylor remainder yield, for ALL x>=0:
  # S_(2m+1)(x) <= F(x) <= S_(2m)(x).
  B <- pcm_ball
  bx <- B(x); bg <- B(g)
  coeff <- B(pcm_one()); current <- B(pcm_zero())
  completed <- 0L
  block <- 2L
  while (completed<pair_limit && check()) {
    pairs <- min(block,pair_limit-completed)
    j <- 2L*completed+seq_len(2L*pairs)-1L
    # The multiplier at k=0 is 1. At k>=1 it is x(g+k-1)/k.
    factor <- bx*(bg+flint::arb(pmax(j-1L,0L)))/flint::arb(pmax(j,1L))
    if (!completed) factor[1L] <- B(pcm_one())
    coefficients <- coeff*cumprod(factor)
    terms <- coefficients*flint::arb_hypgeom_rgamma(
      B(b+a*flint::fmpq(j)),prec=p)
    partial <- current+cumsum(terms*flint::arb(rep(c(1L,-1L),pairs)))
    completed <- completed+pairs
    if (!check() || !isTRUE(all(is.finite(partial)))) break
    # Arb max/min enclose the true extrema of all odd/even sums in this
    # block. Retain both endpoints from earlier blocks via intersection.
    odd <- 2L*seq_len(pairs)
    bracket <- tryCatch(
      list(lo=pcm_interval(max(partial[odd]))$lo,
           hi=pcm_interval(min(partial[odd-1L]))$hi),
      pcm_dyadic_budget=function(e) NULL)
    if (is.null(bracket)) break
    I <- pcm_intersect(I,bracket)
    accepted <- on_pair(I)
    if (!is.null(accepted))
      return(list(interval=I,pairs=completed,accepted=accepted))
    coeff <- coefficients[2L*pairs]
    current <- partial[2L*pairs]
    block <- min(2L*block,32L)
  }
  list(interval=I, pairs=completed, accepted=NULL)
}

pcm_erfc_positive <- function(z, p) {
  # Regularized upper gamma Q(1/2,z^2) = erfc(z), z>=0.
  flint::arb_hypgeom_gamma_upper(
    pcm_ball(flint::fmpq(1L)/flint::fmpq(2L)), z*z,
    flags=1L, prec=p)
}

pcm_log_power <- function(base, exponent) exp(exponent*log(base))

pcm_envelope_P <- function(a, q, lambda) {
  ba <- pcm_ball(a); bq <- pcm_ball(q); bl <- pcm_ball(lambda)
  if (pcm_le(q,lambda*a*a)) return(pcm_log_power(ba,pcm_ball(pcm_two()*q)))
  pcm_log_power(pcm_ball(q/lambda),bq) * exp(-bq+bl*ba*ba)
}

pcm_W <- function(a, B, mu, eta, x, alpha, gamma, p) {
  if (pcm_eq(B,pcm_zero())) return(pcm_ball(pcm_one()))
  r <- pcm_ball(a*a+B*B)
  denominator <- pcm_log_power(pcm_ball(mu),pcm_ball(alpha))*
    pcm_log_power(r,pcm_ball(alpha))
  R <- pcm_log_power(pcm_ball(pcm_one())+pcm_ball(x)/denominator,
                     -pcm_ball(gamma))
  e <- pcm_erfc_positive(sqrt(pcm_ball(eta))*pcm_ball(B),p)
  R*(pcm_ball(pcm_one())-e) + e
}

pcm_envelope <- function(mu,dplus,dminus,eta,alpha,beta,gamma,x,p) {
  # Strictly 0<alpha<1: safe cosine loss for complex denominator.
  # Let w=s^alpha, arg(w) within (-pi alpha,pi alpha):
  # |w+x| >= cos(pi alpha/2)(|w|+x), x>=0.
  # This repairs the unqualified denominator inequality in the pasted draft.
  PI <- flint::arb_const_pi(prec=p)
  ca <- cos(PI*pcm_ball(alpha)/pcm_ball(pcm_two()))
  if (!pcm_lt(pcm_zero(),pcm_interval(ca)$lo))
    stop("could not certify positive branch factor")
  secgamma <- pcm_log_power(ca,-pcm_ball(gamma))
  q <- (pcm_one()+gamma)/pcm_two()-beta
  lambda <- mu-eta
  aplus <- pcm_one()-dplus
  aminus <- pcm_one()+dminus
  Aone <- function(a) {
    D <- pcm_log_power(pcm_ball(mu),pcm_ball(pcm_one()-beta)) *
      exp(pcm_ball(mu*a*a)) *
      pcm_log_power(pcm_ball(a),-pcm_ball(gamma)) *
      pcm_envelope_P(a,q,lambda)*secgamma
    # Feasible split candidates, not globally optimal splits.
    splits <- list(pcm_zero(),flint::fmpq(1L)/flint::fmpq(2L),
                   pcm_one(), flint::fmpq(2L),flint::fmpq(4L))
    best <- NULL
    for (B in splits) {
      W <- pcm_W(a,B,mu,eta,x,alpha,gamma,p)
      Aball <- D*W/sqrt(PI*pcm_ball(eta))
      val <- pcm_interval(Aball)$hi
      if (is.null(best) || pcm_lt(val,best$hi))
        best <- list(hi=val,B=B)
    }
    # Use the RATIONAL upper endpoint itself as a safe A constant.
    best
  }
  Ap <- Aone(aplus); Am <- Aone(aminus)
  D0 <- pcm_log_power(pcm_ball(mu),pcm_ball(pcm_one()-beta)) *
    exp(pcm_ball(mu)) * pcm_envelope_P(pcm_one(),q,lambda) * secgamma
  C <- pcm_interval(D0/sqrt(PI*pcm_ball(eta)))$hi
  list(Ap=Ap$hi,Am=Am$hi,C=C, Bplus=Ap$B,Bminus=Am$B,
       mu=mu,dplus=dplus,dminus=dminus,eta=eta)
}

pcm_plan_upper <- function(env,N,h,p) {
  PI <- flint::arb_const_pi(prec=p)
  khp <- pcm_ball(pcm_two()*env$dplus)/pcm_ball(h)*PI
  khm <- pcm_ball(pcm_two()*env$dminus)/pcm_ball(h)*PI
  # Both aliasing terms are positive; expm1 is available in flint Math.
  tail <- pcm_erfc_positive(sqrt(pcm_ball(env$eta)) *
                              pcm_ball(flint::fmpq(N)*h),p)
  z <- pcm_ball(env$Ap)/expm1(khp) +
    pcm_ball(env$Am)/expm1(khm) + pcm_ball(env$C)*tail
  I <- pcm_interval(z)
  if (pcm_lt(I$hi,pcm_zero())) stop("negative analytic error envelope")
  I$hi
}

pcm_candidates <- function(limits) {
  # Frozen symmetric anchor family. More sophisticated candidate selection
  # can be added without changing any certificate logic.
  raw <- list()
  for (mu in c(1L,2L,4L,8L)) {
    for (d in c("1/4","1/2","3/4")) {
      qm <- flint::fmpq(mu)
      dd <- pcm_q(d)
      raw[[length(raw)+1L]] <- list(mu=qm,dplus=dd,dminus=dd,
                                     eta=qm/pcm_two())
    }
  }
  raw[seq_len(min(length(raw),limits$max_plans))]
}

pcm_propose_steps <- function(env, max_nodes) {
  # Step-size proposals ONLY. Floating-point optimization here is never a
  # certificate or an optimality claim; every proposed h is converted to an
  # exact rational and independently reverified by pcm_plan_upper().
  fixed <- c("1/16","1/8","1/4","1/2","1","2")
  vals <- tryCatch({
    # These are exact positive rational bounds. If conversion would
    # overflow, use the existing fixed proposals without converting.
    ceiling_q <- flint::fmpq(.Machine$double.xmax)
    if (pcm_lt(ceiling_q, env$Ap) || pcm_lt(ceiling_q, env$Am) ||
        pcm_lt(ceiling_q, env$C)) return(fixed)
    A <- as.numeric(env$Ap); B <- as.numeric(env$Am)
    C <- as.numeric(env$C)
    dp <- as.numeric(env$dplus); dm <- as.numeric(env$dminus)
    eta <- as.numeric(env$eta)
    if (any(!is.finite(c(A,B,C,dp,dm,eta))) ||
        any(c(A,B,C,dp,dm,eta) <= 0)) return(fixed)
    ret <- character()
    for (n in unique(pmin(max_nodes, c(8L,32L,96L,max_nodes)))) {
      approximate <- function(h) {
        v <- A/expm1(2*pi*dp/h)+B/expm1(2*pi*dm/h)+
          2*C*stats::pnorm(-sqrt(2*eta)*n*h)
        if (!is.finite(v) || v < 0) .Machine$double.xmax else v
      }
      o <- stats::optimize(approximate,c(1/1024,2),tol=1e-6)
      if (is.finite(o$minimum) && o$minimum > 0)
        ret <- c(ret,sprintf("%.17g",o$minimum))
    }
    unique(c(fixed,ret))
  },error=function(e) fixed)
  vals
}

pcm_feasible_plans <- function(alpha,beta,gamma,x,epsQ,p,limits,check) {
  # Diagnostic counters count actually entered candidates/plan evaluations.
  # An attempted candidate can produce zero feasible plans. A failed Arb
  # operation is not evidence of analytical infeasibility.
  if (!pcm_lt(alpha,pcm_one()))
    return(list(plans=list(),reason="OPC_ALPHA_ONE_NOT_QUALIFIED",
                attempted_candidates=0L,step_proposals=0L,
                bound_evaluations=0L,numerical_failures=0L,
                errors=character()))
  plans <- list()
  attempted <- 0L
  proposed <- 0L
  bound_calls <- 0L
  errors_total <- 0L
  error_records <- character()
  record_error <- function(stage, e) {
    errors_total <<- errors_total + 1L
    if (length(error_records) < 12L)
      error_records <<- c(error_records,
        paste0(stage, ": ", conditionMessage(e)))
    invisible(NULL)
  }
  for (candidate in pcm_candidates(limits)) {
    if (!check()) break
    attempted <- attempted + 1L
    env <- tryCatch(pcm_envelope(candidate$mu,candidate$dplus,
                candidate$dminus,candidate$eta,alpha,beta,gamma,x,p),
                error=function(e) {record_error("envelope",e);NULL})
    if (is.null(env)) next
    steps <- tryCatch(pcm_propose_steps(env,limits$max_nodes),
                 error=function(e) {record_error("step_proposals",e);character()})
    for (hs in steps) {
      if (!check()) break
      proposed <- proposed + 1L
      h <- tryCatch(pcm_q(hs),
                    error=function(e) {record_error("step_rational",e);NULL})
      if (is.null(h)) next
      N <- 1L
      feasible <- FALSE
      EQ <- NULL
      while (N <= limits$max_nodes && check()) {
        bound_calls <- bound_calls + 1L
        EQ <- tryCatch(pcm_plan_upper(env,N,h,p),
                       error=function(e) {record_error("integer_expansion",e);NULL})
        if (is.null(EQ)) break
        if (pcm_le(EQ,epsQ)) {feasible <- TRUE;break}
        if (N == limits$max_nodes) break
        N <- min(limits$max_nodes,max(N+1L,2L*N))
      }
      if (!feasible) next
      # Keep the already verified feasible (N, h, EQ) incumbent.
      # A failed bisection evaluation does NOT imply infeasibility.
      left <- 1L; right <- N
      bisection_ok <- TRUE
      while (left < right && check()) {
        mid <- as.integer(floor((left+right)/2))
        bound_calls <- bound_calls + 1L
        Emid <- tryCatch(pcm_plan_upper(env,mid,h,p),
                         error=function(e) {record_error("integer_bisection",e);NULL})
        if (is.null(Emid)) {bisection_ok <- FALSE; break}
        if (pcm_le(Emid,epsQ)) right <- mid else left <- mid+1L
      }
      if (bisection_ok && left == right && check()) {
        bound_calls <- bound_calls + 1L
        checked <- tryCatch(pcm_plan_upper(env,left,h,p),
                            error=function(e) {record_error("integer_reverify",e);NULL})
        if (!is.null(checked) && pcm_le(checked,epsQ)) {
          N <- left
          EQ <- checked
        }
      }
      if (is.null(EQ) || !pcm_le(EQ,epsQ))
        stop("INTERNAL_FEASIBLE_PLAN_LOST_UPPER_BOUND")
      plans[[length(plans)+1L]] <- list(
        N=N,h=h,env=env,EQ=EQ,
        claim="FEASIBLE_FIXED_CANDIDATE_ONLY")
      if (length(plans) >= limits$max_plans) break
    }
    if (length(plans)>=limits$max_plans) break
  }
  if (length(plans)) {
    ord <- order(vapply(plans,function(z) z$N,integer(1L)))
    plans <- plans[ord]
  }
  reason <- if(length(plans)) "FEASIBLE" else
    if (!check()) "SOFT_ELAPSED_TIME_LIMIT" else
    if (errors_total > 0L) "NO_FEASIBLE_PLAN_WITH_NUMERICAL_FAILURES" else
    "NO_FEASIBLE_PLAN_WITHIN_LIMITS"
  list(plans=plans,reason=reason,
       attempted_candidates=attempted,
       step_proposals=proposed,
       bound_evaluations=bound_calls,
       numerical_failures=errors_total,
       errors=error_records)
}

pcm_contour_ball <- function(alpha,beta,gamma,x,plan,p,check) {
  # Parabolic Bromwich contour: s=mu*(1+i*u)^2.
  # g(u)=exp(s) * (mu*(1+i*u)/pi) * s^(-delta) *
  #      (s^alpha+x)^(-gamma).
  # For 0<alpha<1, s and s^alpha+x avoid the principal-branch cut.
  mu <- plan$env$mu; delta <- beta-alpha*gamma
  PI <- flint::arb_const_pi(prec=p)
  iunit <- flint::acb(real=flint::arb(0L),imag=flint::arb(1L))
  onec <- flint::acb(flint::arb(1L))
  am <- flint::acb(pcm_ball(alpha))
  dm <- flint::acb(-pcm_ball(delta))
  gm <- flint::acb(-pcm_ball(gamma))
  xx <- flint::acb(pcm_ball(x))
  muc <- flint::acb(pcm_ball(mu))
  pic <- flint::acb(PI)
  gfun <- function(u) {
    z <- onec+iunit*flint::acb(pcm_ball(u))
    s <- muc*z*z
    pow <- exp(am*log(s))
    exp(s) * (muc*z/pic) * exp(dm*log(s)) * exp(gm*log(pow+xx))
  }
  acc <- flint::Real(gfun(pcm_zero()))
  for (j in seq_len(plan$N)) {
    if (!check()) stop("RESOURCE_LIMIT_REACHED_DURING_CONTOUR")
    acc <- acc + flint::arb(2L)*flint::Real(gfun(flint::fmpq(j)*plan$h))
  }
  Q <- pcm_ball(plan$h)*acc
  J <- pcm_interval(Q)
  list(lo=J$lo-plan$EQ,hi=J$hi+plan$EQ)
}

# ---- v0.1.12: universal certified CM-parabolic contour (M1/M2) ---------
# This source uses only the analytically proved moving parabolic contour
# mu=n,h=1/n,N=2*n for even n. It does not rely on the alpha<1 cosine
# majorant of the immutable legacy OPC. Both analytic error components and
# every finite complex sample are outward enclosed by FLINT/Arb.
pcm_m3_universal_constants <- function(mu,beta,gamma,p) {
  z <- pcm_zero(); one <- pcm_one(); two <- pcm_two()
  half <- one/two
  kappa <- (one+gamma-two*beta)/two
  k <- pcm_max(kappa,z); m <- pcm_min(kappa,z)
  Y <- pcm_max(z,two*k/mu-one)
  B <- pcm_ball
  PI <- flint::arb_const_pi(prec=p)
  if (!pcm_lt(z,pcm_interval(PI)$lo))
    stop("M3_PI_POSITIVITY_NOT_CERTIFIED")
  # M1 equation (9), with d=0 and d=1/2, with exact positive rational mu.
  H <- exp(B(k)*log(B(one+Y))-B(mu*Y)/B(two))
  scale <- exp(B(one-beta)*log(B(mu)))*H/PI
  D0 <- scale*exp(B(mu))
  Dh <- scale*exp(B(mu*flint::fmpq(9L)/flint::fmpq(4L))) *
        exp(B(gamma)*log(B(two))) *
        exp(B(two*k)*log(B(flint::fmpq(3L)/two))) *
        exp(B(two*m)*log(B(half)))
  # Only an upper enclosure is needed for a nonnegative error majorant;
  # a rounded near-zero lower endpoint is not assumed nonnegative.
  d0u <- pcm_interval(D0)$hi; dhu <- pcm_interval(Dh)$hi
  if (!pcm_lt(z,d0u) || !pcm_lt(z,dhu))
    stop("M3_GAUSSIAN_MAJORANT_NOT_POSITIVE")
  list(D0=d0u,Dhalf=dhu,pi=PI)
}

pcm_m3_universal_bound <- function(constants,n,N,p) {
  if (length(n)!=1L || length(N)!=1L || !is.numeric(n) ||
      !is.numeric(N) || !is.finite(n) || !is.finite(N) ||
      n < 2 || n!=floor(n) || n%%2!=0 || N != 2*n ||
      N > 100000L) stop("M3_UNIVERSAL_INVALID_NODE_PLAN")
  B <- pcm_ball; z <- pcm_zero(); one <- pcm_one(); two <- pcm_two()
  nq <- flint::fmpq(as.integer(n)); Nq <- flint::fmpq(as.integer(N))
  # d=1/2 -> alias exp(-pi/h)/(1-exp(-pi/h)); h=1/n.
  decay <- exp(-constants$pi*B(nq))
  denom <- B(one)-decay
  if (!pcm_lt(z,pcm_interval(denom)$lo))
    stop("M3_UNIVERSAL_ALIAS_DENOMINATOR_UNCERTIFIED")
  factor <- sqrt(B(two)*constants$pi/B(nq))
  alias <- B(two)*B(constants$Dhalf)*factor*decay/denom
  # mu=n, N*h=N/n. The erfc tail is bounded by exp(-mu*(N*h)^2/2).
  tail <- B(constants$D0)*factor *
    exp(-B(nq)*(B(Nq)/B(nq))^2/B(two))
  au <- pcm_interval(alias)$hi; tu <- pcm_interval(tail)$hi
  if (pcm_lt(au,z) || pcm_lt(tu,z))
    stop("M3_UNIVERSAL_NEGATIVE_ANALYTIC_UPPER_BOUND")
  list(alias_upper=au,tail_upper=tu,total=au+tu)
}

pcm_m3_universal_sum <- function(a,b,g,x,n,N,p,check) {
  B <- pcm_ball; one <- pcm_one(); two <- pcm_two()
  mu <- flint::fmpq(as.integer(n))
  delta <- b-a*g
  PI <- flint::arb_const_pi(prec=p)
  bmu <- B(mu)
  ba <- B(a); bx <- B(x); bg <- B(g); bdelta <- B(delta)
  logmu <- log(bmu)
  # At u=0 the arguments of both logarithms are strictly positive real.
  acc <- bmu*exp(bmu)*exp(-bdelta*logmu -
    bg*log(exp(ba*logmu)+bx))
  if (!pcm_true(all(is.finite(acc))))
    stop("M3_UNIVERSAL_NONFINITE_NODE_ZERO")
  ca <- flint::acb(real=ba)
  cx <- flint::acb(real=bx)
  cd <- flint::acb(real=-bdelta)
  cg <- flint::acb(real=bg)
  zero <- B(pcm_zero()); btwo <- B(two)
  # The R interface recycles only scalar parameters. Each vector element
  # encloses its own node and sum(arb) uses directed arb_add in native code.
  # Batches bound transient work and preserve cooperative deadline checks.
  batch <- 32L
  for (block in seq_len((as.integer(N)+batch-1L)%/%batch)) {
    if (!check()) pcm_resource_stop("M3_UNIVERSAL_TIME_LIMIT")
    first <- (block-1L)*batch+1L
    j <- flint::fmpq(seq.int(first,min(first+batch-1L,N)))
    # For u=j/n the exact coordinates are s=n-j^2/n+2ij and
    # ds/(2i du)=n+ij. Enclose them only after the rational arithmetic.
    s <- flint::acb(real=B(mu-j*j/mu),imag=B(two*j))
    if (!isTRUE(all(flint::Imag(s)>zero)))
      stop("M3_UNIVERSAL_S_BRANCH_NOT_SEPARATED")
    logs <- log(s)
    den <- exp(ca*logs)+cx
    if (!isTRUE(all(flint::Imag(den)>zero)))
      stop("M3_UNIVERSAL_DENOMINATOR_BRANCH_NOT_SEPARATED")
    jac <- flint::acb(real=bmu,imag=B(j))
    re <- flint::Real(jac*exp(s + cd*logs - cg*log(den)))
    if (!pcm_true(all(is.finite(re))))
      stop("M3_UNIVERSAL_NONFINITE_NODE")
    acc <- acc + btwo*sum(re)
    if (!pcm_true(all(is.finite(acc))))
      stop("M3_UNIVERSAL_NONFINITE_SUM")
  }
  if (!check()) pcm_resource_stop("M3_UNIVERSAL_TIME_LIMIT")
  Q <- B(one/mu)*acc/PI
  if (!pcm_true(all(is.finite(Q))))
    stop("M3_UNIVERSAL_NONFINITE_QUADRATURE")
  pcm_interval(Q)
}

pcm_fixed_universal_attempt <- function(I,a,b,g,x,eps,elog,fmt,p,lim,check) {
  result <- list(accepted=NULL,interval=I,receipt=NULL,plans=0L,nodes=0L,
                 reason="FIXED_OUTSIDE_GUARD")
  q <- flint::fmpq
  if (!pcm_le(q(3L)/q(8L),b) || !pcm_le(b,q(5L)/q(2L)) ||
      !pcm_le((q(1L)+g-q(2L)*b)/q(2L),q(2L))) return(result)

  budget <- eps/q(4L)
  if (!is.null(elog) && pcm_lt(pcm_zero(),I$lo))
    budget <- pcm_min(budget,I$lo*elog/q(8L))
  result$reason <- "FIXED_ANALYTIC_BUDGET_NOT_MET"
  for (n in c(8L,12L,16L,22L,32L,48L,64L,96L,128L)) {
    N <- 2L*n-1L
    if (N>lim$opc_universal_max_nodes || !check()) break
    result$plans <- result$plans+1L
    # R09 endpoint strip bounds specialized in the PCM033 proof.
    # d+ = 3/4, d- = 2, h = 1/n. All three bounds are exact rationals.
    scale <- q(20L)^n
    alias <- q(1024L*n)/q(20L)^((4L*n)%/%3L) + q(8L*n)/(q(3L)*scale)
    truncation <- q(1000L)/(q(57L)*scale)
    total <- alias+truncation
    if (!pcm_le(total,budget)) next

    # At most one finite sum per precision. The normal M2 path remains
    # available on a numerical branch refusal or an insufficient enclosure.
    finite <- tryCatch(pcm_m3_universal_sum(a,b,g,x,n,N,p,check),
      pcm_dyadic_budget=identity, error=function(e) {
        if (conditionMessage(e) %in%
            c("M3_UNIVERSAL_S_BRANCH_NOT_SEPARATED",
              "M3_UNIVERSAL_DENOMINATOR_BRANCH_NOT_SEPARATED")) return(e)
        stop(e)
      })
    if (inherits(finite,"error")) {
      result$reason <- conditionMessage(finite)
      return(result)
    }
    result$nodes <- N+1L
    raw <- list(lo=finite$lo-total,hi=finite$hi+total)
    result$interval <- pcm_intersect(I,raw)
    result$accepted <- pcm_certify(result$interval,eps,elog,fmt,p)
    if (is.null(result$accepted)) {
      result$reason <- "FIXED_OUTPUT_CONTRACT_NOT_MET"
      return(result)
    }
    result$receipt <- list(n=n,N=N,h=pcm_string(q(1L)/q(n)),
      mu=pcm_string(q(n)),d_plus="3/4",d_minus="2/1",
      alias_upper=pcm_string(alias),tail_upper=pcm_string(truncation),
      finite_sum=pcm_interval_text(finite),source_interval=pcm_interval_text(raw),
      theorem="CM_FIXED_ASYMMETRIC_RATIONAL_V1")
    result$reason <- "FIXED_CERTIFIED_CONDITIONALLY"
    return(result)
  }
  result
}

pcm_m3_universal_attempt <- function(I,a,b,g,x,eps,elog,fmt,p,lim,check) {
  # Doubling schedule is only a resource-bounded sampling of the proven
  # n->infinity sequence: mathematical universality != finite-work success.
  tries <- 0L; evaluated <- 0L; nodes <- 0L
  best <- I; last_reason <- "M3_UNIVERSAL_LIMITS_EXHAUSTED"
  n <- 2L
  while (as.double(2)*n <= lim$opc_universal_max_nodes && check()) {
    tries <- tries+1L
    N <- as.integer(2L*n)
    mu <- flint::fmpq(n)
    cons <- pcm_m3_universal_constants(mu,b,g,p)
    err <- pcm_m3_universal_bound(cons,n,N,p)
    # The analytic bound is verified BEFORE doing the expensive nodes.
    if (pcm_le(err$total,eps/flint::fmpq(4L))) {
      q <- pcm_m3_universal_sum(a,b,g,x,n,N,p,check)
      evaluated <- evaluated+1L; nodes <- nodes+N+1L
      J <- list(lo=q$lo-err$total,hi=q$hi+err$total)
      best <- pcm_intersect(best,J)
      good <- pcm_certify(best,eps,elog,fmt,p)
      if (!is.null(good)) {
        receipt <- list(n=n,N=N,h=pcm_string(pcm_one()/mu),
          mu=pcm_string(mu),d_plus="1/2",d_minus="1/2",
          alias_upper=pcm_string(err$alias_upper),
          tail_upper=pcm_string(err$tail_upper),
          finite_sum=pcm_interval_text(q),
          source_interval=pcm_interval_text(J),
          theorem="REVISED_M1_M2_SYMMETRIC_GAUSSIAN")
        return(list(accepted=good,interval=best,receipt=receipt,
                    tries=tries,evaluated=evaluated,nodes=nodes,
                    reason="M3_UNIVERSAL_CERTIFIED_CONDITIONALLY"))
      }
      last_reason <- "M3_UNIVERSAL_OUTPUT_CONTRACT_NOT_MET"
    } else {
      last_reason <- "M3_UNIVERSAL_ANALYTIC_BUDGET_NOT_MET"
    }
    if (n > as.integer(lim$opc_universal_max_nodes/4L)) break
    n <- as.integer(2L*n)
  }
  list(accepted=NULL,interval=best,receipt=NULL,tries=tries,
       evaluated=evaluated,nodes=nodes,
       reason=if (!check()) "M3_UNIVERSAL_SOFT_TIME_LIMIT" else last_reason)
}


# ---- v0.1.13: strictly opt-in M4 accuracy-preserving OPC planner --------
# Mathematical source: revised M2, (4)-(6), (8), (9)-(10).
# The fixed-d=1/2 x-dependent lines and first-omitted-node tail are all
# enclosures. A proposed cheaper N is NOT itself a certificate.
# M3 baseline remains the default and a bounded local fallback in M4 mode.
pcm_m4_line <- function(a,mu,alpha,beta,gamma,x,p) {
  z <- pcm_zero(); one <- pcm_one(); two <- pcm_two(); B <- pcm_ball
  delta <- beta-alpha*gamma
  c <- mu/two
  PI <- flint::arb_const_pi(prec=p)
  if (!pcm_lt(z,pcm_interval(PI)$lo)) stop('M4_PI_NOT_POSITIVE')
  ba <- B(a); bmu <- B(mu); bx <- B(x)
  r <- exp(B(alpha)*log(B(mu*a*a)))
  denom <- bx+r
  if (!pcm_lt(z,pcm_interval(denom)$lo))
    stop('M4_POSITIVE_DENOMINATOR_NOT_CERTIFIED')
  w <- r/denom
  q <- B((one-two*delta+alpha*gamma)/two)-B(alpha*gamma)*w
  # T=1+v^2/a^2 >= 1. Replacing q by its enclosing UPPER rational
  # leaves (1+v^2/a^2)^q <= (... )^q_upper, including negative q.
  qU <- pcm_interval(q)$hi
  Y <- pcm_max(z,qU/(c*a*a)-one)
  H <- exp(B(qU)*log(B(one+Y))-B(c*a*a*Y))
  K <- exp(B((one-delta))*log(bmu) +
    B(one-two*delta)*log(ba) + B(mu*a*a) -
    B(gamma)*log(denom))/PI
  D <- pcm_interval(K*H)$hi
  if (!pcm_lt(z,D)) stop('M4_LINE_MAJORANT_NOT_POSITIVE')
  M <- pcm_interval(B(D)*sqrt(PI/B(c)))$hi
  if (!pcm_lt(z,M)) stop('M4_LINE_INTEGRAL_NOT_POSITIVE')
  list(D=D,M=M,q_upper=qU,a=a)
}

pcm_m4_envelope <- function(alpha,beta,gamma,x,n,p) {
  if (!is.numeric(n) || length(n)!=1L || !is.finite(n) ||
      n < 2L || n != floor(n) || n %% 2L != 0L || n > 50000L)
    stop('M4_BAD_CONTOUR_PARAMETER')
  mu <- flint::fmpq(as.integer(n))
  two <- pcm_two(); one <- pcm_one()
  # upper and lower u-strip boundaries respectively.
  up <- pcm_m4_line(one/two,mu,alpha,beta,gamma,x,p)
  dn <- pcm_m4_line(flint::fmpq(3L)/two,mu,alpha,beta,gamma,x,p)
  re <- pcm_m4_line(one,mu,alpha,beta,gamma,x,p)
  list(mu=mu,n=as.integer(n),up=up,dn=dn,re=re,
       pi=flint::arb_const_pi(prec=p))
}

pcm_m4_bounds <- function(env,N,p) {
  n <- env$n
  if (length(N)!=1L || !is.numeric(N) || !is.finite(N) ||
      N != floor(N) || N < 0L || N > 2L*n)
    stop('M4_BAD_TRUNCATION_INDEX')
  N <- as.integer(N)
  z <- pcm_zero(); one <- pcm_one(); two <- pcm_two(); B <- pcm_ball
  mu <- env$mu; nq <- flint::fmpq(n); Nq <- flint::fmpq(N)
  c <- mu/two
  # d+ = d- = 1/2; M+ and M- differ, hence asymmetric strip constants.
  decay <- exp(-env$pi*B(nq))
  ade <- B(one)-decay
  if (!pcm_lt(z,pcm_interval(ade)$lo))
    stop('M4_ALIAS_DENOMINATOR_NOT_SEPARATED')
  alias <- pcm_interval((B(env$up$M)+B(env$dn$M))*decay/ade)$hi
  if (pcm_lt(alias,z)) stop('M4_ALIAS_UPPER_NEGATIVE')
  h <- one/nq
  # Both are proved bounds, use minimum of their exact rational UP endpoints.
  tail_integral <- pcm_interval(B(env$re$M)*
    exp(-B(c)*(B(Nq)*B(h))^2))$hi
  nextN <- flint::fmpq(N+1L)
  ratio <- exp(-B(c)*B(flint::fmpq(2L*N+3L))*B(h)^2)
  gd <- B(one)-ratio
  if (!pcm_lt(z,pcm_interval(gd)$lo))
    stop('M4_GEOMETRIC_DENOMINATOR_NOT_SEPARATED')
  tail_first <- pcm_interval(B(two*h)*B(env$re$D)*
    exp(-B(c)*(B(nextN)*B(h))^2)/gd)$hi
  if (pcm_lt(tail_integral,z) || pcm_lt(tail_first,z))
    stop('M4_TAIL_UPPER_NEGATIVE')
  if (pcm_le(tail_first,tail_integral)) {
    tail <- tail_first; tail_mode <- 'first_omitted_geometric'
  } else {
    tail <- tail_integral; tail_mode <- 'gaussian_integral'
  }
  list(alias_upper=alias,tail_upper=tail,total=alias+tail,
       tail_mode=tail_mode)
}

pcm_m4_universal_attempt <- function(I,a,b,g,x,eps,elog,fmt,p,lim,check) {
  # Same proven M1/M2 contour family as M3. New proof-backed envelope,
  # minimum verified N, and explicit M3 baseline plan fallback at each n.
  tries<-0L; evaluated<-0L; nodes<-0L; bound_calls<-0L
  saved_nodes<-0L; used_refined<-FALSE
  best<-I; last_reason<-'M4_UNIVERSAL_LIMITS_EXHAUSTED'
  target<-eps/flint::fmpq(4L)
  n<-2L
  while (as.double(2)*n<=lim$opc_universal_max_nodes && check()) {
    tries<-tries+1L
    Nmax<-as.integer(2L*n)
    cand<-NULL
    env<-tryCatch(pcm_m4_envelope(a,b,g,x,n,p),error=function(e) NULL)
    if (!is.null(env) && check()) {
      upper<-tryCatch({
        bound_calls<-bound_calls+1L
        pcm_m4_bounds(env,Nmax,p)
      },error=function(e) NULL)
      if (!is.null(upper) && pcm_le(upper$total,target)) {
        left<-0L;right<-Nmax; bisection_ok<-TRUE
        while (left<right && check()) {
          mid<-as.integer(floor((left+right)/2))
          test<-tryCatch({
            bound_calls<-bound_calls+1L
            pcm_m4_bounds(env,mid,p)
          },error=function(e) NULL)
          if (is.null(test)) {bisection_ok<-FALSE;break}
          if (pcm_le(test$total,target)) right<-mid else left<-mid+1L
        }
        if (bisection_ok && left==right && check()) {
          chosen<-tryCatch({
            bound_calls<-bound_calls+1L
            pcm_m4_bounds(env,left,p)
          },error=function(e) NULL)
          if (!is.null(chosen) && pcm_le(chosen$total,target))
            cand<-list(N=as.integer(left),err=chosen,
                       mode='m4_x_aware')
        }
      }
    }
    if (is.null(cand) && check()) {
      # Preserve the original M3 plan whenever M4 bounds fail to certify.
      old<-tryCatch({
        constants<-pcm_m3_universal_constants(flint::fmpq(n),b,g,p)
        pcm_m3_universal_bound(constants,n,Nmax,p)
      },error=function(e) NULL)
      if (!is.null(old) && pcm_le(old$total,target))
        cand<-list(N=Nmax,err=old,mode='m3_fallback')
    }
    if (!is.null(cand) && check()) {
      q<-pcm_m3_universal_sum(a,b,g,x,n,cand$N,p,check)
      evaluated<-evaluated+1L; nodes<-nodes+cand$N+1L
      if (cand$mode=='m4_x_aware') {
        used_refined<-TRUE
        saved_nodes<-saved_nodes+Nmax-cand$N
      }
      raw<-list(lo=q$lo-cand$err$total,hi=q$hi+cand$err$total)
      best<-pcm_intersect(best,raw)
      good<-pcm_certify(best,eps,elog,fmt,p)
      if (!is.null(good)) {
        rec<-list(n=n,N=cand$N,h=pcm_string(pcm_one()/flint::fmpq(n)),
          mu=pcm_string(flint::fmpq(n)),d_plus='1/2',d_minus='1/2',
          alias_upper=pcm_string(cand$err$alias_upper),
          tail_upper=pcm_string(cand$err$tail_upper),
          finite_sum=pcm_interval_text(q),source_interval=pcm_interval_text(raw),
          theorem=if (cand$mode=='m4_x_aware')
            'REVISED_M2_X_DEPENDENT_ASYMMETRIC_STRIP' else
            'REVISED_M1_M2_SYMMETRIC_GAUSSIAN',
          tail_mode=if (cand$mode=='m4_x_aware') cand$err$tail_mode else
            'm3_gaussian')
        return(list(accepted=good,interval=best,receipt=rec,
          tries=tries,evaluated=evaluated,nodes=nodes,
          bound_calls=bound_calls,saved_nodes=saved_nodes,
          used_refined=used_refined,reason='M4_CERTIFIED_CONDITIONALLY'))
      }
      last_reason<-'M4_OUTPUT_CONTRACT_NOT_MET'
      # If short-N cancellation blocked certification, the original longer
      # M3 plan can still succeed at this n. Try it before increasing n.
      if (cand$mode=='m4_x_aware' && cand$N<Nmax && check()) {
        old<-tryCatch({
          const<-pcm_m3_universal_constants(flint::fmpq(n),b,g,p)
          pcm_m3_universal_bound(const,n,Nmax,p)
        },error=function(e) NULL)
        if (!is.null(old) && pcm_le(old$total,target)) {
          q2<-pcm_m3_universal_sum(a,b,g,x,n,Nmax,p,check)
          evaluated<-evaluated+1L;nodes<-nodes+Nmax+1L
          raw2<-list(lo=q2$lo-old$total,hi=q2$hi+old$total)
          best<-pcm_intersect(best,raw2)
          good<-pcm_certify(best,eps,elog,fmt,p)
          if (!is.null(good)) {
            rec<-list(n=n,N=Nmax,
              h=pcm_string(pcm_one()/flint::fmpq(n)),
              mu=pcm_string(flint::fmpq(n)),d_plus='1/2',d_minus='1/2',
              alias_upper=pcm_string(old$alias_upper),
              tail_upper=pcm_string(old$tail_upper),
              finite_sum=pcm_interval_text(q2),
              source_interval=pcm_interval_text(raw2),
              theorem='REVISED_M1_M2_SYMMETRIC_GAUSSIAN',
              tail_mode='m3_gaussian')
            return(list(accepted=good,interval=best,receipt=rec,
              tries=tries,evaluated=evaluated,nodes=nodes,
              bound_calls=bound_calls,saved_nodes=saved_nodes,
              used_refined=used_refined,reason='M4_BASELINE_RETRY_CERTIFIED'))
          }
        }
      }
    } else last_reason<-'M4_ANALYTIC_BUDGET_NOT_MET'
    if (n>as.integer(lim$opc_universal_max_nodes/4L)) break
    n<-as.integer(2L*n)
  }
  list(accepted=NULL,interval=best,receipt=NULL,
       tries=tries,evaluated=evaluated,nodes=nodes,
       bound_calls=bound_calls,saved_nodes=saved_nodes,
       used_refined=used_refined,
       reason=if (!check()) 'M4_SOFT_TIME_LIMIT' else last_reason)
}

.pcm_mpfr_as_bigq <- function(z, max_abs_exponent = NULL) {
  if (!methods::is(z, "mpfr")) stop("expected an MPFR value")
  z <- as.vector(z)
  if (any(!is.finite(z))) stop("nonfinite MPFR result")
  nonzero <- z != 0L
  # Rmpfr's general conversion derives a denominator from the exponent.
  # MPFR reserves an internal exponent for zero. It must never enter this
  # arithmetic on Windows, where adding the precision can overflow.
  if (!any(nonzero)) return(gmp::as.bigq(integer(length(z))))
  mixed <- !all(nonzero)
  values <- if (mixed) z[nonzero] else z
  if (!is.null(max_abs_exponent)) {
    exponent <- as.double(Rmpfr::frexpMpfr(values)$e)
    if (any(!is.finite(exponent) | abs(exponent) > max_abs_exponent))
      pcm_resource_stop("MPFR exponent exceeds the rational conversion budget")
  }
  converted <- Rmpfr::.mpfr2bigq(values)
  if (!mixed) return(converted)
  out <- gmp::as.bigq(integer(length(z)))
  out[nonzero] <- converted
  out
}

pcm_return_q <- function(z) {
  if (typeof(z) == "double" && length(z) == 1L && is.finite(z))
    return(flint::fmpq(z))
  if (methods::is(z,"mpfr") && length(z) == 1L) {
    return(flint::fmpq(as.character(.pcm_mpfr_as_bigq(z, 6810L))))
  }
  stop("UNSUPPORTED_ACTUAL_RETURNED_OBJECT")
}

pcm_mpfr_mid <- function(q,p,rnd="N") {
  # ARF rounds the exact rational in the specified direction at p bits.
  # Its reduced numerator has at most p significant binary digits, up to
  # factors of two. The denominator is a power of two. Both integers and
  # their quotient are exactly representable at p bits.
  rounded <- flint::arf(q, prec = p, rnd = rnd)
  pcm_dyadic_conversion_guard(rounded)
  dyadic <- flint::fmpq(rounded)
  numerator <- Rmpfr::mpfr(as.character(flint::Num(dyadic)), precBits = p)
  denominator <- Rmpfr::mpfr(as.character(flint::Den(dyadic)), precBits = p)
  y <- numerator / denominator
  got <- Rmpfr::getPrec(y)
  if (!base::isS4(y) || !methods::is(y,"mpfr") || length(y) != 1L ||
      length(got) != 1L || is.na(got) || got != p)
    stop("STORED_MPFR_PRECISION_UNVERIFIABLE")
  y
}

pcm_mpfr_up <- function(q,p) {
  if (pcm_eq(q,pcm_zero())) return(Rmpfr::mpfr(0L,precBits=p))
  pcm_mpfr_mid(q,p,"U")
}

pcm_binary64_up <- function(q,p) {
  if (pcm_eq(q,pcm_zero())) return(0)
  # First construct an actual Rmpfr number provably >= exact q.
  # Rmpfr's MPFR -> double conversion then rounds toward +Inf,
  # preserving subnormals rather than inflating by double.xmin.
  mp <- pcm_mpfr_up(q,p)
  v <- as.numeric(mp,rnd.mode="U")
  if (is.infinite(v) && v > 0) return(Inf)
  if (!is.finite(v) || v < 0) stop("BINARY64_BOUND_NONFINITE")
  if (!pcm_le(q,flint::fmpq(v)))
    stop("BINARY64_BOUND_NOT_UPWARD")
  v
}


# If a directed p-bit intermediate contains all binary64 grid points within
# its exponent range, it cannot cross the exact directed binary64 neighbor.
# Compare the exact two distances to avoid double rounding of a midpoint.
pcm_binary64_nearest <- function(q,p) {
  left <- as.numeric(pcm_mpfr_mid(q,p,"D"),rnd.mode="D")
  right <- as.numeric(pcm_mpfr_mid(q,p,"U"),rnd.mode="U")
  if (is.infinite(left)) left <- sign(left)*.Machine$double.xmax
  if (is.infinite(right)) right <- sign(right)*.Machine$double.xmax
  if (!is.finite(left) || !is.finite(right)) stop("BINARY64_CENTER_NONFINITE")
  if (left==right) return(left)
  dl <- abs(q-pcm_return_q(left)); dr <- abs(q-pcm_return_q(right))
  if (pcm_lt(dl,dr)) return(left)
  if (pcm_lt(dr,dl)) return(right)
  b <- writeBin(left,raw(),size=8L,endian="little")
  if (bitwAnd(as.integer(b[[1L]]),1L)==0L) left else right
}

pcm_certify_pair <- function(I, tolerance, format, p) {
  if (pcm_lt(I$hi,I$lo)) stop("invalid enclosure")
  # Any center has worst endpoint error at least half the source width.
  if (pcm_lt(pcm_two()*tolerance,I$hi-I$lo)) return(list(ok=FALSE))
  m <- (I$lo+I$hi)/pcm_two()
  output_format <- format
  if (format == "auto") {
    threshold <- flint::fmpq(num="1",den="9007199254740992")
    output_format <- if (pcm_lt(I$hi,threshold)) "binary64" else "mpfr"
  }
  make_one <- function(fmt) {
    if (fmt == "binary64") {
      y <- pcm_binary64_nearest(m,p)
      yq <- pcm_return_q(y)
      e <- pcm_max(abs(I$lo-yq),abs(I$hi-yq))
      if (pcm_lt(tolerance,e)) return(list(ok=FALSE))
      bound <- pcm_binary64_up(e,p)
      if (!is.finite(bound)) return(list(ok=FALSE))
    } else {
      y <- pcm_mpfr_mid(m,p)
      yq <- pcm_return_q(y)
      e <- pcm_max(abs(I$lo-yq),abs(I$hi-yq))
      if (pcm_lt(tolerance,e)) return(list(ok=FALSE))
      bound <- pcm_mpfr_up(e,p)
    }
    bq <- pcm_return_q(bound)
    if (!pcm_le(e,bq)) stop("ACTUAL_BOUND_UNDERREPORTS_ERROR")
    list(ok=pcm_le(bq,tolerance),format=fmt,
         value=y,bound=bound, e_exact=e,b_exact=bq,
         value_exact=yq)
  }
  ans <- make_one(output_format)
  if (!ans$ok && format == "auto" && output_format == "binary64")
    ans <- make_one("mpfr")
  ans
}

pcm_log_interval <- function(I,p) {
  if (!pcm_lt(pcm_zero(),I$lo)) return(NULL)
  # Monotonicity of log: separately enclose log(L), log(U).
  l <- pcm_interval(log(pcm_ball(I$lo)))$lo
  u <- pcm_interval(log(pcm_ball(I$hi)))$hi
  if (pcm_lt(u,l)) stop("inconsistent log interval")
  list(lo=l,hi=u)
}

# When supplied, J independently encloses the logarithm at this same input.
# This permits a zero lower endpoint for I without taking log(0).
pcm_certify <- function(I,eps,eps_log,precision_format,p,J=NULL) {
  if (pcm_lt(I$hi,I$lo)) stop("invalid enclosure")
  # log(U/L) >= (U-L)/U for U >= L > 0. Refuse only this interval.
  if (is.null(J) && !is.null(eps_log) &&
      (!pcm_lt(pcm_zero(),I$lo) ||
       pcm_lt(pcm_two()*eps_log*I$hi,I$hi-I$lo))) return(NULL)
  value <- pcm_certify_pair(I,eps,precision_format,p)
  if (!value$ok) return(NULL)
  logdata <- NULL
  if (!is.null(eps_log)) {
    if (is.null(J)) J <- pcm_log_interval(I,p)
    if (is.null(J)) return(NULL)
    log_fmt <- if (precision_format == "auto") value$format else precision_format
    logdata <- pcm_certify_pair(J,eps_log,log_fmt,p)
    if (!logdata$ok && identical(precision_format,"auto") &&
        identical(log_fmt,"binary64")) {
      # The WHOLE value/log result must be one permitted format. A binary64
      # value may pass at U<2^-53 even when its logarithm cannot be rounded
      # to eps_log in binary64. Retry both values in true stored MPFR.
      value <- pcm_certify_pair(I,eps,"mpfr",p)
      if (!value$ok) return(NULL)
      logdata <- pcm_certify_pair(J,eps_log,"mpfr",p)
    }
    if (!logdata$ok) return(NULL)
  }
  list(value=value,log=logdata,log_interval=if(is.null(eps_log)) NULL else J)
}

pcm_certify_scales <- function(I,J,inp,fmt,p,counts,method) {
  verified <- pcm_certify(I,inp$eps,inp$elog,fmt,p,J)
  if (is.null(verified)) return(NULL)
  pcm_public_success(verified,I,inp$a,inp$b,inp$g,inp$x,method,p,counts,
                     inp$eps,inp$elog,fmt)
}

pcm_public_success <- function(verified,I,alpha,beta,gamma,x,
                               method,p,counts,eps,eps_log,
                               requested_precision_format,plan=NULL) {
  v <- verified$value; z <- verified$log
  structure(list(
    status="CERTIFIED_SUCCESS_CONDITIONAL_ON_IMPLEMENTATION_VALIDATION",
    method=method, precision_bits=p, precision_format=v$format,
    requested_precision_format=requested_precision_format,
    value=v$value,bound=v$bound,
    log_value=if(is.null(z)) NULL else z$value,
    log_bound=if(is.null(z)) NULL else z$bound,
    log_format=if(is.null(z)) NULL else z$format,
    input=list(alpha=pcm_string(alpha),beta=pcm_string(beta),
               gamma=pcm_string(gamma),x=pcm_string(x)),
    source_enclosure=pcm_interval_text(I),
    log_enclosure=pcm_interval_text(verified$log_interval),
    requested_eps_abs=pcm_string(eps),
    requested_eps_log=if(is.null(eps_log)) NULL else pcm_string(eps_log),
    exact_bound=pcm_string(v$b_exact),
    exact_log_bound=if(is.null(z)) NULL else pcm_string(z$b_exact),
    plan=if(is.null(plan)) NULL else list(
      N=plan$N,h=pcm_string(plan$h),
      mu=pcm_string(plan$env$mu),
      d_plus=pcm_string(plan$env$dplus),
      d_minus=pcm_string(plan$env$dminus),
      eta=pcm_string(plan$env$eta),
      split_plus=pcm_string(plan$env$Bplus),
      split_minus=pcm_string(plan$env$Bminus),
      analytical_error_upper=pcm_string(plan$EQ),
      optimum_status="FEASIBLE_ONLY_NOT_GLOBAL",
      log_refinement_from_N=if (is.null(plan$log_refinement_from_N))
        NULL else plan$log_refinement_from_N),
    counters=counts),class="prabhakar_receipt")
}

# Work-prediction ONLY. For a completely monotone function, the exact
# alternating-Taylor sandwich after m completed pairs has source width
#   a_(2m-1) = (gamma)_(2m-1) x^(2m-1) /
#                  ((2m-1)! Gamma(alpha*(2m-1)+beta)).
# This identity yields a cheap, *non-rigorous* double lgamma cost heuristic.
# The independently certified implementation recomputes every Arb enclosure.
# The predicted crossing below is strictly a scheduling decision; there is
# no implication that the source interval or the actual output will pass.
pcm_predict_taylor_work <- function(a,b,g,x,eps_abs,eps_log,I,
                                    pair_cap) {
  refuse <- function(reason) list(pairs=NA_integer_,reason=reason)
  if (pair_cap < 1L) return(refuse("NO_TAYLOR_WORK_ALLOWED"))
  v <- suppressWarnings(vapply(list(a,b,g,x,eps_abs),
    function(z) as.numeric(z), numeric(1L)))
  if (length(v)!=5L || any(!is.finite(v)) ||
      any(v[c(1L,2L,3L,5L)]<=0) || v[[4L]]<=0)
    return(refuse("DOUBLE_PREDICTOR_UNAVAILABLE"))
  aa<-v[[1L]]; bb<-v[[2L]]; gg<-v[[3L]]
  xx<-v[[4L]]; ee<-v[[5L]]
  target <- 2*ee
  if (!is.null(eps_log)) {
    if (!pcm_lt(pcm_zero(),I$lo))
      return(refuse("NO_CERTIFIED_POSITIVE_PRIOR_LOWER_BOUND"))
    elog <- suppressWarnings(as.numeric(eps_log))
    lower <- suppressWarnings(as.numeric(I$lo))
    if (!is.finite(elog) || elog <= 0 ||
        !is.finite(lower) || lower <= 0)
      return(refuse("LOG_WIDTH_PREDICTION_UNAVAILABLE"))
    # Sufficient source log-width threshold: log(U/L) <= (U-L)/L.
    # This is used only to prioritize work, never to accept a result.
    target <- min(target,2*elog*lower)
  }
  if (!is.finite(target) || target<=0)
    return(refuse("WIDTH_PREDICTION_UNAVAILABLE"))
  log_target <- log(target) - log(4)  # conservative scheduling margin
  max_scan <- as.integer(min(pair_cap,512L))
  for (m in seq_len(max_scan)) {
    n <- as.double(2L*m-1L)
    lv <- lgamma(gg+n)-lgamma(gg)-lgamma(n+1)+
          n*log(xx)-lgamma(aa*n+bb)
    if (!is.finite(lv)) return(refuse("LGAMMA_PREDICTION_NONFINITE"))
    if (lv <= log_target)
      return(list(pairs=as.integer(m),reason="PREDICTED_TAYLOR_WIDTH"))
  }
  refuse("TAYLOR_WIDTH_NOT_PREDICTED_WITHIN_CAP")
}

# Strictly BOUNDED optional dispatch preflight. All computations are for
# SCHEDULING only: no result of this function enters a certified interval.
# A CM alternating-Taylor m-pair enclosure has exact mathematical width
# a_(2m-1) = (gamma)_(2m-1) x^(2m-1) /
#              ((2m-1)! Gamma(alpha*(2m-1)+beta)).
# We enclose that positive coefficient using FLINT; test powers
# m=1,2,4,8,16 (subject to the user's existing pair cap). A passing
# upper bound is a sufficient signal to TRY Taylor first, NOT a proof
# that rounded Taylor sums or the returned R objects will meet eps_abs
# or eps_log. Underflow, resource refusals or unknown bounds cause a
# conservative Hankel-first choice; they can never cause success.
# q-transform preflight excludes guaranteed Hankel refusals only.
pcm_dispatch_guarded_plan <- function(a,b,g,x,p,eps_abs,eps_log,I,
                                      limits,check) {
  plan <- function(order,reason,pairs=NA_integer_,terms=0L,
                   skip_hankel=FALSE) {
    list(order=order,reason=reason,pairs=pairs,
         terms=as.integer(terms),skip_hankel=skip_hankel)
  }
  if (!check()) return(plan("hankel_then_taylor","PREFLIGHT_TIME_EXHAUSTED"))
  tr <- pcm_hankel_transform_power(a,b-a*g,limits$hankel_max_power)
  if (is.null(tr)) return(plan("taylor_only","HANKEL_TRANSFORM_POWER_CAP",
                               skip_hankel=TRUE))
  if (!pcm_le(x,pcm_one()))
    return(plan("hankel_then_taylor","TAYLOR_PROBE_SKIPPED_X_GT_1"))
  if (!is.null(eps_log) && !pcm_lt(pcm_zero(),I$lo))
    return(plan("hankel_then_taylor","NO_POSITIVE_LOG_LOWER_BOUND"))
  target <- eps_abs/flint::fmpq(8L)
  if (!is.null(eps_log))
    target <- pcm_min(target,I$lo*eps_log/flint::fmpq(8L))
  if (!pcm_lt(pcm_zero(),target))
    return(plan("hankel_then_taylor","NONPOSITIVE_WIDTH_TARGET"))
  cap <- as.integer(min(16L,limits$dispatch_taylor_prefer_pairs,
                        limits$taylor_pairs))
  if (cap < 1L) return(plan("hankel_then_taylor","NO_TAYLOR_BUDGET"))
  probes <- unique(as.integer(c(1L,2L,4L,8L,16L,cap)))
  probes <- sort(probes[probes <= cap])
  # Bound rational Pochhammer construction by only 2*cap-1 <=31 steps.
  # Large fmpq inputs are already limited by pcm_q's input byte caps.
  coeff <- pcm_one()
  nprev <- 0L
  for (m in probes) {
    if (!check()) return(plan("hankel_then_taylor",
                               "PREFLIGHT_TIME_EXHAUSTED",terms=nprev))
    n <- 2L*m-1L
    if (nprev < n) for (j in seq.int(nprev+1L,n)) {
      if (!check()) return(plan("hankel_then_taylor",
                                 "PREFLIGHT_TIME_EXHAUSTED",terms=j-1L))
      coeff <- coeff*x*(g+flint::fmpq(j-1L))/flint::fmpq(j)
    }
    nprev <- n
    term <- pcm_ball(coeff) *
      flint::arb_hypgeom_rgamma(pcm_ball(b+a*flint::fmpq(n)),prec=p)
    width <- pcm_interval(term)$hi
    if (pcm_le(pcm_zero(),width) && pcm_le(width,target))
      return(plan("taylor_then_hankel","UPPER_TAYLOR_TERM_PREDICTS_CHEAP",
                  pairs=m,terms=n))
  }
  plan("hankel_then_taylor","NO_CHEAP_TAYLOR_WIDTH",terms=nprev)
}

pcm_eval_one <- function(alpha,beta,gamma,x,eps_abs,eps_log,
                         precision_format,lim,check) {
  inp <- tryCatch(list(a=pcm_q(alpha),b=pcm_q(beta),g=pcm_q(gamma),
                       x=pcm_q(x),eps=pcm_q(eps_abs),
                       elog=if(is.null(eps_log)) NULL else pcm_q(eps_log)),
                  error=function(e)e)
  if (inherits(inp,"pcm_resource_exhausted"))
    return(pcm_fail("RESOURCE_EXHAUSTED",conditionMessage(inp)))
  if (inherits(inp,"error")) return(pcm_fail("INVALID_INPUT",conditionMessage(inp)))
  a <- inp$a; b <- inp$b; g <- inp$g; xx <- inp$x
  valid <- pcm_lt(pcm_zero(),a) && pcm_le(a,pcm_one()) &&
    pcm_lt(pcm_zero(),g) && pcm_le(a*g,b) &&
    pcm_le(pcm_zero(),xx) && pcm_lt(pcm_zero(),inp$eps) &&
    (is.null(inp$elog) || pcm_lt(pcm_zero(),inp$elog))
  if (!valid) return(pcm_fail("INVALID_INPUT","outside CM domain or nonpositive tolerance"))
  counts <- list(precision_attempts=0L,taylor_pairs=0L,
                 kummer_terms=0L,kummer_gate_skips=0L,
                 kummer_certification_attempts=0L,
                 hankel_attempts=0L,hankel_callbacks=0L,
                 hankel_intervals=0L,hankel_certified_successes=0L,
                 hankel_positive_anchor_updates=0L,
                 hankel_reason=NA_character_,
                 dispatch_order="legacy_hankel_first",
                 dispatch_predicted_taylor_pairs=NA_integer_,
                 dispatch_prediction_reason=NA_character_,
                 dispatch_probe_terms=0L,
                 dispatch_hankel_power_skips=0L,
                 opc_universal_plan_attempts=0L,
                 opc_universal_evaluations=0L,
                 opc_universal_nodes=0L,
                 opc_universal_reason=NA_character_,
                 opc_fixed_plans=0L,opc_fixed_completed_nodes=0L,
                 opc_fixed_reason=NA_character_,
                 opc_m4_bound_evaluations=0L,
                 opc_m4_nodes_saved=0L,
                 opc_m4_refined_used=FALSE,
                 opc_log_refinement_attempts=0L,
                 opc_log_refinement_successes=0L,
                 opc_plan_attempts=0L,opc_feasible=0L,
                 opc_step_proposals=0L,opc_bound_evaluations=0L,
                 opc_numerical_failures=0L,opc_error_examples=character())
  lastI <- NULL; last_reason <- "CERTIFICATION_TARGET_NOT_MET"
  # All statuses distinguish computational refusal from invalid CM input.
  plist <- seq.int(lim$precision_start,lim$precision_max,
                   by=lim$precision_step)
  if (utils::tail(plist,1L)!=lim$precision_max) plist <- c(plist,lim$precision_max)
  for (p in plist) {
    if (!check()) {last_reason <- "SOFT_ELAPSED_TIME_LIMIT";break}
    counts$precision_attempts <- counts$precision_attempts+1L
    flint::flintPrec(p)
    stage <- tryCatch({
      if (pcm_lt(flint::fmpq(1000000000L),xx) && pcm_le(b,flint::fmpq(4096L)) &&
          pcm_le(g,flint::fmpq(4096L)) && !(pcm_eq(a,pcm_one()) && pcm_eq(b,g))) {
        ray <- pcm_large_ray(inp,precision_format,p,counts)
        if (!is.null(ray)) return(ray)
        if (p < lim$precision_max) next
      }
      # At the origin, or for alpha = 1 and beta = gamma, use
      # log F = -x - log Gamma(beta) before extreme ordinary underflow.
      # Keep the full ordinary calculation for explicit MPFR output and
      # tolerances below the least positive binary64 number.
      # For x < 256 and 1 <= beta <= 128, log-convexity gives
      # x + log Gamma(beta) < 256 + log(127!) < 800.
      if ((pcm_eq(xx,pcm_zero()) || (pcm_eq(a,pcm_one()) && pcm_eq(b,g))) &&
          (pcm_le(flint::fmpq(256L),xx) || pcm_lt(b,pcm_one()) ||
           pcm_lt(flint::fmpq(128L),b)) &&
          (!is.null(inp$elog) || (precision_format!="mpfr" &&
                                  pcm_le(pcm_two()^(-1074L),inp$eps)))) {
        offset <- pcm_interval(lgamma(pcm_ball(b)))
        J <- list(lo=-xx-offset$hi,hi=-xx-offset$lo)
        if (pcm_le(J$hi,flint::fmpq(-800L))) {
          # exp(-800) < 2^-1075 since log(2) < 0.7. The ordinary
          # enclosure is independent of the requested log tolerance.
          I <- list(lo=pcm_zero(),hi=pcm_two()^(-1075L))
          ans <- pcm_certify_scales(I,J,inp,precision_format,p,counts,
                                    "analytical_special")
          if (!is.null(ans)) return(ans)
          lastI <- I
          next
        }
      }
      I <- pcm_source_special(a,b,g,xx,p)
      if (!is.null(I)) {
        good <- pcm_certify(I,inp$eps,inp$elog,precision_format,p)
        if (!is.null(good)) return(pcm_public_success(
          good,I,a,b,g,xx,"analytical_special",p,counts,inp$eps,inp$elog,
          precision_format))
        lastI <- I
      }
      jensen <- pcm_source_jensen(a,b,g,xx,p)
      I <- if (is.null(I)) jensen else pcm_intersect(I,jensen)
      lastI <- I
      good <- pcm_certify(I,inp$eps,inp$elog,precision_format,p)
      if (!is.null(good)) return(pcm_public_success(
        good,I,a,b,g,xx,"jensen",p,counts,inp$eps,inp$elog,
        precision_format))
      if (pcm_eq(a,pcm_one()) && pcm_lt(g,b) && check()) {
        # The positive Kummer branch avoids alternating cancellation.
        km <- pcm_source_kummer_budgeted(
          I,b,g,xx,p,lim$kummer_terms,check,
          on_step=function(current_I)
            pcm_certify(current_I,inp$eps,inp$elog,precision_format,p),
          eps_abs=inp$eps,eps_log=inp$elog)
        counts$kummer_terms <- counts$kummer_terms+km$terms
        counts$kummer_gate_skips <- counts$kummer_gate_skips+km$gate_skips
        counts$kummer_certification_attempts <-
          counts$kummer_certification_attempts+km$certification_attempts
        I <- km$interval; lastI <- I
        if (!is.null(km$accepted)) return(pcm_public_success(
          km$accepted,I,a,b,g,xx,"positive_kummer",p,counts,
          inp$eps,inp$elog,precision_format))
      }
      # Cost-aware branch ordering is OPTIONAL and fail-safe. It never
      # alters the domains or mathematical enclosures of either method.
      eligible_hankel <- isTRUE(lim$hankel) &&
        pcm_le(a,pcm_one()/flint::fmpq(2L)) &&
        pcm_le(b,pcm_one()) && pcm_lt(pcm_zero(),xx)
      taylor_first <- FALSE
      if (eligible_hankel && identical(lim$hankel_dispatch,"guarded")) {
        # This is only a bounded scheduler. A refusal to predict preserves
        # the original Hankel-first behavior. It must never certify F.
        pred <- tryCatch(pcm_dispatch_guarded_plan(
          a,b,g,xx,p,inp$eps,inp$elog,I,lim,check),
          error=function(e) list(order="hankel_then_taylor",
            reason=paste0("GUARDED_PREFLIGHT_REFUSED:",conditionMessage(e)),
            pairs=NA_integer_,terms=0L,skip_hankel=FALSE))
        counts$dispatch_predicted_taylor_pairs <- pred$pairs
        counts$dispatch_prediction_reason <- pred$reason
        counts$dispatch_probe_terms <- counts$dispatch_probe_terms +
          pred$terms
        if (isTRUE(pred$skip_hankel)) {
          eligible_hankel <- FALSE
          counts$dispatch_hankel_power_skips <-
            counts$dispatch_hankel_power_skips+1L
          counts$hankel_reason <- "TRANSFORM_POWER_LIMIT_PREFLIGHT"
        }
        taylor_first <- identical(pred$order,"taylor_then_hankel")
      } else if (eligible_hankel &&
                 identical(lim$hankel_dispatch,"cost_aware")) {
        pred <- tryCatch(pcm_predict_taylor_work(
          a,b,g,xx,inp$eps,inp$elog,I,lim$taylor_pairs),
          error=function(e) list(pairs=NA_integer_,
             reason=paste0("PREDICTOR_REFUSED:",conditionMessage(e))))
        counts$dispatch_predicted_taylor_pairs <- pred$pairs
        counts$dispatch_prediction_reason <- pred$reason
        taylor_first <- !is.na(pred$pairs) &&
          pred$pairs <= lim$dispatch_taylor_prefer_pairs
      }
      counts$dispatch_order <- if (!eligible_hankel) "taylor_only"
        else if (taylor_first) "taylor_then_hankel"
        else "hankel_then_taylor"
      arms <- if (taylor_first) c("taylor","hankel") else c("hankel","taylor")
      if (lim$opc && lim$opc_universal && lim$opc_fixed && !lim$opc_m4) {
        # This double forecast affects try order only. Every method still
        # constructs its own rigorous enclosure and checks the returned pair.
        after <- length(arms)
        if (lim$taylor_pairs>32L && check()) {
          forecast <- pcm_predict_taylor_work(a,b,g,xx,inp$eps,inp$elog,I,32L)
          if (is.na(forecast$pairs)) after <- match("taylor",arms)-1L
        }
        arms <- append(arms,"fixed",after=after)
      }
      for (arm in arms) {
        # Optional validated POSITIVE REAL INTEGRAL for a structural CM
        # subdomain; failures never become successes and do not block Taylor.
        if (identical(arm,"hankel") && eligible_hankel && check() &&
            pcm_le(a,pcm_one()/flint::fmpq(2L)) &&
            pcm_le(b,pcm_one()) && pcm_lt(pcm_zero(),xx)) {
          # The anchor provides an algebraic-scale positive lower bound
          # even when a tiny Jensen exponential was safely replaced by 0.
          # It is an independent rigorous enclosure, never an assumption.
          if (!is.null(inp$elog) && !pcm_lt(pcm_zero(),I$lo)) {
            anchored <- tryCatch(
              pcm_source_hankel_positive_anchor(I,a,b,g,xx,p),
              pcm_dyadic_budget=function(e) I)
            if (pcm_lt(I$lo,anchored$lo)) {
              counts$hankel_positive_anchor_updates <-
                counts$hankel_positive_anchor_updates+1L
              I <- anchored
              lastI <- I
            }
          }
          # Pass 1 preserves the predecessor's absolute-only tolerance,
          # but the improved x-aware tail endpoint proposal may differ.
          # Pass 2 is attempted ONLY after a bounded, valid, positive first
          # enclosure fails the final contract and eps_log was requested.
          # Both passes independently re-enclose the exact same function.
          for (pass in seq_len(2L)) {
            if (pass == 2L && (is.null(inp$elog) || !check() ||
                !pcm_lt(pcm_zero(),I$lo))) break
            if (!check()) break
            counts$hankel_attempts <- counts$hankel_attempts+1L
            hr <- tryCatch(pcm_source_hankel_positive(
              I,a,b,g,xx,p,inp$eps,check,
              max_power=lim$hankel_max_power,
              eval_limit=lim$hankel_eval_limit,
              eps_log=if (pass == 2L) inp$elog else NULL),
              error=function(e)e)
            if (inherits(hr,"error")) {
              counts$hankel_reason <- conditionMessage(hr)
              # Contradictory claimed enclosures are never a soft refusal.
              if (grepl("EMPTY_CERTIFIED_INTERSECTION",counts$hankel_reason,
                        fixed=TRUE)) stop(hr)
              if (grepl("HANKEL_CONJUGACY_CONTRADICTION",counts$hankel_reason,
                        fixed=TRUE))
                stop("EMPTY_CERTIFIED_INTERSECTION: HANKEL_CONJUGACY_CONTRADICTION")
              break
            }
            counts$hankel_callbacks <- counts$hankel_callbacks+hr$callbacks
            counts$hankel_reason <- hr$reason
            if (!isTRUE(hr$accepted)) break
            counts$hankel_intervals <- counts$hankel_intervals+1L
            I <- hr$interval; lastI <- I
            good <- pcm_certify(I,inp$eps,inp$elog,precision_format,p)
            if (!is.null(good)) {
              counts$hankel_certified_successes <-
                counts$hankel_certified_successes+1L
              return(pcm_public_success(
                good,I,a,b,g,xx,"positive_hankel_quadrature",p,counts,
                inp$eps,inp$elog,precision_format))
            }
          }
        }
        if (identical(arm,"fixed") && check()) {
          fixed <- pcm_fixed_universal_attempt(
            I,a,b,g,xx,inp$eps,inp$elog,precision_format,p,lim,check)
          counts$opc_fixed_plans <- counts$opc_fixed_plans+fixed$plans
          counts$opc_fixed_completed_nodes <-
            counts$opc_fixed_completed_nodes+fixed$nodes
          counts$opc_fixed_reason <- fixed$reason
          I <- fixed$interval; lastI <- I
          if (!is.null(fixed$accepted)) {
            out <- pcm_public_success(fixed$accepted,I,a,b,g,xx,
              "universal_cm_parabolic_m2",p,counts,inp$eps,inp$elog,
              precision_format)
            out$opc_universal_receipt <- fixed$receipt
            return(out)
          }
        }
        # Batched Taylor still uses the signed CM remainder inequalities.
        if (identical(arm,"taylor") && lim$taylor_pairs > 0L && check()) {
          tay <- pcm_source_taylor(I,a,b,g,xx,p,lim$taylor_pairs,check,
            on_pair=function(current_I)
              pcm_certify(current_I,inp$eps,inp$elog,precision_format,p))
          counts$taylor_pairs <- counts$taylor_pairs+tay$pairs
          I <- tay$interval
          lastI <- I
          if (!is.null(tay$accepted)) return(pcm_public_success(
            tay$accepted,I,a,b,g,xx,"alternating_taylor",p,counts,
            inp$eps,inp$elog,precision_format))
        }
      }
      if (isTRUE(lim$opc) && isTRUE(lim$opc_universal) && check()) {
        # M1/M2 universal CM parabolic branch, including alpha=1. This is
        # independent of the older alpha<1 candidate planner below.
        uni <- tryCatch(
          if (isTRUE(lim$opc_m4)) pcm_m4_universal_attempt(
            I,a,b,g,xx,inp$eps,inp$elog,precision_format,p,lim,check)
          else pcm_m3_universal_attempt(
            I,a,b,g,xx,inp$eps,inp$elog,precision_format,p,lim,check),
          error=function(e)e)
        if (inherits(uni,"error")) {
          if (inherits(uni,"pcm_resource_exhausted") ||
              grepl("EMPTY_CERTIFIED_INTERSECTION",conditionMessage(uni),
                    fixed=TRUE)) stop(uni)
          counts$opc_universal_reason <- paste0("REFUSED:",conditionMessage(uni))
          # A failed numerical attempt is NOT a proof of ineligibility.
        } else {
          counts$opc_universal_plan_attempts <-
            counts$opc_universal_plan_attempts+uni$tries
          counts$opc_universal_evaluations <-
            counts$opc_universal_evaluations+uni$evaluated
          counts$opc_universal_nodes <-
            counts$opc_universal_nodes+uni$nodes
          counts$opc_universal_reason <- uni$reason
          if (isTRUE(lim$opc_m4)) {
            counts$opc_m4_bound_evaluations <- uni$bound_calls
            counts$opc_m4_nodes_saved <- uni$saved_nodes
            counts$opc_m4_refined_used <- isTRUE(uni$used_refined)
          }
          I <- uni$interval; lastI <- I
          if (!is.null(uni$accepted)) {
            out <- pcm_public_success(uni$accepted,I,a,b,g,xx,
              "universal_cm_parabolic_m2",p,counts,inp$eps,inp$elog,
              precision_format)
            out$opc_universal_receipt <- uni$receipt
            return(out)
          }
        }
      }
      if (isTRUE(lim$opc) && pcm_lt(a,pcm_one()) && check()) {
        # These are feasible *corrected-majorant* contour trials, not
        # proofs of globally least N, not Garrappa's original optimal OPC.
        epsQ <- inp$eps/flint::fmpq(4L)
        candidate <- pcm_feasible_plans(a,b,g,xx,epsQ,p,lim,check)
        counts$opc_plan_attempts <- counts$opc_plan_attempts +
          candidate$attempted_candidates
        counts$opc_step_proposals <- counts$opc_step_proposals +
          candidate$step_proposals
        counts$opc_bound_evaluations <- counts$opc_bound_evaluations +
          candidate$bound_evaluations
        counts$opc_numerical_failures <- counts$opc_numerical_failures +
          candidate$numerical_failures
        counts$opc_error_examples <- utils::head(unique(c(
          counts$opc_error_examples,candidate$errors)),12L)
        counts$opc_feasible <- counts$opc_feasible+length(candidate$plans)
        if (!length(candidate$plans)) last_reason <- candidate$reason
        for (plan in candidate$plans) {
          if (!check()) break
          J <- pcm_contour_ball(a,b,g,xx,plan,p,check)
          I <- pcm_intersect(I,J)
          lastI <- I
          good <- pcm_certify(I,inp$eps,inp$elog,precision_format,p)
          if (!is.null(good)) return(pcm_public_success(
            good,I,a,b,g,xx,"corrected_symmetric_contour",p,counts,
            inp$eps,inp$elog,precision_format,plan))
          # Bounded log-aware local N refinement. Absolute-only calls do
          # not enter this branch. Every attempted node reuses the certified
          # geometry, recomputes E_Q from the original envelope, and fully
          # recomputes the contour sum (no unproved extrapolation).
          if (!is.null(inp$elog) &&
              pcm_lt(pcm_zero(),I$lo) &&
              pcm_le(I$hi-I$lo,pcm_two()*inp$eps) &&
              lim$opc_log_refine_nodes > 0L) {
            Nlast <- as.integer(min(as.double(lim$max_nodes),
               as.double(plan$N)+as.double(lim$opc_log_refine_nodes)))
            if (plan$N < Nlast) for (Nnew in seq.int(plan$N+1L,Nlast)) {
              if (!check()) break
              counts$opc_log_refinement_attempts <-
                counts$opc_log_refinement_attempts+1L
              refined <- plan
              refined$N <- as.integer(Nnew)
              refined$EQ <- pcm_plan_upper(plan$env,Nnew,plan$h,p)
              refined$log_refinement_from_N <- plan$N
              Jnew <- pcm_contour_ball(a,b,g,xx,refined,p,check)
              I <- pcm_intersect(I,Jnew)
              lastI <- I
              good <- pcm_certify(I,inp$eps,inp$elog,precision_format,p)
              if (!is.null(good)) {
                counts$opc_log_refinement_successes <-
                  counts$opc_log_refinement_successes+1L
                return(pcm_public_success(good,I,a,b,g,xx,
                  "corrected_symmetric_contour_log_refined",p,counts,
                  inp$eps,inp$elog,precision_format,refined))
              }
            }
          }
        }
      }
      NULL
    },error=function(e)e)
    if (inherits(stage,"error")) {
      last_reason <- conditionMessage(stage)
      if (inherits(stage,"pcm_resource_exhausted"))
        return(pcm_fail("RESOURCE_EXHAUSTED",last_reason,
                        enclosure=pcm_interval_text(lastI),counters=counts))
      if (grepl("EMPTY_CERTIFIED_INTERSECTION",last_reason,fixed=TRUE))
        return(pcm_fail("CERTIFICATION_FAILURE",last_reason,
                        enclosure=pcm_interval_text(lastI),counters=counts))
      # Unknown arithmetic or API exception cannot justify success.
      if (!check()) break
    }
  }
  if (!check())
    return(pcm_fail("RESOURCE_EXHAUSTED","SOFT_ELAPSED_TIME_LIMIT",
                    enclosure=pcm_interval_text(lastI),counters=counts))
  if (isTRUE(lim$fallback))
    last_reason <- paste(last_reason,"FROZEN_FALLBACK_NOT_AVAILABLE_IN_SINGLE_FILE",sep="; ")
  pcm_fail("UNRESOLVED",last_reason,
           enclosure=pcm_interval_text(lastI),counters=counts)
}
