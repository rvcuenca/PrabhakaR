library(PrabhakaR)
options(warn = 2)
Q <- gmp::as.bigq
tol <- "1e-9"
limit <- Q("1/1000000000")
law <- function(alpha, scatter = 1, a = 3) {
    pn_model(list(mu = 0, Omega = scatter, family = "ordinary",
                  shape = c(a = a, alpha = alpha, b = 750)))
}
check <- function(x, model, lg) {
    z <- dPN(x, model, log = lg, tol = tol, diagnostics = TRUE)
    y <- dPN(x, model, log = lg, tol = tol)
    stopifnot(identical(unname(y), z$value), identical(names(y), names(x)),
              identical(z$label, names(x)), identical(attr(z, "model"), model),
              is.null(attr(z, "fallback")), all(is.finite(z$abs_error)),
              all(Q(z$abs_error) >= 0), all(Q(z$abs_error) <= limit))
    for (i in seq_along(x)) {
        if (!is.finite(x[i])) {
            stopifnot(z$value[i] == (if (lg) -Inf else 0), z$abs_error[i] == 0)
        } else {
            v <- dPN(unname(x[i]), model, log = lg, tol = tol, diagnostics = TRUE)
            stopifnot(is.finite(z$value[i]),
                      abs(Q(z$value[i]) - Q(v$value)) <= Q(z$abs_error[i]) + Q(v$abs_error))
        }
    }
    z
}
# Independent vertical-inversion enclosures, rounded outward to a grid
# of width 10^-48. See the derivation in inst/density-batch.md.
contains_reference <- function(result, lower) {
    unit <- Q(10)^48L
    lo <- Q(lower)
    stopifnot((Q(result$value) - Q(result$abs_error)) * unit <= lo,
              (Q(result$value) + Q(result$abs_error)) * unit >= lo + 1L)
}
old <- getOption("flint.prec")
set.seed(516)
initial <- .Random.seed
m <- law(1/4)
# The previously unresolved alpha=5/8 model now has a native contour.
mixed <- law(5/8)
for (lg in c(TRUE, FALSE)) {
    z <- check(c(0, .25, 1.5, 12, 24), m, lg)
    stopifnot(all(diff(z$value) < 0))
    y <- check(c(2.25, 2.5, 3, 3.5, 4, 4.5, 5, 5.5), m, lg)
    stopifnot(all(diff(y$value) < 0))
    g <- check(c(0,.25,1.5,3.5,12,24), mixed, lg)
    stopifnot(all(diff(g$value) < 0))
    if (lg) {
        contains_reference(z[4, ], "-12226938425283450022940564298157288156750116197189")
        contains_reference(g[4, ], "-4855010352910717833671586411056379147700838446155")
    } else {
        contains_reference(z[4, ], "4896752022006133166085910652720341667842803")
        contains_reference(g[4, ], "7789252711456150671947591055719094139169125491")
    }
    h <- check(c(Inf,12,.25,3.5,-3.5,-Inf), mixed, lg)
    stopifnot(h$value[4]==h$value[5],h$abs_error[4]==h$abs_error[5])
    x <- c(a = Inf, b = 12, a = .25, c = -12, d = -.25, a = -Inf)
    r <- check(rep(rev(x), 3L), mixed, lg)
    stopifnot(r$value[2] == r$value[4], r$abs_error[3] == r$abs_error[5])

    # Above the contour's gamma cutoff, 0.25 needs portable arithmetic
    # and 24 needs native evaluation. Exercise both in the same call.
    u <- c(a = Inf, b = 24, c = .25, b = -24, d = -.25, a = -Inf)
    w <- check(u, law(5/8, a = 19), lg)
    stopifnot(identical(w$value[2:3], w$value[4:5]),
              identical(w$abs_error[2:3], w$abs_error[4:5]))
}

# A conversion warning inside tryCatch can turn into a caught error
# under warn = 2. Intercept the warning itself before error conversion.
q <- flint::fmpq
for (key in c("Ap", "Am", "C")) {
    env <- list(Ap = q(1), Am = q(1), C = q(1), dplus = q(1)/4L,
                dminus = q(1)/2L, eta = q(1)/2L)
    env[[key]] <- q(10)^1500L
    steps <- tryCatch(PrabhakaR:::pcm_propose_steps(env, 96L),
                      warning = function(w) stop(conditionMessage(w)))
    stopifnot(identical(steps, c("1/16", "1/8", "1/4", "1/2", "1", "2")))
}
# Rescaling coordinates must leave the log calculation feasible.
scale <- 2^-128
s <- dPN(4*scale, law(.25, scale^2), log = TRUE, tol = tol, diagnostics = TRUE)
ref <- dPN(4, m, log = TRUE, tol = tol)
stopifnot(abs(s$value + log(scale) - ref) < 2e-9, Q(s$abs_error) <= limit)
# An impossibly small tolerance must still cause a refusal.
e <- tryCatch(dPN(c(Inf,.25,12), m, log = TRUE, tol = "1e-80"), error = identity)
stopifnot(inherits(e, "prabhakar_error"), e$index == 2L,
          identical(initial, .Random.seed), identical(old, getOption("flint.prec")))
# Optional scoring must leave generation and stream advancement untouched.
smodel <- law(.25, a = .5)
set.seed(3)
plain <- rPN(2, smodel)
after <- .Random.seed
set.seed(3)
scored <- rPN(2, smodel, return_log_density = TRUE, tol = tol)
stopifnot(identical(after, .Random.seed), identical(scored$x, plain),
          identical(scored$score_status, "complete"),
          all(Q(scored$abs_error) <= limit),
          identical(scored$log_density, dPN(plain, smodel, log = TRUE, tol = tol)))
cat("Both density scales, mixed routes, repeated radii, rescaling and scoring passed.\n")

# Exact and neighboring shapes on both sides of the old cutoff.
for (alpha in c(.5-2^-52,.5,.5+2^-52,5/8,.75,1-2^-52,1)) {
    cm <- if (alpha == 1)
        pn_model(list(mu=0,Omega=1,family="beta",shape=c(a=3,delta=747))) else law(alpha)
    g <- check(c(0,.25,1.5,3.5,5,12), cm, TRUE)
    d <- check(c(0,.25,1.5,3.5,5,12), cm, FALSE)
    stopifnot(all(diff(g$value)<0),all(diff(d$value)<0),all(d$value>0))
    if (alpha == 1) {
        contains_reference(d[4, ], "7774999837557016257684845377694616095510537688")
        contains_reference(g[4, ], "-4856841841809827701646107113572155379128526676556")
    }
}
stopifnot(identical(old,getOption("flint.prec")))
cat("Both scales passed across alpha=1/2 and at the beta endpoint.\n")
