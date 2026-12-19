library(PrabhakaR)
pPN1 <- utils::getFromNamespace("pPN1", "PrabhakaR")
qPN1 <- utils::getFromNamespace("qPN1", "PrabhakaR")
options(warn = 2)
set.seed(90619L)
initial <- .Random.seed
precision <- getOption("flint.prec")
g <- pn_model(list(family = "gaussian", mu = -1, Omega = 4))
s <- pn_model(list(family = "student", shape = c(a = "1/2"), mu = 2, Omega = 4))

# Signed support and observation scale. Omega is the squared scale.
for (low in c(TRUE, FALSE)) for (lg in c(TRUE, FALSE)) {
    x <- c(left = -Inf, mid = -1, high = 3, right = Inf)
    p <- if (lg) c(-Inf, -1, 0) else c(0, .25, 1)
    a <- pPN1(x, g, lower.tail = low, log.p = lg, diagnostics = TRUE)
    b <- qPN1(p, g, lower.tail = low, log.p = lg, diagnostics = TRUE)
    f <- pnorm(x, -1, 2, lower.tail = low, log.p = lg)
    y <- qnorm(p, -1, 2, lower.tail = low, log.p = lg)
    stopifnot(identical(names(x), a$label), all(a$value[c(1,4)] == f[c(1,4)]),
              all(b$value[c(1,3)] == y[c(1,3)]), all(a$abs_error[c(1,4)] == 0),
              all(b$abs_error[c(1,3)] == 0), all(abs(a$value[2:3]-f[2:3]) < 2e-12),
              abs(b$value[2]-y[2]) < 2e-12)
    for (tab in list(a,b))
        stopifnot(all(tab$status == "certified"), all(tab$abs_error <= 1e-12),
                  is.null(tab$squared), identical(attr(tab, "model"), g))
}

# Exact Cauchy quartiles, including cancellation at zero. Neither input
# probabilities nor inverse results have to be represented in binary64.
pr <- c(.25, .5, .75)
cutoffs <- c(0, 2, 4)
a <- pPN1(cutoffs, s, precision = "mpfr", tol = "1e-40", diagnostics = TRUE)
b <- qPN1(c("1/4", "1/2", "3/4"), s, precision = "mpfr", tol = "1e-40", diagnostics = TRUE)
stopifnot(all(abs(a$value-pr) <= a$abs_error), all(a$abs_error <= 1e-40),
          all(abs(b$value-cutoffs) <= b$abs_error), all(b$abs_error <= 1e-40))
stopifnot(pPN1(-1, g) == .5, qPN1(.5, g) == -1,
          pPN1(79, g, lower.tail = FALSE, log.p = TRUE) < -800,
          qPN1(-800, g, log.p = TRUE) < -79)

for (family in c("gaussian", "student", "linked", "beta", "ordinary")) {
    shape <- switch(family, gaussian = NULL, student = c(a = 3), linked = c(a = 2, k = 4),
                    beta = c(a = 2, delta = 1.5), ordinary = c(a = 2, alpha = .75, delta = .625))
    m <- pn_model(list(family = family, shape = shape, mu = -3, Omega = 4))
    x <- c(-5, -4, -3, -2, -1)
    p <- pPN1(x, m)
    v <- qPN1(p, m)
    stopifnot(all(diff(p) > 0), all(diff(v) > 0),
              max(abs(p-pPN1(rev(x), m, lower.tail = FALSE))) < 2e-12,
              max(abs(x-v)) < 1e-9, max(abs(x-qPN1(rev(p),m,lower.tail=FALSE))) < 1e-9)
}

for (fn in list(pPN1, qPN1)) {
    bad <- fn(.1, g, precision = "double", tol = "1e-50", diagnostics = TRUE)
    bin <- fn(.1, g, diagnostics = TRUE)
    txt <- fn("1/10", g, precision = "mpfr", diagnostics = TRUE)
    bound <- rbind(rbind(bin, txt), bad)
    stopifnot(bad$status == "unresolved", is.na(bad$value), is.na(bad$abs_error),
              inherits(bound, "prabhakar_evaluation"), is.null(attr(bound, "model")),
              methods::is(bound$value, "mpfr"), bound$value[1] == bin$value,
              bound$value[2] == txt$value, is.na(bound$value[3]),
              identical(bound[[1]], c(as.character(gmp::as.bigq(.1)), "1/10", as.character(gmp::as.bigq(.1)))))
}
relay <- function(...) qPN1(...)
badmodel <- list(mu = c(0, 1), Omega = diag(2), family = "gaussian")
for (expr in as.list(expression(
    pPN1(NA_real_,g), pPN1("1/0",g), pPN1(1,g,squared=FALSE), pPN1(-Inf,badmodel),
    qPN1(0,pn_model(badmodel)), relay(.5,g,p=,model=), relay(.5,g,log.p=),
    qPN1("1e-400",s,log.p=TRUE), qPN1("1.00000000000000000001",g),
    qPN1(.25,g,lower=FALSE), qPN1(.1,g,precision="double",tol="1e-50")
))) stopifnot(inherits(tryCatch(eval(expr),error=identity),"error"))
stopifnot(identical(.Random.seed, initial), identical(getOption("flint.prec"), precision))
cat("Signed observation probability and quantile checks passed.\n")
