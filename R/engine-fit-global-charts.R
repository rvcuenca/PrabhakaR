
.fg_chart_families <- c("gaussian", "student", "linked", "beta", "ordinary")

# rho, u, v are exact rationals in the closed cone. The three redundant
# cancellation faces have the same laws as their proper representatives.
.fg_reduced_law <- function(rho, u, v, w = u + v) {
  cancelled <- w == rho && rho > 0L
  if (rho == 0L || (cancelled && v == 0L)) return(list(family = "gaussian"))
  a <- 1L/rho + as.integer(cancelled)
  if (w == 0L || (cancelled && u == 0L)) return(list(family = "student", a = a))
  if (u == 0L) return(list(family = "linked", a = a, k = 1L/v))
  alpha <- u/w
  b <- u/w^2L + as.integer(cancelled)
  list(family = if (alpha == 1L) "beta" else "ordinary",
       alpha = alpha, a = a, b = b, delta = b-alpha*a)
}

.fg_log_scale <- function(factor, upper, bits) {
  if (factor$kind == "rational") return(.fg_bound(.fg_gmp_q(factor$value), "log", upper, bits))
  a <- .fg_gmp_q(factor$a)
  b <- .fg_gmp_q(factor$b)
  alpha <- .fg_gmp_q(factor$alpha)
  .fg_bound(a, "log", upper, bits) + .fg_bound(b, "lgamma", upper, bits) -
    .fg_bound(b + alpha, "lgamma", !upper, bits)
}
