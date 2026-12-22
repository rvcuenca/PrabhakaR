# Reproduce the README density figures from the repository root.
# Run: Rscript inst/examples/density-plots.R
dir.create("inst/figures", recursive = TRUE, showWarnings = FALSE)

png("inst/figures/pn-density-univariate.png", width = 1200, height = 620, res = 144)
library(PrabhakaR)

specs <- list(
  Gaussian = list(family = "gaussian"),
  Student = list(family = "student", shape = c(a = 2)),
  Linked = list(family = "linked", shape = c(a = 2, c = 0.25)),
  Beta = list(family = "beta", shape = c(a = 2, delta = 0.5)),
  Ordinary = list(family = "ordinary",
                  shape = c(a = 2, alpha = 0.5, delta = 0.5))
)

models <- lapply(specs, function(s) {
  pn_model(c(s, list(mu = 0, Omega = 1)))
})

x <- seq(-8, 8, length.out = 401)
density <- vapply(models, function(m) dPN(x, m), numeric(length(x)))
log_density <- vapply(models, function(m) dPN(x, m, log = TRUE),
                      numeric(length(x)))

cols <- c("#222222", "#0072B2", "#D55E00", "#009E73", "#CC79A7")
op <- par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.7, 0.8))
matplot(x, density, type = "l", lty = 1:5, col = cols, lwd = 2,
        xlim = c(-4, 4), xlab = "x", ylab = "Density", main = "Ordinary scale")
legend("topright", legend = names(models), col = cols, lty = 1:5,
       lwd = 2, bty = "n", cex = 0.85)
matplot(x, log_density, type = "l", lty = 1:5, col = cols, lwd = 2,
        xlab = "x", ylab = "Log density", main = "Logarithmic scale")
par(op)
invisible(dev.off())

png("inst/figures/pn-density-bivariate.png", width = 910, height = 820, res = 144)
library(PrabhakaR)

model2 <- pn_model(list(
  family = "ordinary",
  shape = c(a = 2, alpha = 0.5, delta = 0.5),
  mu = c(0, 0),
  Omega = matrix(c(1, 0.6, 0.6, 1), nrow = 2)
))

g <- seq(-4, 4, length.out = 81)
xy <- as.matrix(expand.grid(x1 = g, x2 = g))
z <- matrix(dPN(xy, model2), nrow = length(g))

filled.contour(g, g, z, asp = 1,
               color.palette = function(n) hcl.colors(n, "YlGnBu"),
               xlab = expression(x[1]), ylab = expression(x[2]),
               main = "Bivariate Prabhakar-normal density",
               key.title = title(main = "Density", cex.main = 0.9))
invisible(dev.off())

png("inst/figures/pn-density-surface.png", width = 1080, height = 850, res = 144)
# Reuse g and z from the preceding bivariate density example.
facet_height <- (z[-1, -1] + z[-1, -ncol(z)] +
                 z[-nrow(z), -1] + z[-nrow(z), -ncol(z)]) / 4
palette <- hcl.colors(64, "YlGnBu")
facet_col <- palette[1L + floor(63 * facet_height / max(z))]

p <- persp(g, g, z, theta = -35, phi = 30, expand = 0.7,
           zlim = c(0, 1.05 * max(z)), col = facet_col,
           border = NA, shade = 0.12, ticktype = "detailed",
           nticks = 5, cex.axis = 0.85, xlab = "", ylab = "", zlab = "",
           main = "Bivariate Prabhakar-normal density")
text(trans3d(0, -5.6, 0, p), expression(x[1]), xpd = NA)
text(trans3d(-5.6, 0, 0, p), expression(x[2]), xpd = NA)
text(trans3d(-5.5, 4.8, max(z) / 2, p), "Density", pos = 2, xpd = NA)
invisible(dev.off())
