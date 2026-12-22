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

library(PrabhakaR)

shape_values <- list(
  a = c(0.75, 2, 6),
  alpha = c(0.125, 0.5, 0.875),
  delta = c(0.125, 0.5, 2)
)

make_model <- function(parameter, value, mu, Omega) {
  shape <- c(a = 2, alpha = 0.5, delta = 0.5)
  shape[parameter] <- value
  pn_model(list(family = "ordinary", shape = shape,
                mu = mu, Omega = Omega))
}

png("inst/figures/pn-shape-univariate.png", width = 1440, height = 900, res = 144)
x <- seq(-12, 12, length.out = 401)
curves <- lapply(names(shape_values), function(parameter) {
  models <- lapply(shape_values[[parameter]], function(value) {
    make_model(parameter, value, mu = 0, Omega = 1)
  })
  list(
    density = vapply(models, function(m) dPN(x, m), numeric(length(x))),
    log_density = vapply(models, function(m) dPN(x, m, log = TRUE),
                         numeric(length(x)))
  )
})
names(curves) <- names(shape_values)

cols <- c("#0072B2", "#222222", "#D55E00")
styles <- c(1, 2, 3)
density_limits <- c(0, max(vapply(curves, function(y) max(y$density), 0.0)))
log_limits <- range(vapply(curves, function(y) range(y$log_density), numeric(2)))

op <- par(mfrow = c(2, 3), mar = c(3.4, 3.8, 2.3, 0.8),
          mgp = c(2.2, 0.65, 0), tcl = -0.3)
for (parameter in names(curves)) {
  matplot(x, curves[[parameter]]$density, type = "l", col = cols,
          lty = styles, lwd = 2, xlim = c(-4, 4), ylim = density_limits,
          xlab = "x", ylab = "Density", main = paste("Vary", parameter))
  legend("topright", paste(parameter, "=", shape_values[[parameter]]),
         col = cols, lty = styles, lwd = 2, bty = "n", cex = 0.88)
}
for (parameter in names(curves)) {
  matplot(x, curves[[parameter]]$log_density, type = "l", col = cols,
          lty = styles, lwd = 2, xlim = c(0, 12), ylim = log_limits,
          xlab = "x", ylab = "Log density")
}
par(op)
invisible(dev.off())

png("inst/figures/pn-shape-bivariate.png", width = 1235, height = 1160, res = 144)
g <- seq(-5, 5, length.out = 61)
xy <- as.matrix(expand.grid(x1 = g, x2 = g))
Omega2 <- matrix(c(1, 0.6, 0.6, 1), nrow = 2)
grids <- lapply(names(shape_values), function(parameter) {
  lapply(shape_values[[parameter]], function(value) {
    m <- make_model(parameter, value, mu = c(0, 0), Omega = Omega2)
    matrix(dPN(xy, m, log = TRUE), nrow = length(g))
  })
})

# One color scale and the same log-density contour levels for all panels.
breaks <- seq(floor(min(unlist(grids))), ceiling(max(unlist(grids))),
              length.out = 65)
cols <- hcl.colors(64, "Viridis")

op <- par(no.readonly = TRUE)
layout(matrix(c(1, 2, 3, 10, 4, 5, 6, 10, 7, 8, 9, 10),
              nrow = 3, byrow = TRUE), widths = c(1, 1, 1, 0.35))
par(mar = c(2.0, 2.4, 1.9, 0.5), oma = c(2.0, 2.0, 0.4, 0.2),
    mgp = c(1.6, 0.45, 0), tcl = -0.25)
for (i in seq_along(grids)) {
  parameter <- names(shape_values)[i]
  for (j in seq_along(grids[[i]])) {
    z <- grids[[i]][[j]]
    image(g, g, z, col = cols, breaks = breaks, asp = 1,
          useRaster = TRUE, axes = FALSE, xlab = "", ylab = "",
          main = paste(parameter, "=", shape_values[[parameter]][j]))
    axis(1, at = c(-4, 0, 4))
    axis(2, at = c(-4, 0, 4), las = 1)
    box()
    contour(g, g, z, levels = c(-16, -12, -8, -4), add = TRUE,
            drawlabels = FALSE, col = "white", lwd = 0.7)
  }
}
par(mar = c(2, 0.3, 2, 2.8))
key <- matrix((head(breaks, -1) + tail(breaks, -1)) / 2, nrow = 1)
image(c(0, 1), breaks, key, col = cols, breaks = breaks,
      useRaster = TRUE, axes = FALSE, xlab = "", ylab = "")
axis(4, las = 1)
box()
mtext("Log density", side = 3, line = 0.3, cex = 0.85)
mtext(expression(x[1]), side = 1, outer = TRUE, line = 0.5)
mtext(expression(x[2]), side = 2, outer = TRUE, line = 0.5)
layout(1)
par(op)
invisible(dev.off())
