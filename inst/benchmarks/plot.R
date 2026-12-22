# Reproduce the two figures from the saved benchmark results using base R.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
result_dir <- args[1L]
figure_dir <- args[2L]
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
a <- read.csv(file.path(result_dir, "accuracy.csv"))
grid <- read.csv(file.path(result_dir, "grid.csv"))
n <- nrow(grid)
stopifnot(n > 0L, !anyDuplicated(grid$id), !anyDuplicated(a[c("id", "method")]),
          nrow(a) == 4L * n, setequal(a$id, grid$id),
          all(table(a$method) == n))
p1 <- a[a$method == "pn", ]
m1 <- a[a$method == "mlf", ]
p2 <- a[a$method == "pn_log", ]
m2 <- a[a$method == "mlf_log", ]
counts <- rbind(
  c(sum(p1$abs_pass %in% TRUE), sum(p1$status == "ok" & p1$matched %in% TRUE),
    sum(p2$abs_pass %in% TRUE)),
  c(sum(m1$abs_pass %in% TRUE), sum(m1$status == "ok" & m1$matched %in% TRUE),
    sum(m2$abs_pass %in% TRUE))
)
stopifnot(all(counts >= 0 & counts <= n))
ink <- "#203044"; muted <- "#536575"; pn <- "#176E82"; ml <- "#B67A33"
cols <- c(pn, ml)
png(file.path(figure_dir, "accuracy.png"), width = 1512, height = 850,
    res = 160, type = "cairo", bg = "white")
par(mar = c(4.4, 14.0, 5.3, 2.3), family = "sans", fg = ink, col.axis = muted,
    col.lab = ink, las = 1, xaxs = "i", yaxs = "i")
bc <- barplot(counts[, 3:1, drop = FALSE], beside = TRUE, horiz = TRUE,
              col = cols, border = NA, xlim = c(0, n * 1.16),
              axisnames = FALSE, axes = FALSE, space = c(0.15, 0.9))
axis(1, at = c(0, 50, 100, n), col = "#CFD8E2", col.ticks = "#CFD8E2")
axis(2, at = colMeans(bc), labels = c("Log absolute error\n<= 1e-12",
     "Positive ordinary result\nAbs <= 1e-12; rel <= 1e-8",
     "Ordinary absolute error\n<= 1e-12"), tick = FALSE, las = 1,
     cex.axis = 0.87, hadj = 1, line = -0.2)
text(as.vector(counts[, 3:1, drop = FALSE]) + 2,
     as.vector(bc), labels = paste0(as.vector(counts[, 3:1, drop = FALSE]),
                                     "/", n), adj = 0, cex = 0.83, col = ink)
mtext("Accuracy across 154 common-domain cases", side = 3, line = 3.1,
      adj = 0, font = 2, cex = 1.35, col = ink)
mtext("Number of cases meeting the stated criterion", side = 3, line = 1.95,
      adj = 0, cex = 0.87, col = muted)
legend("topright", inset = c(0, -0.105), xpd = NA, horiz = TRUE,
       legend = c("PrabhakaR", "MittagLeffleR"), fill = cols, border = NA,
       bty = "n", cex = 0.85, text.col = ink)
mtext("Cases (out of 154)", 1, line = 2.5, cex = 0.9)
dev.off()

read_ratios <- function(kind) {
  t <- read.csv(file.path(result_dir, paste0(kind, "-timing.csv")))
  key <- if (kind == "scalar") "id" else "shape"
  stopifnot(!anyDuplicated(t[c(key, "method", "replicate")]))
  groups <- split(t, t[[key]])
  keep <- vapply(groups, function(z) {
    nrow(z) == 6L && all(z$status == "ok") &&
      all(is.finite(z$seconds) & z$seconds > 0) &&
      setequal(z$method, c("pn", "mlf")) && all(table(z$method) == 3L)
  }, logical(1))
  med <- t(vapply(groups[keep], function(z) {
    c(pn = median(z$seconds[z$method == "pn"]),
      mlf = median(z$seconds[z$method == "mlf"]))
  }, numeric(2)))
  list(ratio = med[, "mlf"] / med[, "pn"],
       aggregate = sum(med[, "mlf"]) / sum(med[, "pn"]))
}
sc <- read_ratios("scalar")
ve <- read_ratios("vector")
ratios <- list(sc$ratio, ve$ratio)
all_ratios <- unlist(ratios)
lower <- floor(log2(min(all_ratios)))
upper <- ceiling(log2(max(all_ratios)))
ticks <- 2^seq(lower, upper)
png(file.path(figure_dir, "timing.png"), width = 1512, height = 805,
    res = 160, type = "cairo", bg = "white")
par(mar = c(5.3, 8.1, 5.8, 2), family = "sans", fg = ink,
    col.axis = muted, col.lab = ink, las = 1, xaxs = "i", yaxs = "i")
plot(NA, xlim = range(log2(ticks)), ylim = c(0.4, 2.6), axes = FALSE,
     xlab = "", ylab = "", type = "n")
usr <- par("usr")
rect(usr[1], usr[3], 0, usr[4], col = "#FAF3EA", border = NA)
rect(0, usr[3], usr[2], usr[4], col = "#EAF4F5", border = NA)
abline(v = log2(ticks), col = "#D7E1E8", lty = 3)
abline(v = 0, col = "#586A79", lwd = 1.5)
set.seed(20261222)
for (j in seq_along(ratios)) {
  v <- ratios[[j]]
  y <- 3 - j
  points(log2(v), y + runif(length(v), -0.18, 0.18),
         pch = 16, cex = 0.63, col = adjustcolor(ifelse(v > 1, pn, ml), 0.65))
  segments(log2(median(v)), y - 0.29, log2(median(v)), y + 0.29,
           col = ink, lwd = 3)
  text(log2(median(v)), y + 0.37, sprintf("Median %.2fx", median(v)),
       col = ink, cex = 0.78)
}
axis(1, at = log2(ticks), labels = paste0(format(ticks, trim = TRUE,
     scientific = FALSE), "x"), col = "#CFD8E2")
axis(2, at = 2:1, labels = c(sprintf("Scalar\n(n = %d)", length(sc$ratio)),
     sprintf("Vector\n(n = %d)", length(ve$ratio))), tick = FALSE, las = 1)
mtext("Execution-time ratios for matched inputs", 3, line = 3.7, adj = 0,
      font = 2, cex = 1.35, col = ink)
mtext("Each point is a ratio of paired median times; dark marks show group medians.",
      3, line = 2.55, adj = 0, cex = 0.85, col = muted)
text(mean(c(usr[1], 0)), 2.46, "MittagLeffleR faster", cex = 0.76, col = ml)
text(usr[2] - 0.12, 2.46, "PrabhakaR faster", adj = 1, cex = 0.76, col = pn)
mtext("MittagLeffleR time / PrabhakaR time (log scale)", 1, line = 2.5, cex = 0.9)
mtext("Ratios above 1 favor PrabhakaR; 1 indicates equal time.", 1,
      line = 3.8, cex = 0.78, col = muted)
dev.off()
