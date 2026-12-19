### R code from vignette source 'workflow.Rnw'

###################################################
### code chunk number 1: reference
###################################################
library(PrabhakaR)
x <- c(-1, 0, 1, 20)
m <- pn_model(list(mu = 0, Omega = 1, family = "student",
                   shape = c(a = 3)))
ld <- dPN(x, m, log = TRUE, diagnostics = TRUE)
data.frame(x, log_density = ld$value, error = ld$abs_error)


###################################################
### code chunk number 2: tail-and-total
###################################################
p <- pPNrad(20, m, lower.tail = FALSE, diagnostics = TRUE)
j <- nllPN(x, m, diagnostics = TRUE)
stopifnot(p$status == "certified", j$status == "certified")
rbind(tail = c(value = p$value, error = p$abs_error),
      total_NLL = c(value = j$value, error = j$abs_error))


###################################################
### code chunk number 3: comparison
###################################################
stopifnot(abs(p$value - 2 * pt(20, 6, lower.tail = FALSE)) < 1e-12,
          abs(j$value + sum(dt(x, 6, log = TRUE))) < 1e-10)


###################################################
### code chunk number 4: fit
###################################################
goal <- "1/100"
fit <- fitJointPN(x, epsilon = goal, steps = 1L)
fields <- c("status", "replay", "lower_approx", "upper_approx",
            "gap_approx")
summary(fit)[fields]


###################################################
### code chunk number 5: continue
###################################################
stopifnot(verifyCompletePN(x, fit$checkpoint, epsilon = goal))
more <- fitJointPN(x, checkpoint = fit$checkpoint, steps = 1L)
stopifnot(isTRUE(more$replay), identical(more$target, goal))
summary(more)[fields]
