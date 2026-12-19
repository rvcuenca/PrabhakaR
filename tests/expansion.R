library(PrabhakaR)
estimatePN <- utils::getFromNamespace("estimatePN", "PrabhakaR")
set.seed(414L)
x <- matrix(rnorm(500L),250L,2L)
state <- .Random.seed
for (s in c(2,3)) {
    y <- x * exp(seq(-s,s,length.out=nrow(x)))
    fit <- estimatePN(y)
    fix <- fit$expansion
    stopifnot(fit$replayable,fit$assumed=="auto",fit$identification=="unconfirmed",
              fit$route=="calibrated",fit$calibration_eligible,
              fix$trigger,fix$search,fix$shape_changed,fix$scale_changed,
              fix$final_loss < fix$initial_loss,fix$nodes>0L,
              fix$initial_family=="ordinary",
              fit$family==if (s==2) "ordinary" else "student",
              identical(fit$model,coef(fit)),identical(state,.Random.seed))
    cat("halfwidth",s,"repair nodes",fix$nodes,fix$initial_family,"to",fit$family,
        "loss",fix$initial_loss,"to",fix$final_loss,"\n")
}
