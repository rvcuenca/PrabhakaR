library(PrabhakaR)
# A raw record from the historical completion interface can still be inspected
# and continued through the public interface, including its original target.
x <- c(-1, 0, 1, 20)
goal <- "1/1000"
previous <- utils::getFromNamespace("completeJointPN", "PrabhakaR")
decode <- utils::getFromNamespace("pointCompletePN", "PrabhakaR")
raw_fit <- previous(x, epsilon=goal, steps=1L)
saved <- unserialize(serialize(raw_fit, NULL))
a <- PrabhakaR::fitJointPN(x, checkpoint=saved, inspect=TRUE)
stopifnot(a$replay, identical(a$checkpoint, saved), identical(a$target, goal),
          identical(a$point, decode(raw_fit)), identical(a$status, "open_gap"),
          !a$global_value_certified, PrabhakaR::verifyCompletePN(x, saved, epsilon=goal),
          !PrabhakaR::verifyCompletePN(x, saved, epsilon="1/100"))
b <- PrabhakaR::fitJointPN(x, checkpoint=a$checkpoint, steps=1L)
stopifnot(b$replay, identical(b$target, goal), !b$target_changed,
          length(b$checkpoint$batches)==length(saved$batches)+1L,
          identical(b$point, decode(b$checkpoint)),
          PrabhakaR::verifyCompletePN(x, b$checkpoint, epsilon=goal))
edited <- saved
edited$gap <- "0"
damaged <- PrabhakaR::fitJointPN(x, checkpoint=edited, inspect=TRUE)
stopifnot(!PrabhakaR::verifyCompletePN(x, edited), !damaged$replay,
          identical(damaged$status, "unverified"), is.null(damaged$point),
          is.na(damaged$global_value_certified))

# Retain the pilot, radial simulation and univariate checks removed from
# the public teaching script. Private bindings stay local to this regression.
local({
    estimatePN <- utils::getFromNamespace("estimatePN", "PrabhakaR")
    rPNrad <- utils::getFromNamespace("rPNrad", "PrabhakaR")
    qPNrad <- utils::getFromNamespace("qPNrad", "PrabhakaR")
    pPN1 <- utils::getFromNamespace("pPN1", "PrabhakaR")
    qPN1 <- utils::getFromNamespace("qPN1", "PrabhakaR")
    set.seed(142119)
    law <- list(mu=c(A=0,B=0), C_eta=1.5*diag(2), nu=6, eta=1, kappa_eta=3, D_eta=1)
    draw <- rPN(96L, law, return_log_density=TRUE)
    if (draw$score_status == "complete") {
        check <- dPN(draw$x, draw$model, log=TRUE, diagnostics=TRUE)
        stopifnot(all(abs(check$value - draw$log_density) <=
                      check$abs_error + draw$abs_error))
    } else {
        message(draw$reason)
    }
    fit <- estimatePN(draw$x)
    print(fit)
    if (fit$replayable) {
        record <- unserialize(serialize(coef(fit),NULL))
        stopifnot(identical(record,fit$model))
        print(summary(fit,eta=1))
        lp <- dPN(draw$x,record,log=TRUE)
        sim <- rPN(10L,record)
        stopifnot(length(lp)==96L,all(is.finite(lp)),identical(dim(sim),c(10L,2L)))
    }
    stopifnot(draw$score_status=="complete", fit$replayable)
    radial_model <- pn_model(list(mu=c(1,-2),Omega=diag(2),family="student",shape=c(a=3)))
    radial_sample <- rPNrad(12L,radial_model)
    radial_table <- dPNrad(radial_sample,radial_model,diagnostics=TRUE)
    stopifnot(length(radial_sample)==12L,all(radial_sample>0),
              all(radial_table$status=="certified"),
              dPNrad(0,radial_model,squared=TRUE)==0.5)

    # With d = 2 and a = 3, Pr(R^2 > 6) = (1 + 6/6)^(-3) = 1/8.
    tail_table <- pPNrad(6,radial_model,squared=TRUE,lower.tail=FALSE,diagnostics=TRUE)
    cutoff_table <- qPNrad("1/8",radial_model,squared=TRUE,lower.tail=FALSE,diagnostics=TRUE)
    stopifnot(tail_table$status=="certified",cutoff_table$status=="certified",
              abs(tail_table$value-1/8)<=tail_table$abs_error,
              abs(cutoff_table$value-6)<=cutoff_table$abs_error)

    # Student shape 1/2 gives a Cauchy distribution with median -1 and scale 2.
    signed_model <- pn_model(list(mu=-1, Omega=4, family="student", shape=c(a=.5)))
    signed_p <- pPN1(c(-3,-1,1),signed_model,diagnostics=TRUE)
    signed_q <- qPN1(c("1/4","1/2","3/4"),signed_model)
    stopifnot(all(signed_p$status=="certified"), all(signed_q==c(-3,-1,1)),
              all(abs(signed_p$value-c(.25,.5,.75))<=signed_p$abs_error))

    # Contrast, ordered marginal, and the observed radius of each row.
    geo <- pn_model(list(mu=c(U=1,V=-1),Omega=diag(c(4,1)),family="student",shape=c(a=3)))
    diff_model <- projectPN(geo,c(U=1,V=-1),b=c(delta=-2))
    observed <- rbind(center=c(U=1,V=-1),far=c(U=7,V=3))
    distance <- radiusPN(observed,geo,diagnostics=TRUE)
    stopifnot(pPN1(0,diff_model)==.5, diff_model$Omega[1,1]==5,
              projectPN(geo,subset="V")$mu==-1,
              all(distance$value==c(0,5)),all(distance$abs_error==0))
})
