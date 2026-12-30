# Run after installing the integrated package in a clean R session.
library(PrabhakaR)
stopifnot(getNamespaceVersion("PrabhakaR") >= "0.2.1",
          packageVersion("PrabhakaR") == getNamespaceVersion("PrabhakaR"))
set.seed(142119)
kernel <- prabhakar_cm(c(0,1,5), "1/2", 1, 1, diagnostics=TRUE)
print(kernel)
stopifnot(kernel$value[1L]==1, all(kernel$abs_error <= 1e-12))
law <- list(mu=c(A=0,B=0), C_eta=1.5*diag(2), nu=6, eta=1, kappa_eta=3, D_eta=1)
draw <- rPN(96L, law, return_log_density=TRUE)
if (draw$score_status == "complete") {
    check <- dPN(draw$x, draw$model, log=TRUE, diagnostics=TRUE)
    stopifnot(all(abs(check$value - draw$log_density) <=
                  check$abs_error + draw$abs_error))
} else {
    message(draw$reason)
}

# Check sample concentration separately from fitting. A guard does not
# determine whether a maximum exists at equality.
guard <- criticalGuardPN(c(0,0,10,11,12))
stopifnot(guard$status=="computed",guard$guard=="1/3",
          identical(guard$witness$rows,1:2),guard$restricted=="strict")

# Check existence in the full model guarded at A_X. This does not
# certify that a particular estimate maximizes the likelihood.
for (sample_x in list(c(0,0,10,11,12),c(0,0,0,1))) {
    decision <- attainmentPN(sample_x)
    stopifnot(verifyAttainmentPN(sample_x,decision))
}

# A zero-step fit initializes a restricted search. Check the objective gap
# separately from replay and from the rounded model's own guarantee.
goal <- "1/100"
fit <- fitJointPN(draw$x, epsilon=goal, steps=0L, reprice=TRUE)
print(fit)
saved <- unserialize(serialize(fit$checkpoint, NULL))
stopifnot(fit$replay, identical(saved, fit$checkpoint),
          verifyCompletePN(draw$x, saved, epsilon=goal))
inspection <- fitJointPN(draw$x, checkpoint=saved, inspect=TRUE, epsilon=goal)
stopifnot(inspection$replay, identical(inspection$point, fit$point),
          identical(inspection$gap, fit$gap), identical(inspection$checkpoint, saved))
if (identical(fit$rounded$status, "point_evaluated")) {
    # Use this evaluated model as a candidate, even when the gap remains open.
    record <- fit$rounded$model
    print(summary(record, eta=1))
    lp <- dPN(draw$x,record,log=TRUE)
    sim <- rPN(10L,record)
    stopifnot(length(lp)==96L,all(is.finite(lp)),identical(dim(sim),c(10L,2L)))
}
validated <- pn_model(law)
moment_example <- momentPN(c(-1, 0, 1), validated, target="T", diagnostics=TRUE)
stopifnot(all(moment_example$status=="certified"),
          all(abs(moment_example$value - c(1.5,1,1)) <= moment_example$abs_error))
radial_model <- pn_model(list(mu=c(1,-2),Omega=diag(2),family="student",shape=c(a=3)))
radial_sample <- radiusPN(rPN(12L, radial_model), radial_model)
radial_table <- dPNrad(radial_sample,radial_model,diagnostics=TRUE)
stopifnot(length(radial_sample)==12L,all(radial_sample>0),
          all(radial_table$status=="certified"),
          dPNrad(0,radial_model,squared=TRUE)==0.5)

# With d = 2 and a = 3, Pr(R^2 > 6) = (1 + 6/6)^(-3) = 1/8.
tail_table <- pPNrad(6,radial_model,squared=TRUE,lower.tail=FALSE,diagnostics=TRUE)
stopifnot(tail_table$status=="certified",
          abs(tail_table$value-1/8)<=tail_table$abs_error)

# Student shape 1/2 gives a Cauchy distribution with median -1 and scale 2.
signed_model <- pn_model(list(mu=-1, Omega=4, family="student", shape=c(a=.5)))
# The central interval [-3, 1] has standardized radius 1.
central <- pPNrad(1, signed_model, diagnostics=TRUE)
stopifnot(central$status=="certified", abs(central$value-.5)<=central$abs_error)

# Contrast, ordered marginal, and the observed radius of each row.
geo <- pn_model(list(mu=c(U=1,V=-1),Omega=diag(c(4,1)),family="student",shape=c(a=3)))
diff_model <- projectPN(geo,c(U=1,V=-1),b=c(delta=-2))
observed <- rbind(center=c(U=1,V=-1),far=c(U=7,V=3))
distance <- radiusPN(observed,geo,diagnostics=TRUE)
stopifnot(diff_model$mu==0, diff_model$Omega[1,1]==5,
          projectPN(geo,subset="V")$mu==-1,
          all(distance$value==c(0,5)),all(distance$abs_error==0))

# Posterior precision weights. Here a + d/2 = 4 and the rates are 3 and 31/2.
weights <- posteriorPN(observed,geo,diagnostics=TRUE)
stopifnot(all(weights$status=="certified"),
          all(abs(weights$value-c(4/3,8/31))<=weights$abs_error),
          all(posteriorPN(observed,geo,order=-4)==Inf))

# A total at a fixed model, followed by two shape-region queries.
total <- nllPN(observed,geo,diagnostics=TRUE)
stopifnot(total$status=="certified",total$n==2L,total$abs_error<=1e-12,
          regionPN(model=geo,eta=1)$boundary=="student",
          regionPN(6,1,2,.5)$classification=="interior")

# Intrinsic derivatives of the same negative log-likelihood.
joint <- nllPN(observed,geo,order=2L,diagnostics=TRUE)
stopifnot(joint$status=="certified")
print(joint$coordinate_names)
print(joint$value$gradient)
print(joint$curvature)
direction <- setNames(as.integer(joint$coordinate_names=="mu_1"),joint$coordinate_names)
product <- nllPN(observed,geo,order=2L,directions=direction)
stopifnot(product$status=="certified",is.null(product$value$hessian))

# The balanced sample admits an exact Gaussian optimum in the joint search.
balanced <- rbind(diag(2),-diag(2))
joint_fit <- fitJointPN(balanced,steps=0L,reprice=TRUE)
stopifnot(joint_fit$replay,joint_fit$global_optimality_certified,
          joint_fit$rounded$target_proved,
          verifyCompletePN(balanced,joint_fit$checkpoint,epsilon="1/100"))

# Compare the Gaussian member of the same fit with the single-family route.
gaussian <- pn_model(list(mu=c(0,0), Omega=diag(2), family="gaussian"))
fixed_fit <- fitPN(balanced, gaussian)
stopifnot(fixed_fit$status=="exact_mle",
          joint_fit$point$family=="gaussian",
          identical(validated$engine,"PrabhakaR-0.2.0.9031"))

# This separate estimate covers the full guarded domain.
y_set <- c(0,0,0,1,1)
laws <- mleSetPN(y_set)
stopifnot(laws$mle_set=="exact",verifyMLESetPN(y_set,laws))
