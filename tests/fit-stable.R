library(PrabhakaR)
estimatePN <- utils::getFromNamespace("estimatePN", "PrabhakaR")
options(warn=2, warnPartialMatchArgs=TRUE, warnPartialMatchDollar=TRUE)
# Independent generator. The true shape, location and scatter are used
# only to check the output. Neither fit receives the parameter values.
for (seed in c(7341L,7342L,7343L,7344L)) {
    set.seed(seed)
    X <- matrix(rnorm(192),96,2)/sqrt(rchisq(96,.1)/.1)
    colnames(X) <- c("u","v")
    state <- .Random.seed
    a <- estimatePN(X,family="student")
    b <- estimatePN(X)
    stopifnot(a$replayable,b$replayable,identical(state,.Random.seed),
              a$assumed=="student",b$assumed=="auto",b$identification=="unconfirmed",
              !a$rescue$automatic_restriction,b$rescue$automatic_restriction,
              b$score_status=="profile_step",b$route=="student_rescue",
              b$tail_caution,b$calibration=="none",b$inference=="not assessed",b$global_optimality=="not assessed",
              is.finite(b$rescue$last_change),b$rescue$updates<=95L,
              identical(coef(a),coef(b)))
    law <- coef(unserialize(serialize(b,NULL)))
    stopifnot(identical(law,b$model),
              norm(law$Omega-diag(2),"F")/sqrt(2)<100,
              identical(summary(b)$statistical,summary(law)$statistical))
    u <- c(2^-8,2^10)
    g <- coef(estimatePN(sweep(X,2,u,"*")))
    stopifnot(identical(g$shape,law$shape),identical(g$mu,law$mu*u),
              identical(g$Omega,law$Omega*tcrossprod(u)))
    b$rescue$automatic_restriction <- FALSE
    stopifnot(inherits(try(coef(b),silent=TRUE),"try-error"))
}
cat("Diffuse pilot, family disclosure, units, stream and replay checks passed.\n")
# Concentrated quartiles, one very remote positive observation.
set.seed(1499)
x <- rnorm(101)
x[1L] <- 1e8
f <- estimatePN(x,family="student")
stopifnot(f$tail_caution,f$route!="student_rescue",is.null(f$rescue),
          any(grepl("Extreme radial spread",capture.output(print(f)))))
# Replay the first failed qualification draw after its exact RNG prefix.
# Check the scale against the independent quadratic Gaussian score equation.
set.seed(101722014L,kind="Mersenne-Twister",normal.kind="Inversion")
invisible(rnorm(174136L))
X <- matrix(rnorm(66L*64L),66L,64L)
before <- .Random.seed
f <- suppressWarnings(estimatePN(X,family="gaussian"))
stopifnot(identical(.Random.seed,before),f$dimension_caution,f$replayable,
          f$family=="gaussian",f$route=="mellin",f$score_status=="projected_step",
          f$expansion$phase_modulus<.12,is.null(f$expansion$phase_scale),
          is.finite(f$expansion$gaussian_profile_scale),
          all(diag(chol(coef(f)$Omega))>0))
centered <- sweep(X,2L,apply(X,2L,median))
unit <- apply(abs(centered),2L,median)
Z <- sweep(centered,2L,unit,"/")
g <- get(".pn_geometry",envir=asNamespace("PrabhakaR"))(Z)
D <- sweep(Z,2L,g$mu)
r <- rowSums((D %*% solve(g$V))*D)
expected <- log(mean(r)/ncol(X)) + 2*mean(log(unit))
stopifnot(abs(f$expansion$gaussian_profile_scale-expected)<1e-9)
cat("Specified Gaussian phase refusal repaired and profile scale independently checked.\n")
