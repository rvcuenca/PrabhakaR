library(PrabhakaR)
searchPN <- utils::getFromNamespace("searchPN", "PrabhakaR")
options(warn=2L,warnPartialMatchDollar=TRUE)
set.seed(188941L)
rng <- .Random.seed
x <- c(-259:-256,256:259)/32
m <- list(mu=0,Omega=64,family="student",shape=c(a=0.15))
Q <- gmp::as.bigq
base <- fitPN(x,m,max_iter=60L,rel_tol=1e-11)
replay <- searchPN(x,m,auto=0L,polish=0L,max_iter=60L,rel_tol=1e-11)
stopifnot(identical(replay$model,base$model),replay$ranking=="single",
          !replay$strict_best_among_returned_points,
          replay$optimality$curvature=="negative_direction",
          Q(replay$optimality$negative_curvature$upper)<0)
# Independent one-dimensional Student direction check via HVP.
pr <- replay$optimality$negative_curvature
v <- c(rho=0,pr$direction)
h <- nllPN(x,base$model,order=2L,directions=v,diagnostics=TRUE)
stopifnot(h$status=="certified",sum(Q(v)*Q(h$value$hvp[,1L])+
          abs(Q(v))*Q(h$abs_error$hvp[,1L]))<0)
for (nstart in c(0L,2L)) {
    z <- searchPN(x,m,auto=nstart,max_iter=40L,rel_tol=1e-11,
                  polish=if (nstart==0L) 20L else 3L,tol="1e-25")
    f <- z$fits[[z$selected]]
    stopifnot(z$status=="candidate",!z$global_optimality_certified,
              identical(z$evaluation,f$evaluation),identical(z$optimality,f$optimality),
              Q(tail(base$trace$lower,1L))-Q(tail(f$trace$upper,1L))>Q("649/50"),
              length(z$fits$initial$negative_steps)>0L,
              z$optimality$curvature=="positive_definite",
              Q(z$optimality$residual_upper)<Q("1/10000000"),
              Q(z$optimality$residual_lower)>=0L)
    for (fit in z$fits) {
        t <- fit$trace
        stopifnot(all(Q(t$upper[-1L])<Q(t$lower[-nrow(t)])),
                  identical(fit$model,pn_model(fit$model)),
                  fit$polish_steps==sum(t$move %in% c("negative_curvature","regularized_newton")))
    }
}
# At this geometry NLL decreases with a. At the lower endpoint this
# violates the first-order condition. At the upper endpoint it does not.
X <- rbind(diag(2),-diag(2))
for (a in c(1,1.5,2)) {
    s <- list(mu=c(0,0),Omega=diag(2)/2,family="student",shape=c(a=a))
    z <- searchPN(X,s,scope="bounded",bounds=list(a=c(1,2)),auto=0L,
                  max_iter=0L,polish=0L,tol="1e-24")
    shape <- z$optimality$shape
    truth <- 4*(log1p(1/a)-1/a)
    stopifnot(Q(shape$upper)<0L,abs(as.numeric(Q(shape$upper))-truth)<1e-12,
              shape$condition==if (a==2) "satisfied" else "violated")
    if (a==2) stopifnot(Q(z$optimality$residual_upper)<Q("1/1000000000"))
    else stopifnot(Q(z$optimality$residual_lower)>Q("1/1000"))
}
stopifnot(identical(.Random.seed,rng))
cat("Curvature, automatic search, interval descent and active bounds passed.\n")
# A low-mass concentration can require many steps to reach from wider
# scales. Challenge the default search against a hand-placed narrow start.
X <- c(-36:-33,-17:-14,-2:1,7+(-2:1)/2^18,26:29,47:50)
m <- list(mu=0,Omega=100,family="student",shape=c(a=0.08))
narrow <- list(mu=7,Omega=2^-36,family="student",shape=c(a=0.08))
z <- searchPN(X,m)
p <- searchPN(X,narrow,auto=0L)
stopifnot(z$status=="candidate",z$selected=="auto3",nrow(z$comparison)==5L,
          z$fits$auto3$start$Omega<2^-33,
          Q(z$comparison$upper[4L])<Q("12652/100"),
          Q(z$comparison$upper[4L])<Q(p$comparison$lower)+Q("1/10000000"),
          identical(.Random.seed,rng))
cat("Narrow-window concentration test passed.\n")
