library(PrabhakaR)
allocatePN <- utils::getFromNamespace("allocatePN", "PrabhakaR")
options(warn=2L,warnPartialMatchDollar=TRUE)
ns <- asNamespace("PrabhakaR")
Q <- gmp::as.bigq

# Compare local matrix products to an enclosed derivative in the
# original chart. Nonlinear reparameterization adds an acceleration.
set.seed(178324L)
d <- 15L
n <- 72L
a <- 2
L <- diag(d)
L[lower.tri(L)] <- rnorm(d*(d-1L)/2)/8
X <- matrix(rnorm(n*d),n,d) %*% t(L)/sqrt(rgamma(n,a,a))
m <- pn_model(list(mu=seq_len(d)/60,Omega=tcrossprod(L),
                   family="student",shape=c(a=a)))
g <- nllPN(X,m,order=1L)
stopifnot(g$status=="certified",length(g$coordinate_names)==136L)
P <- ns$.fn_local_score(m,g,L)
Z <- t(forwardsolve(L,t(X)-m$mu))
op <- ns$.fn_student_operator(Z,a)
b <- op$shape(-g$value$gradient[1L]/(a*n))
M <- matrix(rnorm(d*(d+1L)),d,d+1L)
B <- M[,seq_len(d)]
B[upper.tri(B)] <- 0
h <- M[,d+1L]
M <- cbind(B,h)
s <- 1.5
pack <- function(A,eta) {
    diag(A) <- eta
    t(A)[upper.tri(A,diag=TRUE)]
}
v <- c(-s/a,-L%*%h,pack(-L%*%B,-diag(B)))
names(v) <- g$coordinate_names
acc <- c(s^2/a,2*L%*%B%*%h,pack(2*L%*%B%*%B,diag(B)^2))
j <- nllPN(X,m,order=2L,directions=v)
g1 <- sum(g$value$gradient*v)/n
g2 <- sum(j$value$hvp*v+g$value$gradient*acc)/n
r1 <- sum(P*M)-s*g$value$gradient[1L]/(a*n)
r2 <- sum(M*op$product(M))+2*s*sum(M*b$cross)+s^2*b$diagonal
stopifnot(j$status=="certified",abs(g1-r1)<1e-9,abs(g2-r2)<1e-8,
          abs(sum(g$value$gradient*acc)/n)>1e-4)
# Nonpositive and exhausted directions must not report a solved system.
ok <- function(n) TRUE
bad <- ns$.fn_cg(function(D) -D,M,ok)
stopifnot(bad$status=="truncated",bad$count==1L,all(bad$step==0),
          ns$.fn_cg(identity,M*1e-250,ok)$status=="range",
          ns$.fn_cg(identity,M*1e250,ok)$status=="range",
          ns$.fn_cg(identity,M*0,ok)$status=="solved",
          is.null(ns$.fn_student_operator(Z*1e300,a)),
          is.null(op$shape(Inf)))

z <- allocatePN(X,m,auto=0L,max_iter=4L,polish=0L,scope="bounded",
        bounds=list(a=c(1,5)),budget=18L,finish=list(calls=18L,steps=6L))
f <- z$finish
stopifnot(z$status=="candidate",f$reason=="target",f$steps>0L,
          z$spent==f$spent,z$spent<=18L,f$spent==length(f$receipts),
          !f$global_optimality_certified,f$optimality$curvature=="size_limit",
          is.null(f$optimality$negative_curvature),
          identical(f$receipts[[f$spent]]$model,f$model),
          identical(f$receipts[[f$spent]]$report,f$optimality),
          Q(f$optimality$residual_upper)<=Q(f$target),
          any(vapply(f$receipts,function(u) u$action=="student_cg_joint",TRUE)))
for (u in f$receipts) {
    stopifnot(u$model$shape[["a"]]>=1,u$model$shape[["a"]]<=5)
    if (!is.null(u$proposal))
        stopifnot(u$proposal$products>=1L,u$proposal$products<=96L)
}
for (u in f$accepted)
    stopifnot(Q(u$previous_lower)>Q(u$upper),
              f$receipts[[u$call]]$interval[2L]==u$upper)
cat("Matrix-free Student derivatives, constrained steps and receipts passed.\n")
