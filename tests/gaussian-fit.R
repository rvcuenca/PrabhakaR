library(PrabhakaR)
options(warn=2L)
mle <- get(".pn_gaussian_mle",envir=asNamespace("PrabhakaR"))
roundq <- get(".pn_gaussian_round",envir=asNamespace("PrabhakaR"))
Q <- gmp::as.bigq

# Exact Gaussian solutions include samples with an observation at the mean.
a <- mle(matrix(-6:6))
b <- mle(matrix(1:12))
c0 <- mle(matrix(c(1:11,100)))
stopifnot(a$represented_exact,is.na(a$reason),a$model$mu==0,a$model$Omega==14,
          identical(pn_model(a$model),a$model),!b$represented_exact,
          b$exact$mu=="13/2",b$exact$Omega=="143/12",b$model$Omega==143/12,
          c0$exact$mu=="83/6",c0$exact$Omega=="24629/36")

# Compare to a separate calculation using exact centered residuals.
X <- cbind(U=c(1,2,6,9,2),V=c(12,2,7,1,8),W=c(-1,13,-9,4,-7))
r <- mle(X)
stopifnot(identical(r$model$variables,colnames(X)),
          identical(dimnames(r$exact$Omega),rep(list(colnames(X)),2)),
          identical(names(r$exact$mu),colnames(X)))
for (i in 1:3) for (j in 1:3) {
    u <- Q(X[,i])
    v <- Q(X[,j])
    ref <- sum((u-sum(u)/5L)*(v-sum(v)/5L))/5L
    stopifnot(Q(r$exact$mu[i])==sum(u)/5L,Q(r$exact$Omega[i,j])==ref)
}

# Midpoints go to the even neighbor. Large translations preserve small
# contrasts in the fraction record, even if the center itself rounds.
for (offset in 0:1) {
    t0 <- 2^52+offset
    s <- mle(matrix(c(t0,t0+1)))
    stopifnot(!s$represented_exact,Q(s$exact$mu)==Q(t0)+Q("1/2"),
              s$model$mu==t0+offset,s$model$Omega==1/4)
}
tiny <- 2^-1074
stopifnot(identical(roundq(Q(-5:5)*Q(tiny)/2L),
                    c(-2,-2,-2,-1,0,0,0,1,2,2,2)*tiny))
edge <- Q(.Machine$double.xmax)+Q(2L)^970L
stopifnot(identical(roundq(c(edge-1L,edge,-edge)),c(.Machine$double.xmax,Inf,-Inf)))
sub <- mle(matrix(c(-2^-537,2^-537)))
stopifnot(sub$represented_exact,sub$model$Omega==tiny)

# The optimal scatter may overflow, underflow or lose strict positivity.
# Retain the exact optimum. Do not perturb a rounded singular matrix.
for (Z in list(matrix(c(0,tiny)),matrix(c(0,2^1023)),
               cbind(x=1:3,y=c(1,2,3+2^-50)))) {
    z <- mle(Z)
    stopifnot(is.null(z$model),!z$represented_exact,nzchar(z$reason),
              all(Q(diag(z$exact$Omega))>0L))
    if (ncol(Z)==2L) {
        S <- z$exact$Omega
        stopifnot(Q(S[1,1])*Q(S[2,2])>Q(S[1,2])^2L)
    }
}
cat("Gaussian exact fit and representation checks passed.\n")
