library(PrabhakaR)
q <- gmp::as.bigq
set.seed(9033);X <- matrix(rnorm(40L),20L);X[1L,] <- c(8,-7)
g <- PrabhakaR:::.c33_geometry(X)
z <- list(data=X,geometry=g,pin=PrabhakaR:::.c34_pin(X,g))
node <- list(f=3L,l=c("1/2","1179202/10000000"),
                h=c("5000003/10000000","1179205/10000000"))
v <- PrabhakaR:::.c34_betabox(z,node,224L)
stopifnot(!is.null(v),q(v$lb)<=q(v$ub),q(v$ub)-q(v$lb)<q(2L)^(-160L),
          all(q(v$point$theta[1:2])>=q(node$l)),all(q(v$point$theta[1:2])<=q(node$h)))
u <- PrabhakaR:::.c34_vertex(z,node,192L)
stopifnot(!is.null(u),q(u$lb)<=q(v$ub),q(v$lb)<=q(u$ub))
