library(PrabhakaR)
certifyJointPN <- utils::getFromNamespace("certifyJointPN", "PrabhakaR")
regionsJointPN <- utils::getFromNamespace("regionsJointPN", "PrabhakaR")
tightenGeometryPN <- utils::getFromNamespace("tightenGeometryPN", "PrabhakaR")
x <- c(-5,-2,-1,0,1,2,5)
z <- certifyJointPN(x,keep_tree=TRUE,max_steps=42L)
r <- regionsJointPN(z)
v <- tightenGeometryPN(z)
q <- gmp::as.bigq
stopifnot(v$checksum==z$checksum,all(v$weights[,1]>=r$weights[,1]),
          all(v$weights[,2]<=r$weights[,2]),all(v$normalized[,2]==1),
          all(v$diagnostics$mu_width_ratio<=1),
          q(v$geometry$mu[1,1])<=0L,q(v$geometry$mu[1,2])>=0L,
          q(v$geometry$Omega_lower[1,1])<=q(v$geometry$Omega_upper[1,1]))
sm <- tightenGeometryPN(z,steps=1L,bands=1L)
stopifnot(all(sm$weights[,1]>=r$weights[,1]))
bad <- function(x) inherits(try(x,silent=TRUE),"try-error")
edited <- z
edited$proof$weights[1,1] <- .1
stopifnot(bad(tightenGeometryPN(edited)),bad(tightenGeometryPN(z,s=2L)),
          bad(tightenGeometryPN(z,steps=0)),bad(tightenGeometryPN(z,bands=17L)),
          bad(tightenGeometryPN(z,bands=NA)),bad(tightenGeometryPN(z,steps=2.3)))
