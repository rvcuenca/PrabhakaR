# Regression for a common-row-scale Student sample with extreme leverage.
# The linked tree previously returned a hard arithmetic refusal here.
library(PrabhakaR)
set.seed(436203L)
x <- matrix(rnorm(18L*3L),18L)*sqrt(.5/rchisq(18L,.5))
native <- utils::getFromNamespace("native_joint_tree","PrabhakaR")
z <- native(x,c(160L,2L,13L,0L,0L,1L),c(60,rep(0,4)),list(),numeric())
stopifnot(identical(z$code,0L),all(is.finite(z$state)),z$state[1L]<=z$state[2L])
