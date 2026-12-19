library(PrabhakaR)
options(warn=2)

# Compare alternate parameterizations using the reported enclosures. The
# law, draw and stream must agree even when numerical centers differ.
Q <- gmp::as.bigq
for (family in c("ordinary","linked")) {
    make <- function(s) pn_model(list(mu=0,Omega=1,family=family,shape=s))
    alt <- if (family=="ordinary") c(b=1.75,a=3,alpha=.5) else c(c=.125,a=3)
    exact <- if (family=="ordinary") list(delta="1/4",alpha="1/2",a="3") else
        list(k="8",a="3")
    m <- make(alt)
    ref <- make(exact)
    stopifnot(identical(m$shape,alt),identical(ref$shape,exact))
    x <- c(left=-.25,center=0,right=.25)
    u <- dPN(x,m,diagnostics=TRUE)
    v <- dPN(x,ref,diagnostics=TRUE)
    stopifnot(identical(u$label,names(x)),identical(v$label,names(x)),
              all(abs(Q(u$value)-Q(v$value))<=Q(u$abs_error)+Q(v$abs_error)))
    set.seed(9041)
    first <- rPN(7L,m)
    rng <- .Random.seed
    set.seed(9041)
    stopifnot(identical(first,rPN(7L,ref)),identical(rng,.Random.seed))
    both <- if (family=="ordinary") c(alt,delta=.25) else c(alt,k=8)
    err <- tryCatch(make(both),error=identity)
    stopifnot(inherits(err,"PN_error"),identical(err$status,"INVALID_INPUT"))
}

# The same precision policy applies to five distinct native entry points.
# Repeated input labels and a projected-model receipt must survive.
g <- pn_model(list(mu=0,Omega=1,family="gaussian"))
m <- projectPN(g,2)
x <- c(row="1/2",row="1")
limits <- list(precision_start=192L,precision_max=192L)
for (f in list(dPNrad,pPNrad,radiusPN,posteriorPN,
               function(x,m,...) momentPN(x,m,target="T",...))) {
    y <- f(x,m,precision="mpfr",control=limits,diagnostics=TRUE)
    # Gaussian posterior moments are exact constants without a working precision.
    expected_bits <- if (identical(f,posteriorPN)) 0L else 192L
    stopifnot(identical(y$label,names(x)),inherits(y$value,"mpfr"),
              all(y$status=="certified"),all(y$precision_bits==expected_bits),
              identical(attr(y,"model"),m),identical(attr(y,"conversion"),m$conversion))
    z <- f(x,m,precision="double")
    stopifnot(identical(names(z),names(x)),identical(attr(z,"model"),m),
              identical(attr(z,"conversion"),m$conversion))
}

# Keep type errors, batch limits and mathematical divergence distinct.
long <- strrep("1",393L)
for (f in list(dPNrad,pPNrad,function(x,m,...) momentPN(x,m,target="T",...))) {
    err <- tryCatch(f(long,g,control=list(unknown=TRUE)),error=identity)
    stopifnot(inherits(err,"PN_error"),identical(err$status,"RESOURCE_EXHAUSTED"))
}
t1 <- pn_model(list(mu=0,Omega=1,family="student",shape=c(a=1)))
a <- momentPN(-1,t1,target="T",diagnostics=TRUE)
b <- posteriorPN(0,t1,order="-3/2",diagnostics=TRUE)
c1 <- dPNrad(1,g,tol="1e-90",precision="double",diagnostics=TRUE)
stopifnot(a$status=="divergent",b$status=="divergent",!a$exists,!b$exists,
          identical(a$reason,"Outside the open moment domain."),
          identical(b$reason,"Outside the open posterior moment domain."),
          c1$status=="unresolved",is.na(c1$value),
          identical(c1$reason,"Precision, representation or kernel enclosure limit."),
          identical(rng,.Random.seed))
