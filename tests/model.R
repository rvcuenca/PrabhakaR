library(PrabhakaR)
options(warn=2)
set.seed(81035L)
before <- .Random.seed
reject <- function(expr) {
    e <- tryCatch({ force(expr); NULL }, error=identity)
    stopifnot(inherits(e,"error"))
    invisible(e)
}

# Preserve the supplied active chart, label order and exact input types.
for (entry in list(
        list("gaussian",NULL),
        list("student",c(a="0.75")),
        list("linked",list(k=2L,a="3/4")),
        list("linked",c(a=.75,c=.5)),
        list("beta",c(delta="1/2",a="3/4")),
        list("ordinary",list(a="3/4",alpha=.5,delta="1/8")),
        list("ordinary",c(alpha="1/2",b="1/2",a="3/4")))) {
    spec <- list(mu=c(z=0,b=1,a=-1), Omega=diag(3), family=entry[[1L]],
                 shape=entry[[2L]])
    m <- pn_model(spec=spec)
    y <- summary(object=m)
    domains <- y$moment_domains
    gaussian <- m$family == "gaussian"
    stopifnot(identical(class(m),"PN_model"), identical(m$schema,1L),
              identical(m$engine,"PrabhakaR-0.2.0.9031"),
              identical(m$shape,spec$shape), identical(m$variables,names(spec$mu)),
              identical(m,pn_model(unserialize(serialize(m,NULL)))),
              identical(m,attr(dPN(spec$mu,spec,diagnostics=TRUE),"model")),
              identical(y$shape,spec$shape), identical(y$conversion,m$conversion),
              identical(y$Omega,spec$Omega), identical(y$mean,spec$mu),
              y$mean_exists, identical(y$covariance_exists,gaussian),
              y$statistical$status=="complete", y$adaptive,
              identical(domains$target,c("S","T","R","R2")),
              !any(domains$lower_closed | domains$upper_closed),
              identical(domains$lower,c(rep(if (gaussian) "-Inf" else "-3/4",2),
                                        "-3","-3/2")),
              identical(domains$upper,if (gaussian) rep("Inf",4)
                        else c("Inf","Inf","3/2","3/4")))
}

# Endpoints and tiny rational perturbations that binary64 would discard.
student <- function(a) pn_model(list(mu=c(u=2),Omega=c(u=3),
                                     family="student",shape=list(a=a)))
for (a in c("1/2","0.50000000000000000001","1","1.00000000000000000001")) {
    y <- summary(student(a))
    stopifnot(identical(y$mean_exists,a!="1/2"),
              identical(y$covariance_exists,a=="1.00000000000000000001"),
              identical(is.null(y$mean),!y$mean_exists),
              identical(is.null(y$covariance_formula),!y$covariance_exists),
              identical(y$mu,c(u=2)), identical(dimnames(y$Omega),list("u","u")))
}
for (a in c("1e-500","1e500")) {
    y <- summary(student(a))
    stopifnot(y$statistical$status=="unresolved",
              identical(y$mean_exists,a=="1e500"),
              identical(y$covariance_exists,a=="1e500"),
              !y$moment_domains["R","upper"] %in% c("Inf","0"))
}

# Statistical conversion has its own receipt and does not fix summary eta.
s <- list(mu=0,C_eta=c(x=1.5),nu=6,eta=1,kappa_eta=3,D_eta=1)
m <- pn_model(s)
y <- summary(m,eta=1)
stopifnot(identical(m$conversion$requested,s), identical(y$conversion,m$conversion),
          !y$conversion$certified, y$conversion$status=="numerical",
          identical(y$variables,"x"), y$statistical$status=="complete",
          y$statistical$C_eta[1L]==1.5, !y$adaptive, summary(m)$adaptive,
          summary(m)$statistical$eta==6/22,
          summary(m,eta=1.5)$statistical$status=="partial",
          summary(m,eta=3)$statistical$status=="unavailable")
for (code in 9000:9025) {
    old <- m
    old$engine <- old$check$engine <- paste0("PrabhakaR-0.2.0.",code)
    stopifnot(identical(old,pn_model(old)), identical(summary(old)$engine,old$engine),
              identical(old,attr(dPN(0,old,diagnostics=TRUE),"model")))
}

# Numerical limits do not change a mathematical domain decision.
small <- summary(m,eta=2^-537*sqrt(.65/trigamma(3)))$statistical
stopifnot(small$status=="unresolved", is.na(small$kappa_eta),
          small$fourth_fractional_moment_exists)
O <- matrix(c(1,1,1,1+2^-52),2)
h <- pn_model(list(mu=c(0,0),Omega=O,family="student",shape=c(a=3)))
st <- summary(h,eta=1)
stopifnot(st$covariance_exists, st$statistical$status=="unresolved",
          is.null(st$statistical$C_eta))

relay <- function(...) pn_model(...)
relay_summary <- function(...) summary(...)
reject(pn_model())
reject(pn_model(spe=s))
reject(relay(s=s))
reject(relay(s,extra=1))
reject(summary(obj=m))
reject(relay_summary(m,e=1))
reject(summary(m,1))
for (bad in list(0,-1,Inf,NA_real_,TRUE,1:2,matrix(1),"1"))
    reject(summary(m,eta=bad))
reject(pn_model(c(s,list(Omega=1))))
reject(pn_model(c(s,list(mu=0))))
reject(pn_model(list(family="gaussian",mu=c(u=0),Omega=c(v=1))))
reject(pn_model(list(family="gaussian",mu=1:2,Omega=matrix(1,2,2))))
reject(pn_model(list(family="student",mu=0,Omega=1,shape=list(a="1/0"))))
damaged <- m
damaged$mu <- 1
reject(pn_model(damaged))
reject(summary(damaged))
damaged$check$mu <- 1
damaged$engine <- damaged$check$engine <- "PrabhakaR-unknown"
reject(pn_model(damaged))

# Only a positive-size simulation requires the resolution screen.
offset <- pn_model(list(mu=2^70,Omega=1,family="gaussian"))
stopifnot(summary(offset)$mean==2^70, nrow(rPN(0,offset))==0L,
          reject(rPN(1,offset))$status=="REPRESENTATION_LIMIT",
          identical(before,.Random.seed))
