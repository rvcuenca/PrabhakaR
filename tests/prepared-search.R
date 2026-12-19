library(PrabhakaR)
local({
    op <- options(warn=2L,warnPartialMatchDollar=TRUE)
    on.exit(options(op))
    slot <- function(id) PrabhakaR:::native_prepare(NULL,NULL,FALSE,id,NULL)
    on.exit(slot("fit_leave"),add=TRUE)
    # Symmetric one-ulp perturbations must never be treated as hits.
    a <- diag(3L)
    a[1,3] <- a[3,1] <- 0.25
    b <- a
    b[1,3] <- b[3,1] <- 0.25+2^-54
    bad <- diag(3L);bad[3,1] <- bad[1,3] <- 1
    m <- function(A) list(mu=numeric(3),Omega=A,family="student",shape=c(a=2))
    chk <- function(A) nllPN(c(2,3,4),m(A),order=1L,diagnostics=TRUE)
    cold <- lapply(list(a,b),chk)
    slot("fit_enter")
    stopifnot(identical(cold,lapply(list(a,b),chk)))
    e <- tryCatch(pn_model(m(bad)),PN_error=identity)
    stopifnot(inherits(e,"PN_error"),identical(chk(b),cold[[2]]))
    k <- slot("fit_leave")
    stopifnot(k[["misses"]]>=3L,k[["hits"]]>=4L,all(slot("fit_leave")==0))
    env <- new.env(parent=emptyenv())
    for (v in c(1,1+2^-52,2:12,1)) {
        l <- PrabhakaR:::.resolve(list(mu=0,Omega=1,family="ordinary",
                                       shape=c(a=v,alpha=.5,delta=.5)),compact=TRUE)$law
        stopifnot(identical(PrabhakaR:::.fitpn_theta(l,env),
                  unname(PrabhakaR:::.pnd_shape_info(l,unified_only=TRUE))),
                  length(env$entries)<=8L)
    }
    stopifnot(length(env$entries)==8L)
    X <- rbind(diag(3L),-diag(3L),c(0,0,0),c(1,-1,1))
    ans <- fitPN(X,m(a),max_iter=2L)
    stopifnot(ans$status=="candidate",all(slot("fit_leave")==0),
              identical(ans$evaluation,nllPN(X,ans$model,tol="1e-10",
                                              diagnostics=TRUE,accelerated=TRUE)))
    # A forged receipt cannot opt into an enlarged contour budget.
    s <- list(x=1,n=1L,d=1L,theta=c("4/5","2/13","2/13"),
        location=0,geometry=1,geometry_input="scatter",shape_chart="intrinsic",
        stratum="ordinary",order=2L,dense=TRUE,directions=NULL,diagnostics=TRUE,
        eps="1e-10",binary64=TRUE,start=128L,step=128L,max_bits=512L,
        max_terms=4096L,workers=1L,seconds=35,recover=TRUE,fast_derivatives=TRUE)
    z <- PrabhakaR:::prabhakar_nll_joint_cpp(s)
    stopifnot(z$status=="CERTIFIED_POINT")
    z$method <- "recovered_derivative_mellin"
    z$terms <- 5000L
    e <- tryCatch(PrabhakaR:::.nll_jet_values(z,s,letters[1:5],NULL,gmp::as.bigq(1L)),
                  PN_error=identity)
    stopifnot(inherits(e,"PN_error"),e$status=="INTERNAL_ERROR")
    cat("Passed exact geometry, eviction, public replay and contour controls.\n")
})
