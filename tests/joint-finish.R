library(PrabhakaR)
searchPN <- utils::getFromNamespace("searchPN", "PrabhakaR")
allocatePN <- utils::getFromNamespace("allocatePN", "PrabhakaR")
local({
    opts <- options(warn=2L,warnPartialMatchDollar=TRUE)
    on.exit(options(opts))
    ns <- asNamespace("PrabhakaR")
    Q <- gmp::as.bigq
    x <- matrix(-3:3,7,1,dimnames=list(NULL,"x"))
    for (family in c("linked","beta","ordinary")) {
        s <- switch(family,linked=c(a=1,c=.125),beta=c(a=1,delta=1),
                    ordinary=c(a=1,alpha=.5,delta=1))
        m <- list(mu=c(x=0),Omega=2,family=family,shape=s)
        box <- rev(lapply(s,function(v) c(v*.5,v*1.5)))
        f <- searchPN(x,m,scope="bounded",bounds=box,auto=0L,max_iter=0L,polish=0L,
            finish=list(calls=16L,steps=6L,target=1e-8,joint=TRUE))$finish
        stopifnot(f$spent==length(f$receipts),f$spent<=16L,
                  f$steps>0L,f$steps<=6L,f$steps==length(f$accepted),
                  !f$global_optimality_certified,f$reason=="target",
                  Q(f$optimality$residual_upper)<=Q(1e-8),
                  identical(f$model,attr(f$evaluation,"model")),
                  identical(f$optimality,f$receipts[[f$spent]]$report),
                  identical(f$model,f$receipts[[f$spent]]$model),
                  f$receipts[[f$accepted[[1L]]$call]]$action=="bounded_joint")
        for (r in f$receipts) {
            stopifnot(identical(r$model$variables,"x"))
            for (key in names(box)) stopifnot(r$model$shape[[key]]>=box[[key]][1L],
                                              r$model$shape[[key]]<=box[[key]][2L])
        }
        for (a in f$accepted) stopifnot(Q(a$upper)<Q(a$previous_lower),
            identical(f$receipts[[a$call]]$interval[2L],a$upper))
        # An independently requested, unaccelerated scalar price must overlap.
        fresh <- nllPN(x,f$model,tol="1e-26",precision="mpfr",diagnostics=TRUE)
        center <- ns$.sp_q(fresh$value)
        radius <- ns$.sp_q(fresh$abs_error)
        stopifnot(fresh$status=="certified",center+radius>=Q(f$bounds$lower),
                  center-radius<=Q(f$bounds$upper))
    }

    m <- pn_model(list(mu=c(x=0),Omega=2,family="linked",shape=c(c="1/8",a="1")))
    box <- list(a=c(.5,1.5))
    run <- function(finish,cpu=NULL) allocatePN(x,m,scope="bounded",bounds=box,
        auto=0L,max_iter=0L,polish=0L,budget=12L,cpu_seconds=cpu,tol="1e-24",finish=finish)
    opt <- list(calls=12L,joint=TRUE)
    f <- run(opt)$finish
    stopifnot(f$steps>0L,f$receipts[[f$accepted[[1L]]$call]]$action=="bounded_joint",
              all(vapply(f$receipts,function(r) identical(r$model$shape[["c"]],"1/8"),TRUE)),
              run(opt,0)$spent==0L,
              identical(run(list(calls=4L)),run(list(calls=4L,joint=FALSE))))
    for (b in list(NA,0,1,"TRUE",NULL,matrix(TRUE),c(TRUE,FALSE),structure(TRUE,class="flag"))) {
        err <- tryCatch(run(list(calls=2L,joint=b)),PN_error=identity)
        stopifnot(inherits(err,"PN_error"),err$status=="INVALID_INPUT")
    }
    for (b in list(list(calls=1L,joi=TRUE),list(calls=1L,joint=TRUE,joint=FALSE))) {
        err <- tryCatch(run(b),PN_error=identity)
        stopifnot(inherits(err,"PN_error"),err$status=="INVALID_INPUT")
    }

    h <- nllPN(x,m,order=2L,diagnostics=TRUE)
    p <- ns$.fn_pull(m,box,h)
    # At a=1, d rho/da = -1 and d^2 rho/da^2 = 2.
    stopifnot(abs(p$H[1L,1L]-h$value$hessian[1L,1L]-2*h$value$gradient[1L])<1e-12,
              abs(h$value$gradient[1L])>1e-4)
    for (attack in c("model","order","label","shape","dimension")) {
        bad <- h
        if (attack=="model") attr(bad,"model") <- f$model
        if (attack=="order") bad$order <- 1L
        if (attack=="label") colnames(bad$value$hessian) <- rev(bad$coordinate_names)
        if (attack=="shape") bad$coordinate_names[1L] <- "a"
        if (attack=="dimension") bad$value$hessian <- as.vector(bad$value$hessian)
        e <- tryCatch(ns$.fn_pull(m,box,bad),PN_error=identity)
        stopifnot(inherits(e,"PN_error"),e$status=="INTERNAL_ERROR")
    }
    # Singular and indefinite examples, and a malformed numerical proposal.
    S <- diag(c(-1,2,0))
    v <- ns$.fn_faces(S,c(1,-1,-.5),rep(-1,3),rep(1,3))
    stopifnot(max(abs(v-c(-1,.5,1)))<4*.Machine$double.eps,is.null(ns$.fn_faces(S,c(1,-1,Inf),rep(-1,3),rep(1,3))))
    cat("Joint bounded trials, shape charts, labels, exact fixed text, descent and mutation tests passed.\n")
})
