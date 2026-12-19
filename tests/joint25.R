library(PrabhakaR)
searchPN <- utils::getFromNamespace("searchPN", "PrabhakaR")
local({
    old <- options(warn=2L,warnPartialMatchDollar=TRUE)
    on.exit(options(old))
    ns <- asNamespace("PrabhakaR")
    Q <- gmp::as.bigq
    # A real beta example where a full geometry fallback used to preempt
    # the half joint move. Recompute the start, without importing its trace.
    x <- matrix(c(.518279865803565,2.26108488395639,-.623352701995787,
                  -.390124180744492,.263377734452853,-1.13149421121372,
                  -1.01404927211701,-.341686256203895,-.0469626091188322,
                  .447764725891081,-.0368328471325106,-.14719944363655),ncol=1L)
    m <- list(mu=-.097081026377691,Omega=.432087031187327,
              family="beta",shape=c(a=1.25,delta=1))
    box <- list(a=c(.5,3),delta=c(.5,3))
    opt <- list(calls=16L,steps=6L,target=1e-8,joint=TRUE,backtrack=TRUE)
    run <- function(finish) searchPN(x,m,scope="bounded",bounds=box,
        auto=0L,max_iter=4L,polish=1L,finish=finish)
    v <- run(opt)
    f <- v$finish
    actions <- function(z) vapply(z$receipts,"[[","","action")
    stopifnot(f$reason=="target",Q(f$optimality$residual_upper)<=Q(f$target),
              f$spent==length(f$receipts),f$spent<=16L,f$steps<=6L,
              !f$global_optimality_certified,identical(f$model,attr(f$evaluation,"model")))
    k <- which(vapply(f$receipts,function(r) identical(r$fraction,.5),TRUE))
    stopifnot(length(k)==1L,all(actions(f)[c(k-1L,k)]=="bounded_joint"),
              identical(f$receipts[[k-1L]]$fraction,1),
              k %in% vapply(f$accepted,"[[",1L,"call"),
              actions(f)[k+1L]=="assess")
    for (a in f$accepted)
        stopifnot(Q(a$upper)<Q(a$previous_lower),
                  identical(f$receipts[[a$call]]$interval[2L],a$upper))
    independent <- nllPN(x[nrow(x):1L,,drop=FALSE],f$model,precision="mpfr",
                         accelerated=FALSE,tol="1e-30",diagnostics=TRUE)
    stopifnot(independent$status=="certified",
              ns$.sp_q(independent$value)-ns$.sp_q(independent$abs_error)<=Q(f$bounds$upper),
              ns$.sp_q(independent$value)+ns$.sp_q(independent$abs_error)>=Q(f$bounds$lower))
    # A short budget retains the full fallback order.
    opt$calls <- 8L
    short <- run(opt)$finish
    stopifnot(short$spent<=8L,identical(actions(short)[c(k-1L,k)],
              c("bounded_joint","regularized_newton")),actions(short)[k+1L]=="shape")
    default <- opt
    default$backtrack <- NULL
    off <- opt
    off$backtrack <- FALSE
    stopifnot(identical(run(default)$finish,run(off)$finish))
    for (bad in c(lapply(list(NA,0,1,"TRUE",NULL,matrix(TRUE),c(TRUE,FALSE),
                              structure(TRUE,class="flag")),
                         function(b) list(calls=2L,joint=TRUE,backtrack=b)),
                  list(list(calls=2L,backtrack=TRUE),
                       list(calls=2L,joint=TRUE,backtrack=FALSE,backtrack=TRUE),
                       list(calls=2L,joint=TRUE,back=TRUE)))) {
        err <- tryCatch(run(bad),PN_error=identity)
        stopifnot(inherits(err,"PN_error"),err$status=="INVALID_INPUT")
    }
    # Force all trial prices to fail in a private copy. Check that the
    # entire sequence terminates at 1/64 and leaves the incumbent intact.
    ctx <- ns$.fitpn_setup(x,m,"bounded",box,4L,10000L,1e-8,"1e-10",multi=TRUE)
    e <- new.env(parent=ns)
    e$.fn_finish <- ns$.fn_finish
    environment(e$.fn_finish) <- e
    e$.fitpn_measure <- function(batch,point)
        ns$.bad("injected refusal","RESOURCE_EXHAUSTED")
    opt$calls <- 32L
    refused <- e$.fn_finish(ctx,v,opt)
    j <- actions(refused)=="bounded_joint"
    stopifnot(refused$reason=="no_verified_step",refused$steps==0L,
              identical(refused$model,v$model),
              refused$spent==length(refused$receipts),refused$spent<=32L,
              identical(vapply(refused$receipts[j],"[[",0,"fraction"),2^-(0:6)),
              sum(actions(refused)=="regularized_newton")==7L,
              sum(actions(refused)=="shape")==7L,
              all(!vapply(refused$receipts[j],"[[",TRUE,"ok")))
    cat("Bounded joint backtracking, budget guard, reassessment and refusal checks passed.\n")
})
