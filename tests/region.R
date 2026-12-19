library(PrabhakaR)
local({
    old <- options(warn=2L,flint.prec=239L)
    on.exit(options(old))
    set.seed(13141)
    state <- .Random.seed
    model <- function(f,shape=NULL)
        pn_model(list(mu=0,Omega=1,family=f,shape=shape))
    stopifnot(regionPN(6,1,2,.5)$classification=="interior",
              regionPN(6,1,3,.5)$classification=="exterior",
              regionPN(6,1,3,1)$boundary=="student",
              regionPN(6,1,1.5,3/8)$boundary=="beta",
              regionPN(6,1,21/8,25/32)$boundary=="linked",
              regionPN(6,1,3+2^-49,1)$classification=="unresolved",
              regionPN(Inf,1,0,NA_real_)$boundary=="gaussian",
              regionPN(model=model("gaussian"),eta=.5)$boundary=="gaussian")
    for (fam in c("ordinary","linked","beta","student")) {
        shape <- switch(fam,ordinary=c(a=3,alpha=.5,delta=1),linked=c(a=3,k=4),
                        beta=c(a=3,delta=1),student=c(a=3))
        m <- model(fam,shape)
        s <- summary(m,eta=1)$statistical
        z <- regionPN(model=m,eta=1)
        t <- regionPN(s$nu,1,s$kappa_eta,s$D_eta,display=TRUE)
        stopifnot(identical(attr(z,"model"),m),s$status=="complete",
                  abs(z$kappa_eta-s$kappa_eta)<1e-13,
                  abs(z$D_eta-s$D_eta)<1e-13)
        if (fam=="ordinary") {
            stopifnot(z$classification=="interior",t$classification=="interior",
                      z$profiles["beta"]<s$kappa_eta,z$profiles["linked"]>s$kappa_eta,
                      all(z$margins>0))
        } else {
            stopifnot(z$classification=="boundary",z$boundary==fam)
            if (fam!="student") stopifnot(z$margins[fam]==0,t$classification=="unresolved")
        }
    }
    narrow <- regionPN(6,1,.75,1e-79)
    stopifnot(narrow$classification=="interior",abs(narrow$profiles["beta"]/6e-79-1)<1e-12,
              regionPN(6,1e-12,8e-25,.37)$classification=="interior",
              identical(getOption("flint.prec"),239L),identical(state,.Random.seed))
    for (bad in list(list(4,1,2,.5),list(6,1,-1,.5),list(6,1,2,0),
                     list(Inf,1,0,1),list(6,1,2,.5,typo=1))) {
        failure <- tryCatch(do.call(regionPN,bad),error=identity)
        stopifnot(inherits(failure,"PN_error"))
    }
    cat("Both profiles, active boundaries, inverse limits and small coordinates passed.\n")
})
# A rounded nu can land on the moment threshold. Even when the displayed
# endpoints coalesce, the reported slope bound must round outward.
local({
    Q <- flint::fmpq
    a <- Q("200000000000000006/100000000000000000")
    k <- Q(10L)
    m <- pn_model(list(mu=0,Omega=1,family="linked",
                       shape=c(a="2.00000000000000006",k="10")))
    z <- regionPN(model=m,eta=1)
    upper <- Q(z$conditioning$log_slope_bound)
    derivative <- 2L*(k-a)/(a*(a-1L)*(k-2L))
    stopifnot(z$nu==4, isTRUE(Q(z$nu_exact)==2L*a),z$boundary=="linked",
              isTRUE(upper>=1L/(a-1L)),isTRUE(upper>=derivative))
    cat("Exact moment threshold and outward slope bound passed.\n")
})
