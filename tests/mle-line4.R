library(PrabhakaR)
local({
    q <- gmp::as.bigq
    # Verify the two positive-coefficient tests in the modal lemma.
    b <- q("3/8")
    coeff <- function(j) (2L*b)^j-2L*j*b^j+2L*b*b*as.integer(j==2L)
    a <- do.call(c,lapply(2:10,function(j)
        (1L-coeff(j)-j*coeff(j-1L))/q(round(factorial(j)))))
    D <- q("974098582732800")
    lower <- upper <- q(rep(0L,9L))
    for (k in 0:8) {
        i <- k:8
        upper[k+1L] <- D*sum(a[i+1L]*q(round(choose(i,k)))*q(6L)^(i-k))
        i <- 0:(8-k)
        lower[k+1L] <- D*sum(a[i+1L]*q(round(choose(8L-i,k)))*q(6L)^i)
    }
    stopifnot(min(upper)==59146117L,min(lower)==q("350066678169600"))
    # Lower bound, upper bound and monotonicity of the omitted tail.
    stopifnot((q("3/4")+11L)*q("3/4")^10L<1L)
    a <- rep(c(0,5,6),c(5,2,3))
    for (x in list(a,rep(rev(a),3L),2^52+a,6-2*a)) {
        z <- mleSetPN(x)
        stopifnot(z$mle_set=="exact",z$multiplicity$exact==1L,
                  z$maximizers[[1L]]$family=="Gaussian",
                  z$proof$line4$half$least==2L,
                  z$proof$line4$half$D0=="4993273615984/4449462890625",
                  z$escape=="strict",verifyMLESetPN(x,z))
        z$proof$line4$half$least <- 1L
        stopifnot(!verifyMLESetPN(x,z))
    }
    # Independent evaluation at the represented mean-one geometry,
    # including a separate outward enclosure of the escape NLL.
    check <- function(x,f) {
        z <- mleSetPN(x)
        P <- z$proof$line4
        w <- P$witness
        stopifnot(verifyMLESetPN(x,z),z$attainment=="attained",z$escape=="strict",
                  length(P$trial)==4L,identical(w$family,f))
        n <- length(x)
        tab <- table(x)
        N <- n-max(tab)
        a <- q(max(tab))/(2L*N)
        h <- q(w$z)
        M <- if (f=="beta") a/(a+h) else a+h
        shape <- switch(f,linked=list(a=as.character(a),k=as.character(a/h)),
                    Student=list(a=as.character(a+h)),
                    beta=list(a=as.character(a),delta=as.character(h)))
        spec <- list(mu=as.numeric(q(w$mu)),Omega=as.numeric(q(w$raw)/M),
                     family=tolower(f),shape=shape)
        fit <- nllPN(x,spec,diagnostics=TRUE,precision="double",tol="1e-10")
        stopifnot(fit$status=="certified",is.finite(fit$value),fit$abs_error>=0)
        old <- options(flint.prec=192L)
        on.exit(options(old))
        b <- function(v) flint::arb(flint::fmpq(as.character(v)))
        lg <- flint::arb_hypgeom_lgamma
        for (c in as.numeric(names(tab)[tab==max(tab)])) {
            gap <- n*(log(2L*flint::arb_const_pi())/2L-lg(b(a)+b("1/2"))+
                     lg(b(a))-sum(log(2L/b(q(x[x!=c])-q(c))^2L))/(2L*N))-
                     flint::arb(fit$value)-flint::arb(fit$abs_error)
            stopifnot(isTRUE(is.finite(gap)),isTRUE(flint::fmpq(flint::Mid(gap))>
                        flint::fmpq(flint::Rad(gap))))
        }
        for (t in list(NULL,integer(),NA_integer_,rep(0L,4L),
                 P$trial+c(0L,1L,0L,0L),structure(P$trial,class="bad"))) {
            bad <- z
            bad$proof$line4$trial <- t
            stopifnot(!verifyMLESetPN(x,bad))
        }
    }
    check(c(0,1,9),"linked")
    check(rep(c(-1,0,1,9),c(1,2,3,3)),"Student")
    check(rep(c(0,1,9),c(3,2,1)),"beta")
    x <- c(0,1,9)
    for (v in list(list(max_refine=0L),list(max_windows=0L),
                   list(max_centers=1L),list(max_bits=0L))) {
        z <- do.call(mleSetPN,c(list(x),v))
        stopifnot(verifyMLESetPN(x,z),is.null(z$proof$line4$witness),
                  z$attainment=="unresolved")
    }
})
