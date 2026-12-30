library(PrabhakaR)
local({
    q <- gmp::as.bigq
    check <- function(X,L,degree) {
        a <- mleSetPN(X)
        P <- a$proof$translate5
        stopifnot(a$attainment=="nonattained",a$escape=="tie",a$mle_set=="empty",
                  a$student_escape=="proved",identical(a$representatives,list()),
                  identical(a$maximizers,list()),identical(P$L,L),
                  length(P$denominator)==degree+1L,all(q(P$denominator)>0L),
                  all(q(P$numerator)>=0L),q(P$at_guard)>0L,verifyMLESetPN(X,a))
        # An independent grid tests equality after multiplying by the
        # uncompressed positive denominator as well as the recorded one.
        z <- q(P$z)
        A <- q(a$guard)
        h <- q(P$center)
        t <- q(0:(degree+(3L+3L*length(z))*L))/7L
        H <- function(x) 1L/(x*(1L+x))
        G <- q(0L)
        mass <- q(P$mass)
        f <- q(vapply(P$groups,function(i) sum(a$sites$counts[i]),integer(1L)))/nrow(X)
        for (j in 0:(L-1L)) {
            x <- t+A+j
            G <- G-1L/x-A*H(x+h)
            for (i in seq_along(z))
                G <- G+f[i]*((x+2L*z[i]-1L)/(x+z[i])^2L+(A+1L)*H(x+z[i]))+
                    q(P$slope[i])*mass[i]*(H(x+h)-H(x+z[i]))
        }
        horner <- function(coef) {
            v <- q(0L)
            for (c0 in rev(coef)) v <- v*t+q(c0)
            v
        }
        stopifnot(all(G*horner(P$denominator)==horner(P$numerator)),G[1L]==q(P$at_guard))
        bad <- a
        bad$proof$translate5$numerator[1L] <- "-1"
        stopifnot(!verifyMLESetPN(X,bad))
        bad <- a
        bad$proof$translate5$mass <- list(NA_character_)
        stopifnot(!verifyMLESetPN(X,bad))
        if (!is.null(P$reference)) {
            stopifnot(mass[2L]>=q(P$reference$upper),mass[2L]<=q(1L)/16L)
            bad <- a
            bad$proof$translate5$reference$weight[1L] <- "0"
            stopifnot(!verifyMLESetPN(X,bad))
        }
        invisible(a)
    }
    triangle <- function(m) rbind(0,diag(2L))[rep(1:3,m),]
    X <- triangle(c(3,4,14))
    check(X,10L,74L)
    check(triangle(c(4,6,19)),15L,95L)
    for (B in c(12,16,32,1024)) {
        Y <- rbind(c(0,0),c(1,0),c(B,0),c(0,1))[rep(1:4,c(5,5,2,2)),]
        check(Y,1L,6L)
    }
    check(rbind(Y,Y[nrow(Y):1L,]) %*% matrix(c(0,4,1/8,1),2L),1L,6L)
    for (a in list(mleSetPN(X,max_prefix=0L),mleSetPN(X,max_work=1L),
                   mleSetPN(X,max_bits=1L),mleSetPN(Y,max_basis=0L))) {
        stopifnot(is.null(a$proof$translate5$numerator),a$attainment=="unresolved",
                  verifyMLESetPN(a$data,a))
    }
    # Failed premise, refuted proposal and malformed limit.
    stopifnot(is.null(mleSetPN(triangle(c(3,3,3)))$proof$translate5),
              is.null(mleSetPN(triangle(c(5,5,7)))$proof$translate5$numerator),
              inherits(try(mleSetPN(X,max_prefix=NA_integer_),silent=TRUE),"try-error"))
})
