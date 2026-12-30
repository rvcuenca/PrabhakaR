library(PrabhakaR)
local({
    q <- gmp::as.bigq
    for (w in list(c(1L,2L,5L),c(2L,3L,10L),c(3L,7L,14L))) {
        X <- rbind(0,diag(2))[rep(1:3,w),]
        fit <- mleSetPN(X)
        P <- fit$proof$block
        A <- q(sum(w))/(2L*min(w))-1L
        stopifnot(length(P$L)==1L,fit$attainment=="nonattained",
                  identical(fit$representatives,list()),verifyMLESetPN(X,fit))
        z <- q(P$z)
        h <- q(P$center)
        f <- q(w)/sum(w)
        u <- q(1L)/(2L*A)
        M <- ((A+1L)*f-q(1L)/2L)/(1L-u)
        r <- (A+z)/(A+h)
        y <- (1L+r)/2L
        y[z<h] <- r[z<h]/y[z<h]
        b <- (1L-u)*(1L/(1L-u/y)+1L/(1L-u/r))/2L
        stopifnot(all(M==q(P$mass)),all(b==q(P$slope)),all(r>u))
        # Re-evaluate the polynomial on a second rational grid.
        x <- q(1:(12L*P$L+1L))/7L
        lhs <- q(0L)
        for (v in rev(P$numerator)) lhs <- lhs*x+q(v)
        total <- q(0L)
        den <- q(1L)
        for (j in seq_len(P$L)) {
            t <- A+x+j-1L
            H <- 1L/((t+h)*(t+h+1L))
            total <- total-1L/t
            den <- den*t/H
            for (i in 1:3) {
                Y <- t+z[i]
                total <- total+f[i]*(Y+z[i]-1L)/Y^2L+
                    ((A+1L)*f[i]-b[i]*M[i])/(Y*(Y+1L))+(b[i]-1L)*M[i]*H
                den <- den*Y^2L*(Y+1L)
            }
        }
        stopifnot(all(q(P$numerator)>=0L),all(lhs==total*den))
        fit$proof$block$L <- 0L
        stopifnot(!verifyMLESetPN(X,fit))
    }
    for (x in list(c(0,1),rep(c(-2^18,0,1),c(6,4,3)))) {
        f <- mleSetPN(x)
        r <- f$representatives[[1L]]
        stopifnot(r$winner==1L,verifyMLESetPN(x,f,details=TRUE)$verified["representatives"])
        if (length(x)==2L) stopifnot(length(r$boxes)==2L,r$boxes[[2L]]$r[2L]=="2")
        else stopifnot(length(r$boxes)==1L,all(r$boxes[[1L]]$r=="7/3"))
        f$representatives[[1L]]$boxes <- NULL
        stopifnot(!verifyMLESetPN(x,f))
    }
})
