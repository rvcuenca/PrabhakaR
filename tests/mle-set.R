library(PrabhakaR)
local({
    q <- gmp::as.bigq
    err <- function(expr) inherits(try(force(expr),silent=TRUE),"try-error")
    proof <- function(x,...) {
        a <- mleSetPN(x,...)
        stopifnot(verifyMLESetPN(x,a),identical(a$proof$legacy,
            attainmentPN(x,max_flats=a$control$max_flats,max_work=a$control$max_work,
                          max_windows=a$control$max_windows)))
        a
    }
    x <- c(0,0,0,1,1)
    a <- proof(x)
    w <- a$maximizers[[1L]]
    stopifnot(a$guard=="3/4",a$escape=="strict",a$mle_set=="exact",a$ties_complete,
        w$family=="Gaussian",w$mu=="2/5",w$Omega=="6/25",all(w$moments=="1"),
        a$value$det=="6/25",a$outer$Omega_upper=="2/5",
        a$multiplicity$exact==1L,length(a$coverage)==5L)
    stopifnot(err(mleSetPN(Inf)),err(mleSetPN(c(NA_real_,1))),err(mleSetPN(1:1001)),
        err(mleSetPN(matrix(1,9,9))),err(mleSetPN(x,max_work=-1L)),
        err(mleSetPN(x,max_degree=65)),err(mleSetPN(x,max_moments=.1)),
        err(mleSetPN(x,max_m=4)),err(mleSetPN(x,1L)),err(verifyMLESetPN(x,a,details=NA)))
    stopifnot(!verifyMLESetPN(rev(x),a),!verifyMLESetPN(c(-0,x[-1L]),a),
        !verifyMLESetPN(matrix(x,dimnames=list(letters[1:5],"v")),a))
    X <- cbind(A=c(0,1,0,129/128),B=c(0,0,1,1))
    for (idx in list(1:4,rep(1:4,2),rep(1:4,each=2),rep(4:1,3))) {
        y <- X[idx,]
        b <- proof(y)
        stopifnot(b$guard=="1/3",b$value$n==nrow(y),b$mle_set=="exact",
                  b$maximizers[[1L]]$family=="Gaussian",
                  b$sites$replication==length(idx)/4)
        z <- proof(cbind(3+y[,1]+y[,2],5-2*y[,2]))
        u <- b$maximizers[[1L]]
        v <- z$maximizers[[1L]]
        M <- q(u$mu)
        W <- q(u$Omega)
        stopifnot(q(v$mu[1L])==3L+sum(M),q(v$mu[2L])==5L-2L*M[2L],
            q(v$Omega[1L])==sum(W)+W[2L],q(v$Omega[2L])== -2L*(W[2L]+W[3L]),
            q(v$Omega[3L])==4L*W[3L],q(z$value$det)==4L*q(b$value$det))
    }
    u <- proof(cbind(A=1:8,B=2*(1:8)))
    v <- proof(c(1,1,1,2))
    stopifnot(u$attainment=="unbounded",is.na(u$guard),u$escape=="inapplicable",
        v$attainment=="nonattained",v$escape=="tie",v$student_escape=="proved",
        u$mle_set=="empty",v$mle_set=="empty",length(v$maximizers)==0L,
        !is.null(v$outer),is.null(u$outer),is.null(v$outer$accuracy))
    D <- rbind(c(0,0),c(0,0),cbind(10+0:7,(0:7)^2))
    for (i in list(1:10,c(1,3:6,2,7:10))) {
        b <- proof(D[i,])
        stopifnot(b$guard=="1/4",b$points_only,b$escape=="strict")
    }
    D <- rbind(rep(0,5),diag(5))[rep(1:6,c(8,8,1,1,1,1)),]
    for (k in 0:3) {
        y <- D[c(16L+seq_len(k),1:16,(17L+k):20L),]
        a <- proof(y)
        stopifnot(a$attainment=="nonattained",a$guard=="15/2",a$ties_complete,
            1L %in% a$dimensions,length(a$flats)==15L)
    }
    for (m in c(4L,5L,10L,15L,100L)) {
        a <- proof(rbind(matrix(c(0,1),m,2,byrow=TRUE),cbind(seq_len(2*m),0)))
        stopifnot(a$guard=="1/2",a$attainment=="attained",a$escape=="strict",
            a$ties_complete,length(a$flats)==2L)
    }
    a <- proof(rbind(c(0,1),c(0,1),cbind(c(1,17/16,-1,-17/16),0)))
    stopifnot(a$proof$legacy$reason=="split_flats",a$mle_set=="exact",
              identical(a$maximizers[[1L]]$Omega,c("545/768","0","2/9")))
    r <- 2^52
    X <- rep(c(-r-1,-r,0,r,r+1),c(2,3,4,3,2))
    a <- proof(X)
    stopifnot(a$guard=="1/5",a$mle_set=="exact",a$multiplicity$exact==2L,
        a$escape=="strict",length(a$maximizers)==2L,a$proof$line$transfer,
        length(a$coverage)==5L)
    for (i in 1:2) {
        u <- a$maximizers[[i]]
        e <- q(u$mu_interval)*(2L*i-3L)-q(r)
        stopifnot(u$family=="Student",u$moments[1L]=="6",
            all(e>=q("3333333/10000000")),all(e<=q("3333334/10000000")))
    }
    for (j in 1:12) {
        b <- a
        switch(j,b$maximizers[[2L]] <- NULL,b$maximizers[[1L]]$polynomial[1L] <- "3",
            b$maximizers[[1L]]$interval <- c("0","1"),b$domain$shape <- "free",
            b$proof$line$transfer <- FALSE,b$control$max_degree <- 65L,
            b$guard <- "0",b$multiplicity$exact <- 1L,b$schema <- 4L,
            b$coverage <- "Student",b$maximizers[[2L]] <- b$maximizers[[1L]],
            b$proof$line$proof$comparison$selected <- 2L)
        stopifnot(!verifyMLESetPN(X,b))
    }
    b <- proof(X,max_degree=0L)
    stopifnot(b$mle_set=="unresolved",b$escape=="strict",is.null(b$maximizers),
        is.na(verifyMLESetPN(X,b,details=TRUE)$verified["mle_set"]))
    b$mle_set <- "empty"
    b$maximizers <- list()
    stopifnot(!verifyMLESetPN(X,b))
    b <- proof(X,max_moments=0L)
    stopifnot(b$mle_set=="unresolved",b$student$status=="exact")
    b <- proof(rep(c(-2^80,0,1),c(6,4,3)))
    stopifnot(b$mle_set=="exact",b$multiplicity$exact==1L,
        b$maximizers[[1L]]$family=="Student",b$guard=="3/7")
    b <- proof(c(-10031:-10000,10000:10031))
    stopifnot(b$multiplicity$lower>=2L,b$multiplicity$separation=="8000",
        b$mle_set=="unresolved",is.na(b$multiplicity$exact),b$escape=="strict")
    b <- proof(c(-1,0,0,1000:1003))
    stopifnot(b$attainment=="attained",b$escape=="strict",
        q(b$proof$line$proof$trial$height)>46567L*q(b$proof$line$proof$escape))
})

# The original upper bound and the compressed witness together prove
# the exact guard before either enumeration proves tie completeness.
mixed <- rbind(c(0,0),c(0,0),c(1,0),c(5,1),c(2,0),c(3,0),c(4,0),c(6,2))
z <- mleSetPN(mixed,max_work=14L)
stopifnot(z$guard=="1", !z$ties_complete, identical(z$flats,list(1:5)),
          z$dimensions==1L, verifyMLESetPN(mixed,z))

# Changing even an unused limit is not an edit to the evidence.
a <- mleSetPN(0:3)
a$control$max_basis <- 0L
stopifnot(!verifyMLESetPN(0:3,a))
x <- rep(c(-10000,0,1,2),c(4,2,2,1))
a <- mleSetPN(x,max_bits=2000L,max_refine=128L)
stopifnot(a$student$status=="exact",verifyMLESetPN(x,a))
x <- rep(c(-2^35,0,1),c(6,4,3))
for (j in c(80L,100L,128L,1024L)) {
    a <- mleSetPN(x,max_bits=1950L,max_refine=j)
    stopifnot(a$mle_set=="exact",verifyMLESetPN(x,a))
}
