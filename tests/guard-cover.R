library(PrabhakaR)
local({
    # Affine Vandermonde bases. All entries are exact integers.
    for (d in 2:8) {
        X <- outer(1:33,seq_len(d),"^")
        run <- function(x) criticalGuardPN(x,max_work=0L,max_flats=0L)
        a <- run(X)
        stopifnot(a$guard==as.character(gmp::as.bigq(d)/64L),
                  a$reason=="point_cover",a$examined==0L)
        X[,1L] <- X[,1L]*67108859
        stopifnot(run(X)$reason=="point_cover")
        X[,2L] <- X[,2L]*67108837
        b <- run(X)
        stopifnot(b$reason!="point_cover",gmp::as.bigq(b$lower)<=gmp::as.bigq(a$guard),
                  gmp::as.bigq(b$upper)>=gmp::as.bigq(a$guard))
    }
    # Distinct sites alone give the wrong guard after reweighting.
    U <- outer(1:17,1:3,"^")
    X <- U[c(rep(1,30),rep(2,30),3:17),]
    a <- run(X)
    b <- criticalGuardPN(X)
    stopifnot(a$reason!="point_cover",b$witness$dimension==1L,b$guard=="7/2")
    # A single frequent critical site, certified without enumeration.
    X <- rbind(matrix(0,800,8),outer(1:200,1:8,function(x,k) x^k %% 1009))
    a <- attainmentPN(X,max_flats=0L,max_work=0L)
    stopifnot(a$guard=="16",a$geometry$reason=="point_cover",
              a$status=="nonattained",verifyAttainmentPN(X,a))
    # A long line hidden across the cyclic join. It violates the
    # point guard. The partial result must retain this possibility.
    X <- outer(1:18,1:3,"^")
    X[c(1:4,15:18),2:3] <- 0
    a <- run(X)
    b <- criticalGuardPN(X)
    stopifnot(a$reason!="point_cover",gmp::as.bigq(a$upper)>=gmp::as.bigq(3L)/10L,
              b$guard=="3/10",b$witness$dimension==1L,b$witness$count==8L)
    cat("Cyclic point bounds and modular fallback passed.\n")
})
