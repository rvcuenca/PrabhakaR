# Exact line algebra. Recheck the score equations and envelope transfer
# directly over rationals, independently of the native composition code.
library(PrabhakaR)
line_core <- getFromNamespace(".pms_line", "PrabhakaR")
Q <- gmp::as.bigq
line <- function(x, ...) {
    limits <- list(max_centers=64L, max_moments=305L, max_degree=32L,
                   max_refine=1024L, max_bits=2097152L)
    m <- max(tabulate(match(x, x)))
    line_core(sort(x), Q(m)/(2L*(length(x)-m)), utils::modifyList(limits,list(...)))
}
R <- 2^52
one <- rep(c(-2^80,0,1), c(6,4,3))
two <- rep(c(-R-1,-R,0,R,R+1), c(2,3,4,3,2))
z1 <- line(one)
z2 <- line(two)
stopifnot(z1$exact, z2$exact, z1$strict, z2$strict,
          z1$lower==1L, z2$lower==2L,
          identical(z1$winners[[1]]$polynomial,
                    c("1","-6044629098073145873530886","4835703278458516698824688")),
          identical(z1$proof$algebra$ell,c("4/7","8/7")),
          z1$proof$comparison$admissible==1L, z2$proof$comparison$admissible==4L,
          z2$proof$comparison$equality=="reflection")
offset <- Q(z2$winners[[2]]$mu_interval)-Q(R)
stopifnot(all(offset>Q("3333333/10000000")), all(offset<Q("3333334/10000000")),
          all(offset<Q("1/3")), all(Q(z2$winners[[1]]$mu_interval) < -Q(R)),
          all(Q(z1$winners[[1]]$mu_interval)>Q("3/8")),
          all(Q(z1$winners[[1]]$mu_interval)<Q("2/5")))
# Direct ET test, without the ratio recurrence used by the producer.
transfer <- function(x,z,h,T,J) {
    x <- Q(sort(x))
    n <- length(x)
    m <- max(tabulate(match(as.character(x),as.character(x))))
    a <- Q(m)/(2L*(n-m))
    p <- Q("1/2")
    s <- a+p
    t <- z$proof$transfer
    tr <- z$proof$trial
    gap <- min(x[seq_len(n-h)+h]-x[seq_len(n-h)])
    upper <- ((a+1L)*8L*T/(a*gap^2L*Q("81/100")))^(n-m)/(1L+T/s)^(n-h)
    v <- Q(tr$Omega)
    lower <- v^(-(n-m))/prod(1L+(x-Q(tr$mu))^2L/(2L*a*v))
    stopifnot(t$passed, t$h==h, t$Q==T, t$J==J,
              upper==Q(t$upper), lower==Q(t$trial), upper<lower,
              Q(tr$height)*a^(n-m)==lower)
    total <- 1L/s + p/(s*(s+1L))
    sr <- s
    pr <- p
    for(j in 2:J) {
        sr <- sr*(s+j-1L)
        pr <- pr*(p+j-1L)
        bj <- Q(n-h)/n*sr*(1L-(j*s+Q(j*(j-1L))/2L)/T)
        stopifnot(bj>=pr, j>2L || bj>pr)
        total <- total+bj/(sr*(s+j))
    }
    stopifnot(total>1L/a, total-1L/a==Q(t$excess))
}
transfer(one,z1,7L,1000L,22L)
transfer(two,z2,5L,1000000L,305L)

# Independently clear the score denominators in Q[theta]/P. Ascending
# coefficient vectors have length k and never contain a rounded value.
scores <- function(x,z,k) {
    P <- Q(rev(z$proof$algebra$polynomial))
    stopifnot(length(P)==k+1L, P[k+1L]==1L)
    poly <- function(desc) c(Q(rev(desc)),Q(integer(k-length(desc))))
    mul <- function(u,v) {
        h <- Q(integer(2L*k-1L))
        for(i in seq_len(k)) {
            ix <- seq_len(k)+i-1L
            h[ix] <- h[ix]+u[i]*v
        }
        for(i in seq.int(2L*k-1L,k+1L)) {
            ix <- seq.int(i-k,i)
            h[ix] <- h[ix]-h[i]*P
        }
        h[seq_len(k)]
    }
    a <- Q(z$proof$A)
    m <- max(tabulate(match(x,x)))
    u <- poly(z$winners[[1L]]$mu)
    y2 <- 2L*a*poly(z$winners[[1L]]$Omega)
    prodD <- poly("1")
    loc <- scale <- poly("0")
    for(v in x) {
        dist <- poly(as.character(Q(v)))-u
        D <- mul(dist,dist)+y2
        loc <- mul(D,loc)+mul(dist,prodD)
        scale <- mul(D,scale)+prodD
        prodD <- mul(prodD,D)
    }
    stopifnot(all(loc==0L), all(mul(y2,scale)==m*prodD))
    evalP <- function(t) sum(P*t^(0:k))
    allroots <- z$proof$comparison$roots
    stopifnot(length(allroots)==k)
    prev <- NULL
    survivors <- integer()
    cut <- Q(z$proof$escape)
    for(r in allroots) {
        I <- Q(r$interval)
        if(!is.null(prev)) stopifnot(prev<I[1L])
        prev <- I[2L]
        stopifnot(if(I[1L]==I[2L]) evalP(I[1L])==0L else
            evalP(I[1L])*evalP(I[2L])<0L)
        stopifnot(if(r$valid) all(Q(r$Omega)>0L) else all(Q(r$Omega)<0L))
        if(r$valid) cut <- max(cut,Q(r$height)[1L])
    }
    for(i in seq_len(k)) {
        r <- allroots[[i]]
        if(r$valid && Q(r$height)[2L]>=cut) survivors <- c(survivors,i)
    }
    stopifnot(cut>Q(z$proof$escape),
              identical(survivors,z$proof$comparison$selected),
              length(survivors)==length(z$winners))
}
scores(one,z1,2L)
scores(two,z2,9L)

# A critical-slice success never supplies an unproved full winner.
a <- line(c(-1,0,0,1000:1003))
stopifnot(a$strict, !a$exact, !a$transfer, is.null(a$winners),
          a$proof$trial$mu=="1001", a$proof$trial$Omega=="1",
          Q(a$proof$trial$height)>46567L*Q(a$proof$escape))
a <- line(c(0,0,10,11,12))
stopifnot(a$student$status=="exact", !a$exact,
          identical(a$proof$algebra$polynomial,
                    c("1","-132","6878","-177144","2257840","-11403744")))
a <- line(rep(c(-1001,-1000,0,1000,1001),c(2,2,3,2,2)))
stopifnot(a$student$status=="exact", length(a$student$winners)==2L,
          a$strict, !a$exact, !a$transfer, a$lower==1L)

# A real pole at zero maps to infinity and back. Repeated fixed roots
# must also be discarded. No singular endpoint is a stationary fit.
poles <- rep(c(1,2,1/2,-4,-1/4),c(6,1,1,2,2))
stopifnot(sum(poles)==0, sum(1/poles)==0)
a <- line(poles)
stopifnot(a$proof$algebra$poles==1L, a$proof$algebra$fixed==1L,
          a$proof$algebra$repeated==1L, a$student$status=="empty",
          !a$nonattained, !a$exact, is.null(a$winners))
a <- line(-1:1)
stopifnot(a$proof$algebra$repeated==3L, a$proof$comparison$real==0L,
          a$student$status=="empty", !a$nonattained)
stopifnot(line(c(-9,-1,0,1))$proof$algebra$j>0L,
          line(c(-1,1))$student$status=="unresolved")
# Adjacent isolators may meet at a certified nonroot endpoint.
a <- line(rep(c(-10,-4,16),c(4,5,4)),max_refine=2L)
stopifnot(a$student$status=="empty", !a$nonattained)

# Reflection is a partial lower bound, including under a translated
# orientation reversal. Perturbation destroys the proof.
x <- c(-(10000:10031),10000:10031)
a <- line(x)
stopifnot(a$lower==2L, a$separation=="8000", a$strict, !a$exact,
          a$proof$reflection$b=="4000", a$proof$reflection$raw=="64",
          a$proof$reflection$mu=="20031/2", is.null(a$winners),
          line(3-2*x)$separation=="16000",
          is.null(line(c(x[-1],-10000.5))$separation))
a <- line(-2*two)
stopifnot(a$exact,a$lower==2L,
          all(Q(a$winners[[2L]]$mu_interval)/2L-Q(R)>Q("3333333/10000000")),
          all(Q(a$winners[[2L]]$Omega_interval)/4L>Q("2222222/1000000")),
          all(Q(a$winners[[2L]]$Omega_interval)/4L<Q("2222223/1000000")))

# Independent cutoffs. A complete proof at an earlier stage survives.
for(b in list(list(max_degree=19L),list(max_refine=1L),list(max_degree=0L))) {
    a <- do.call(line,c(list(two),b))
    stopifnot(a$strict,a$transfer,!a$exact,!a$nonattained,
              a$student$status=="unresolved",is.null(a$winners),
              names(b) %in% a$stops)
}
a <- line(two,max_moments=304L)
stopifnot(a$strict, !a$transfer, !a$exact, a$student$status=="exact",
          length(a$student$winners)==2L, "max_moments" %in% a$stops)
a <- line(one,max_centers=0L)
stopifnot(a$student$status=="exact",a$strict,!a$transfer,!a$exact)
for(b in c(0L,1L,5L,10L,128L,512L)) {
    a <- line(two,max_bits=b)
    stopifnot("max_bits" %in% a$stops, !a$exact, !a$nonattained)
}
a <- line(1:65)
stopifnot("line_rows" %in% a$stops,!a$exact,!a$nonattained)

# End-to-end canonicalization, coverage and rejection of altered proofs.
fit <- mleSetPN(two)
stopifnot(fit$mle_set=="exact", fit$escape=="strict", fit$multiplicity$exact==2L,
          length(fit$coverage)==5L, verifyMLESetPN(two,fit),
          identical(fit$maximizers,mleSetPN(rep(rev(two),3L))$maximizers))
attacks <- list(
    function(z) { z$maximizers <- z$maximizers[-1L]; z },
    function(z) { z$maximizers[[1L]]$interval[1L] <- "0"; z },
    function(z) { z$maximizers[[1L]]$Omega[1L] <- "1"; z },
    function(z) { z$proof$line$proof$algebra$polynomial[2L] <- "1"; z },
    function(z) { z$proof$line$proof$transfer$J <- 304L; z },
    function(z) { z$proof$line$proof$comparison$admissible <- 3L; z },
    function(z) { z$multiplicity$exact <- 1L; z },
    function(z) { z$control$max_degree <- 65L; z }
)
for(change in attacks) stopifnot(!verifyMLESetPN(two,change(fit)))
stopifnot(!verifyMLESetPN(rev(two),fit))
