# A common scale on the weights is immaterial. Use exact Newton directions
# in log weights, a bounded rational step, and rounded positive integers.
# No optimality assumption on these proposals enters the certificate.
.pms_balance5 <- function(Z,f,b,steps) {
    q <- flint::fmpq
    k <- nrow(Z)
    if (k==ncol(Z)+1L) {
        # One relation. The missing leverage of each site is proportional
        # to the square of its relation coefficient divided by f_i*w_i.
        h <- c(flint::solve(t(Z[-k,,drop=FALSE]),-Z[k,])[,1L],q(1L))
        w <- h*h/((1L-b*f)*f)
        return(list(w=w,steps=0L))
    }
    w <- q(rep.int(1L,k))
    scale <- q(2^50)
    for (i in seq_len(steps)) {
        u <- w*f
        H <- crossprod(Z,Z*u)
        P <- Z %*% flint::solve(H) %*% t(Z)
        e <- u*flint::diag(P)
        g <- b*f-e
        if (max(abs(g))*q(2^40)<1L) break
        J <- flint::diag(e+1L/scale)-t(t(P*P*u)*u)
        v <- flint::solve(J,g)[,1L]
        v <- 2L*v/max(q(2L),max(abs(v)))
        w <- w*((4L+v)/(4L-v))^2L
        w <- round(scale*w/min(w))
    }
    list(w=w,steps=i)
}

# Endpoints on a fixed outward-rounded dyadic grid. Avoid the formatting
# of floating-point numbers and never use a midpoint as a bound.
.pms_interval5p <- function(x) {
    I <- pcm_interval(x)
    unit <- flint::fmpq(2^80)
    c(floor(I$lo*unit),ceiling(I$hi*unit))/unit
}

.pms_point5 <- function(S,M,A,ctl) {
    x <- S$x
    freq <- S$primitive
    d <- ncol(x)
    m <- max(freq)
    N <- sum(freq)-m
    heavy <- which(freq==m)
    k <- nrow(x)-1L
    none <- function(why) list(strict=FALSE,exclude_gaussian=FALSE,stop=why)
    if (d<2L || k<=d || 2L*A*N!=d*m) return(NULL)
    if (length(heavy)>ctl$max_centers || N*length(heavy)>ctl$max_windows ||
        N+m>ctl$max_basis) return(none("point5_centers"))
    cost <- length(heavy)*as.double(k)^3
    steps <- min(32L,ctl$max_refine,floor(ctl$max_work/cost)-1)
    if (steps<1L || k>32L) return(none("point5_work"))
    q <- flint::fmpq
    ball <- flint::arb
    txt <- function(y) unname(gsub(" ","",as.character(y),fixed=TRUE))
    g <- gmp::as.bigq(x)
    den <- gmp::denominator(g)
    width <- max(gmp::sizeinbase(gmp::numerator(g),b=2L))+
             max(gmp::sizeinbase(den,b=2L))
    bits <- 16*(k+1)*(d+1)*(2*width+8*steps+128)
    if (bits>ctl$max_bits) return(none("point5_bits"))
    old <- options(flint.prec=192L)
    on.exit(options(old))
    # The entries of x are binary rationals. The largest denominator
    # already clears all differences, even for very different scales.
    Q <- q(as.character(max(den)))
    b <- q(d)/N
    one <- function(j) {
        f <- freq[-j]
        V <- t(t(q(x))-q(x[j,]))
        Z <- V[-j,,drop=FALSE]
        B <- .pms_balance5(Z,f,b,as.integer(steps))
        w <- B$w
        H <- crossprod(Z,Z*(f*w))
        h <- flint::det(H)
        D <- flint::solve(H)/b
        rad <- function(W) flint::rowSums((W %*% D)*W)
        r <- rad(Z)
        ell <- w*r*b
        .pms_assert(all(w>0L) && h>0L && all(r>0L) && sum(f*ell)==d)
        delta <- sum(f*abs(ell-b))/2L
        E <- log(ball(h))-sum(ball(f*ell)*log(ball(w)))
        E <- (E-ball(2L*d*N*delta)*log(ball(Q)))/ball(1L+N*delta)
        upper <- d*log(ball(2L/b))-E
        ld <- -log(ball(h))-d*log(ball(b))
        lower <- d*log(ball(2L))+ld-sum(ball(b*f)*log(ball(r)))
        u <- min(r)/1024L
        shift <- u/m*(t(Z) %*% (f/r))[,1L]
        rr <- rad(t(t(V)-shift))
        .pms_assert(all(rr>=0L))
        trial <- d*log(ball(2L/u))+ld-sum(ball(b*freq)*log(ball(1L+rr/u)))
        U <- .pms_interval5p(upper)[2L]
        L <- .pms_interval5p(lower)[1L]
        .pms_assert(U>=L)
        list(site=j,weight=txt(w),steps=B$steps,imbalance=txt(delta),
             escape=txt(c(L,U)),student=txt(.pms_interval5p(trial)[1L]))
    }
    centers <- lapply(heavy,one)
    extract <- function(k,i) q(vapply(centers,function(a) a[[k]][i],character(1L)))
    lo <- max(extract("escape",1L))
    hi <- max(extract("escape",2L))
    student <- max(extract("student",1L))
    lg <- flint::arb_hypgeom_lgamma
    a <- q(as.character(A))
    gauss <- .pms_interval5p(-log(ball(q(as.character(M$det))))-d-
                    2L*(lg(ball(a+q(d)/2L))-lg(ball(a))))
    list(strict=as.logical(max(gauss[1L],student)>hi),
         exclude_gaussian=as.logical(gauss[2L]<lo),stop=character(),
         precision=192L,grid=80L,centers=centers,denominator=txt(Q),
         escape=txt(c(lo,hi)),gaussian=txt(gauss),student=txt(student),
         margins=txt(c(gauss[1L]-hi,student-hi,lo-gauss[2L])))
}
