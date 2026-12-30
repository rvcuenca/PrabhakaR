# Enclose every isolated slice winner. Raw Student scatter is shape
# times mean-one scatter. Subtractions begin with exact rationals.
.pms_finite5 <- function(S,A,V,winners,ctl) {
    q <- gmp::as.bigq
    p <- q("1/2")
    if (!length(winners) || A<=0L || A>=p || V<=0L) return(NULL)
    k <- length(winners)
    x <- q(S$x[,1L])
    m <- S$primitive
    n <- sum(m)
    if (k>ctl$max_centers || ctl$max_refine<1L ||
        (k+4)*length(m)>ctl$max_work) return(list(stop="finite5_work"))
    boxes <- lapply(winners,function(z) {
        if (!identical(z$family,"Student") || !identical(z$A,as.character(A)) ||
            length(z$mu_interval)!=2L || length(z$Omega_interval)!=2L) return(NULL)
        y <- q(z$mu_interval)
        v <- A*q(z$Omega_interval)
        if (y[1L]>y[2L] || v[1L]<=0L || v[1L]>v[2L]) return(NULL)
        c(y,v)
    })
    if (any(lengths(boxes)!=4L)) return(list(stop="finite5_box"))
    width <- .pna_bits(c(x,A,V,do.call(c,boxes)))
    if (64*(width+32)>ctl$max_bits) return(list(stop="finite5_bits"))
    old <- options(flint.prec=192L)
    on.exit(options(old))
    b <- function(x) flint::arb(flint::fmpq(as.character(x)))
    lg <- flint::arb_hypgeom_lgamma
    D <- q(2L)^96L
    down <- function(y) {
        if (!isTRUE(is.finite(y))) return(NULL)
        v <- flint::fmpq(flint::Mid(y))-flint::fmpq(flint::Rad(y))
        q(floor(q(as.character(v))*D))/D
    }
    score <- function(a,v,r) {
        s <- b(a+p)
        lg(s)-lg(b(a))-log(b(v))/2L-s*sum(b(m)*log(b(1L+r)))/n
    }
    upper <- lapply(boxes,function(u) {
        left <- x-u[2L]
        right <- u[1L]-x
        dist <- (abs(left)+left+abs(right)+right)/2L
        val <- down(-score(A,u[3L],dist^2L/(2L*u[4L])))
        if (!is.null(val)) -val
    })
    if (any(lengths(upper)!=1L)) return(list(stop="finite5_range"))
    cap <- max(do.call(c,upper))
    h <- (max(x)-min(x))/16L
    U <- boxes[[1L]]
    for (i in 1:4) {
        if (i==1L) {
            spec <- list()
            low <- down(-(1L+log(b(V)))/2L)
        } else {
            shape <- if (i==2L) A+q("1/65536") else p
            mu <- switch(i-1L,(U[1L]+U[2L])/2L,min(x)+h,max(x)-h)
            v <- if (i==2L) (U[3L]+U[4L])/2L else h*h
            spec <- list(shape=as.character(shape),mu=as.character(mu),raw=as.character(v))
            low <- down(score(shape,v,(x-mu)^2L/(2L*v)))
        }
        if (!is.null(low) && low>cap)
            return(list(method=c("Gaussian","increment","Cauchy","Cauchy")[i],
                trial=spec,upper=as.character(do.call(c,upper)),lower=as.character(low),
                margin=as.character(low-cap),precision=192L))
    }
    list(stop="finite5_no_witness")
}
