# If the third-order cutoff is coarser than the existing universal cutoff,
# freeze geometry at that width and split only the remaining shape axes.
.c35_cubic <- function(z,eps){
    if(!length(z$queue))return(NULL)
    old <- if(z$geometry$status=="strict").c35_third(z,eps)
    if(identical(z[["engine"]],"adaptive-9037-v1"))
        .c37_fourth(z,eps,old) else old
}
.c35_third <- function(z,eps){
    q <- gmp::as.bigq
    n <- nrow(z$data)
    D <- ncol(z$data)+1L
    a <- if(length(z[["pin"]]))min(q(z[["pin"]])) else q(z$cutoff)
    # Dyadic upward rounding limits the size of the Hessian calculation.
    up <- function(v)q(2L)^(.c34_exponent(v)+1L)
    T <- up(8L*(1L+n/a))
    L <- up(n*(16L+7L*D*(D+2L)*(D+4L)*T^3L+5L*D*(D+2L)*T^2L))
    k <- max(3L,-(.c34_exponent(eps/(16L*L))%/%3L))
    R <- q(2L)^(-k)
    stopifnot(16L*L*R^3L<=eps,8L*R<=1L)
    if(z$chart=="group"){
        rho <- R/(8L*D)
        if(n*D*rho^2L<=(1L-rho)*eps)return(NULL)
    }else if(R^2L/2L<=min(q(1L)/512L,225L*eps/(1024L*n)))return(NULL)
    list(radius35=as.character(R),norm35=as.character(T),lip35=as.character(L))
}

.c35_freeze <- function(z,node,gate){
    s <- z[["cubic35"]]
    if(is.null(s))return(FALSE)
    q <- gmp::as.bigq
    R <- q(s$radius35)
    ix <- seq_along(node$l)[-seq_len(.c34_axes(node$f))]
    a <- q(node$l[ix])
    b <- q(node$h[ix])
    if(z$chart=="group")return(isTRUE(max((b-a)/(b+a))*8L*(ncol(z$data)+1L)<=R))
    isTRUE(sum((b-a)^2L*.c35_metric(z))<=2L*R^2L)
}

.c35_model <- function(z,node,lev,bits){
    q <- gmp::as.bigq
    r <- z$request
    if(r$chart33) {
        Y <- as.character(q(as.vector(t(z$data[z$map$id,,drop=FALSE]))))
    }else Y <- r$design
    native_complete32(c(r,z$cubic35,list(cubic35=TRUE,family=node$f,
        level=as.integer(lev),bits=as.integer(bits),lo=node$l,hi=node$h,Y35=Y)))
}

# At the nominal shape the correction gives (I+E)z-b. Recover the
# exact location and factor by solving [I+E] [A,v] = [I,b].
.c35_witness <- function(z,node,ev){
    q <- gmp::as.bigq
    d <- ncol(z$data)
    h <- .c34_axes(node$f)
    theta <- (q(node$l)+q(node$h))/2L
    start <- if(z$chart=="group")q(ev$origin) else theta[-seq_len(h)]
    step <- q(ev$step)
    A <- L <- matrix("0",d,d)
    v <- character(d)
    for(i in seq_len(d)){
        t <- ((i-1L)*(i+2L))%/%2L
        coef <- step[t+seq_len(i)]
        coef[i] <- 1L+coef[i]
        stopifnot(coef[i]>0L)
        ix <- seq_len(i-1L)
        v[i] <- as.character((step[t+i+1L]-if(i==1L)q(0L) else sum(coef[ix]*q(v[ix])))/coef[i])
        for(j in seq_len(i))A[i,j] <- as.character((q(as.integer(i==j))-
            if(i==1L)q(0L) else sum(coef[ix]*q(A[ix,j])))/coef[i])
        L[i,seq_len(i)] <- as.character(start[d+(i*(i-1L))%/%2L+seq_len(i)])
    }
    u <- start
    for(i in seq_len(d)){
        w <- q(L[i,])
        u[i] <- start[i]+sum(w*q(v))
        for(j in seq_len(i))u[d+(i*(i-1L))%/%2L+j] <- sum(w*q(A[,j]))
    }
    list(family=.families[node$f+1L],source="cubic",
         theta=as.character(c(theta[seq_len(h)],u)))
}

# The fourth-order radius uses posterior moments relative to 1+u.
# Select the coarsest proved radius. Older checkpoints retain their rule.
.c37_fourth <- function(z,eps,old){
    q <- gmp::as.bigq
    n <- nrow(z$data)
    D <- ncol(z$data)+1L
    M <- q(n)*q(2L)^42L
    charge <- M*262144L
    critical <- z$geometry$status=="critical"
    if(critical && q(z$allowance)>eps/8L)return(NULL)
    k <- max(if(critical)14L else 13L,-(.c34_exponent(eps/(4L*charge))%/%4L))
    R <- q(2L)^(-k)
    stopifnot(4L*charge*R^4L<=eps,8192L*R<=1L)
    if(!is.null(old) && R<=q(old$radius35))return(old)
    if(z$chart=="group"){
        rho <- R/(8L*D)
        if(n*D*rho^2L<=(1L-rho)*eps)return(old)
    }else if(R^2L/2L<=min(q(1L)/512L,225L*eps/(1024L*n)))return(old)
    if(critical)M <- eps/(1048576L*R^4L)
    list(radius35=as.character(R),norm35="1",lip35=as.character(M),
         quartic37=TRUE,critical37=critical)
}
