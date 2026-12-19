# Embedded rule E, based on PNrecover 0.2.0.9002.
# One projected-score step for the canonical mean-one PN law.
# Numerical research code, base R plus stats. No interval or efficiency claim.

.ps_gam <- function(z) {
    # Complex log Gamma (principal continuation on Re z > 0) and digamma.
    # Shift to real part >= 16, then differentiate the same Stirling series.
    if (any(Re(z)<=0)) stop("Gamma argument outside the right half-plane.")
    z <- as.complex(z)
    w <- z+16
    x <- 1/w
    co <- c(1/12,-1/360,1/1260,-1/1680,1/1188,-691/360360,1/156)
    g <- h <- 0
    for(i in 7:1) {
        g <- co[i] + x^2*g
        h <- (2*i-1)*co[i] + x^2*h
    }
    sh <- outer(z,0:15,"+")
    list(l=(w-.5)*log(w)-w+log(2*pi)/2+x*g-rowSums(log(sh)),
         psi=log(w)-.5*x-x^2*h-rowSums(1/sh))
}

.ps_chart <- function(f,v) {
    keys <- switch(f,gaussian=character(),student="a",linked=c("a","c"),
                   beta=c("a","delta"),ordinary=c("a","b","alpha"),
                   stop("Invalid PN family."))
    if(!length(keys) && !length(v)) return(list(a=Inf,z=numeric(),xi=numeric(),lm=0))
    if(!is.numeric(v) || is.object(v) || !is.null(dim(v)) || length(v)!=length(keys) ||
       anyDuplicated(names(v)) || !setequal(names(v),keys) || any(!is.finite(v)|v<=0))
        stop("Expected finite positive named active coordinates.")
    v <- v[keys]
    a <- v[["a"]]
    alpha <- b <- cc <- 0
    if(f=="ordinary") {
        alpha <- v[["alpha"]]
        b <- v[["b"]]
        if(alpha>=1 || alpha*a>=b) stop("Invalid ordinary shape.")
    }
    if(f=="beta") {
        alpha <- 1
        b <- a+v[["delta"]]
    }
    if(f=="linked") cc <- v[["c"]]
    r <- if(b>0) a*alpha/b else a*cc
    if(!is.finite(r) || r>=1 || (f!="student" && r<=0))
        stop("Unrepresentable interior shape.")
    z <- c(log(a),if(r>0) stats::qlogis(r),if(f=="ordinary") stats::qlogis(alpha))
    k <- length(z)
    la <- c(1,0,0)[seq_len(k)]
    dc <- cc*c(-1,1-r,0)[seq_len(k)]
    db <- b*c(1,r-1,1-alpha)[seq_len(k)]
    dalpha <- alpha*(1-alpha)*c(0,0,1)[seq_len(k)]
    lm <- log(a)+log1p(cc)
    dlm <- la+dc/(1+cc)
    if(f=="beta") {
        lm <- log(a)-log(b)
        dlm <- la-db/b
    }
    if(f=="ordinary") {
        lm <- log(a)+lgamma(b)-lgamma(b+alpha)
        dlm <- la+db*(digamma(b)-digamma(b+alpha))-dalpha*digamma(b+alpha)
    }
    list(xi=v,z=z,a=a,b=b,cc=cc,alpha=alpha,lm=lm,dlm=dlm,da=a*la,db=db,dc=dc,dalpha=dalpha)
}

.ps_decode <- function(f,z) {
    if(f=="gaussian") return(numeric())
    a <- exp(z[1])
    if(f=="student") return(c(a=a))
    r <- stats::plogis(z[2])
    switch(f,linked=c(a=a,c=r/a),beta=c(a=a,delta=a*exp(-z[2])),
           ordinary={al<-stats::plogis(z[3]);c(a=a,b=al*a/r,alpha=al)})
}

.ps_transform <- function(t,p,x,grad=FALSE) {
    # M(t) = E[Q^t] at the normalized scatter, Q ~ Gamma(p,1)/T.
    h <- .ps_gam(p+t)$l-lgamma(p)
    if(!length(x$z)) return(list(m=exp(h),J=matrix(complex(),length(t),0L)))
    A <- .ps_gam(x$a-t)
    h <- h+A$l-lgamma(x$a)+t*x$lm
    if(grad) J <- outer(A$psi-digamma(x$a),x$da)+outer(t,x$dlm)
    if(x$b>0) {
        B <- .ps_gam(x$b-x$alpha*t)
        h <- h+lgamma(x$b)-B$l
        if(grad) J <- J+outer(digamma(x$b)-B$psi,x$db)+outer(t*B$psi,x$dalpha)
    } else if(x$cc>0) {
        h <- h+log(1-x$cc*t)
        if(grad) J <- J-outer(t/(1-x$cc*t),x$dc)
    }
    m <- exp(h)
    list(m=m,J=if(grad) m*J else NULL)
}

.ps_features <- function(freq,p,x,ridge) {
    t <- 1i*freq
    l <- length(t)
    h <- .ps_transform(t,p,x,TRUE)
    realify <- function(u) c(Re(u),Im(u))
    F <- function(u) matrix(.ps_transform(as.vector(u),p,x)$m,l)
    plus <- F(outer(t,t,"+"))
    minus <- F(outer(t,t,"-"))
    cc <- Re(minus+plus)/2
    ss <- Re(minus-plus)/2
    cs <- Im(plus-minus)/2
    B <- rbind(cbind(cc,cs),cbind(t(cs),ss))
    B <- (B+t(B))/2
    m <- realify(h$m)
    C <- B-tcrossprod(m)
    A <- rbind(c(1,m),cbind(m,B))
    J <- cbind(t*h$m,h$J)
    D <- rbind(Re(J),Im(J))
    # Exact auxiliary sensitivities H_mu=E[H sqrt(2Q) w(Q)], H_V=E[H Q w(Q)].
    u <- c(0,t)
    mu <- sqrt(2)*p*.ps_transform(u-.5,p+1,x)$m
    # Shift p by one before evaluating, to handle d=1 and t=0.
    v <- (p+u)*c(1,h$m)
    hs <- cbind(c(Re(mu[1]),realify(mu[-1])),c(Re(v[1]),realify(v[-1])))
    G <- solve(A+diag(ridge,nrow(A)),hs)
    R <- solve(C+diag(ridge,nrow(C)),D)
    list(m=m,G=G,mu_info=sum(hs[,1]*G[,1])/(2*p),
         v_info=2*sum(hs[,2]*G[,2])/(2*p*(2*p+2)),
         R=R,I=crossprod(D,R))
}

.ps_cap <- function(x,cap) x*min(1,cap/max(abs(x),.Machine$double.xmin))

.pn_lecam <- function(X,pilot,shape_weight=.25,geometry_weight=1,scale_weight=1,
                      feature_ridge=.005,shape_ridge=4,frequencies=NULL) {
    if(is.data.frame(X)) X <- as.matrix(X)
    if(is.numeric(X)&&is.null(dim(X))) X <- matrix(X,ncol=1)
    if(!is.matrix(X)||!is.numeric(X)||any(!is.finite(X))) stop("Invalid sample.")
    n <- nrow(X)
    d <- ncol(X)
    if(d<1L||n<d+2L) stop("Require d>=1 and n>=d+2.")
    for(v in list(shape_weight,geometry_weight,scale_weight,feature_ridge,shape_ridge))
        if(!is.numeric(v)||length(v)!=1L||!is.finite(v)||v<0) stop("Invalid scoring control.")
    if(max(shape_weight,geometry_weight,scale_weight)>1||feature_ridge<=0||shape_ridge<=0)
        stop("Weights must be at most one and both ridge constants positive.")
    f <- pilot[["family"]]
    if(is.null(f)) f <- pilot[["chart"]]
    if(!is.character(f)||length(f)!=1L||is.na(f)) stop("Invalid family.")
    x <- .ps_chart(f,pilot[["xi"]])
    mu <- pilot[["mu"]]
    O <- pilot[["Omega"]]
    if(!is.numeric(mu)||length(mu)!=d||any(!is.finite(mu))||
       !is.matrix(O)||!is.numeric(O)||!identical(dim(O),c(d,d))||
       any(!is.finite(O))||!isSymmetric(unname(O))) stop("Invalid pilot geometry.")
    L <- t(chol(O))
    s <- 2*mean(log(diag(L)))
    p <- d/2
    freq <- frequencies
    if(is.null(freq)) {
        freq <- c(.06,.14,.25,.42,.65,.95,1.35,1.9,2.7,3.8)*sqrt(p)
        if(x$a < sqrt(p)/2) freq <- sort(unique(c(x$a*c(.3,.8,1.8),freq)))
    }
    if(!is.numeric(freq)||!length(freq)||any(!is.finite(freq)|freq<=0)||anyDuplicated(freq))
        stop("Invalid frequencies.")
    if(length(x$z) && (max(x$a,x$b)>1e5 || x$a<1e-7 || (x$b>0 && x$b<1e-7)))
        stop("Pilot exceeds the numerical range of this projected-score implementation.")
    M <- .ps_features(freq,p,x,feature_ridge)
    Z <- t(forwardsolve(L,t(sweep(X,2,mu,"-"))))
    if(any(!is.finite(Z))) stop("Whitened observation outside numerical range.")
    scale <- apply(abs(Z),1,max)
    use <- scale>0
    if(sum(use)<d+1L) stop("Insufficient nonzero radii.")
    U <- Z[use,,drop=FALSE]/scale[use]
    r2 <- rowSums(U^2)
    U <- U/sqrt(r2)
    y <- 2*log(scale[use])+log(r2/2)
    E <- outer(y,freq)
    H <- cbind(cos(E),sin(E))
    w <- cbind(1,H)%*%M$G
    if(any(!is.finite(c(M$mu_info,M$v_info,M$I,w)))||min(M$mu_info,M$v_info,M$I[1,1])<=0)
        stop("Projected sensitivity unresolved.")
    loc <- drop(crossprod(U,w[,1]))/(n*M$mu_info)
    norm <- sqrt(sum(loc^2))
    loc <- geometry_weight*loc*min(1,.5*sqrt(d)/max(norm,1e-100))
    mu1 <- mu+drop(L%*%loc)
    B <- crossprod(U,U*w[,2])/(n*M$v_info)
    B <- (B+t(B))/2-diag(mean(diag(B)),d)
    spec <- eigen(B,symmetric=TRUE)
    step <- geometry_weight*.ps_cap(spec$values,.6)
    rel <- tcrossprod(sweep(spec$vectors,2,exp(step/2),"*"))
    rel <- rel/exp(2*mean(log(diag(chol(rel)))))
    # Profile log scale before solving for the shape correction.
    R <- drop((colSums(H)-sum(use)*M$m)%*%M$R)/n
    A <- M$I
    k <- length(x$z)
    EIG <- dz <- numeric()
    x1 <- x
    b <- A[1,-1]/A[1,1]
    if(k>0L) {
        K <- A[-1,-1,drop=FALSE]-A[1,1]*tcrossprod(b)
        K <- (K+t(K))/2
        EIG <- eigen(K,symmetric=TRUE,only.values=TRUE)$values
        if(min(EIG)< -1e-8) stop("Invalid profiled information.")
        dz <- drop(solve(K+diag(shape_ridge/n,k),R[-1]-b*R[1]))
        dz <- shape_weight*.ps_cap(dz,.6)
        if(any(dz!=0)) x1 <- .ps_chart(f,.ps_decode(f,x$z+dz))
    }
    ds <- scale_weight*.ps_cap(R[1]/A[1,1]-sum(b*dz),.5)
    s1 <- s+ds
    O1 <- exp(ds)*L%*%rel%*%t(L)
    O1 <- (O1+t(O1))/2
    if(scale_weight==0&&geometry_weight==0) O1 <- O
    V1 <- O1/exp(s1)
    if(any(!is.finite(c(mu1,O1,V1,x1$lm,s1)))) stop("Unrepresentable projected step.")
    invisible(chol(O1))
    list(family=f,chart=f,xi=x1$xi,mu=mu1,Omega=O1,s=s1,V=V1,h=s1+x1$lm,
         scoring=list(status="projected_step",method="Mellin harmonics",
             shape_weight=shape_weight,geometry_weight=geometry_weight,scale_weight=scale_weight,
             feature_ridge=feature_ridge,shape_ridge=shape_ridge,frequencies=freq,
             nonzero=sum(use),n=n,location_info=M$mu_info,tangent_info=M$v_info,
             radial_sensitivity=A,radial_score=R,profile_eigen=EIG,shape_step=dz,
             scale_step=ds,location_step=loc,tangent_eigen_step=step))
}
