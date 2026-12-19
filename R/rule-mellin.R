# Embedded rule E, based on PNrecover 0.2.0.9002.
.pn_action <- function(win,B,s,weights,c0,d,n,balance=1) {
    # Discard at most 1e-6 total mass, by descending weight.
    idx <- order(weights,decreasing=TRUE)
    idx <- idx[seq_len(min(length(weights),sum(cumsum(weights[idx])<1-1e-6)+1))]
    w <- weights[idx]/sum(weights[idx])
    coords <- function(a,b,c,G) {
        x <- 1/a; u <- b*c^2; v <- c*(1-b*c)
        x[G] <- u[G] <- v[G] <- 0
        list(log1p(a),log1p(b),log1p(c),log1p(x),log1p(u),log1p(v))
    }
    Z <- coords(B$a[idx],B$b[idx],B$c[idx],B$f[idx]=="gaussian")
    # A common geometry noise floor smooths the two distances at the origin.
    q <- 3*(d+1)/(2*n)
    delta <- s[idx]
    val <- function(abc,gs,sc,grad=FALSE) {
        a<-abc[[1]]; b<-abc[[2]]; c<-abc[[3]]
        r <- 1/a; u <- b*c*c; v <- c*(1-b*c)
        ds <- sc-delta
        e1 <- log1p(a)-Z[[1]]
        e2 <- log1p(b)-Z[[2]]
        e3 <- log1p(c)-Z[[3]]
        e4 <- log1p(if(gs)0 else r)-Z[[4]]
        e5 <- log1p(if(gs)0 else u)-Z[[5]]
        e6 <- log1p(if(gs)0 else v)-Z[[6]]
        t <- 1.5*ds^2+q
        k <- sqrt(t+e1^2+e2^2+e3^2)
        j <- sqrt(t+e4^2+e5^2+e6^2)
        if(!grad)return(sum(w*(k+balance*j)))
        # Chain rule with coordinates (log a, logit ac, logit bc, s).
        l <- w/k; h <- balance*w/j
        da <- sum(e1*l)*a/(1+a)-sum(e4*h)*r/(1+r)
        db <- sum(e2*l)*b/(1+b)
        dc <- sum(e3*l)*c/(1+c)
        du <- sum(e5*h)*u/(1+u); dv <- sum(e6*h)*v/(1+v)
        c(da+db-dc-du-dv,(1-a*c)*(-db+dc+du+dv),
          (1-b*c)*(db+du)-b*c*dv,1.5*sum(ds*(l+h)))
    }
    decode <- function(z) {
        a <- exp(z[1]);b <- plogis(z[3])*a/plogis(z[2])
        c(a,b,plogis(z[2])/a)
    }
    f <- function(z) val(decode(z),FALSE,z[4])
    gr <- function(z) val(decode(z),FALSE,z[4],TRUE)
    C <- win$diagnostic$candidates
    o <- C$ordinary
    z0 <- unname(c(log(o$xi["a"]),qlogis(o$abc[1]*o$abc[3]),qlogis(o$xi["alpha"]),o$s-c0))
    opt <- optim(z0,f,gr,method="L-BFGS-B",lower=c(log(1.5)-4,-6,-6,-Inf),
                 upper=c(log(1.5)+4,6,6,Inf),control=list(maxit=120,pgtol=1e-7))
    if(!is.finite(opt$value)||any(!is.finite(opt$par)))
        stop("Invalid local decision result.")
    z <- opt$par
    xi <- .pn_as_xi("ordinary",exp(z[1]),plogis(z[2]),plogis(z[3]))
    C$smooth <- list(family="ordinary",xi=xi,abc=.pn_as_abc("ordinary",xi),s=z[4]+c0)
    loss <- vapply(C,function(k)val(k$abc,k$family=="gaussian",k$s-c0),0.)
    choice <- names(which.min(loss))
    new <- C[[choice]]
    new$diagnostic <- c(win$diagnostic,list(working_loss=loss,choice=choice,
                    convergence=opt$convergence,balance=balance))
    new
}
.pn_families <- c("gaussian","student","linked","beta","ordinary")
.pn_as_abc <- function(f,xi) {
    if(f=="gaussian")return(c(a=1,b=1,c=1))
    a <- xi[["a"]]
    switch(f,student=c(a=a,b=0,c=0), linked=c(a=a,b=0,c=xi[["c"]]),
           beta={b<-a+xi[["delta"]];c(a=a,b=b,c=1/b)},
           ordinary=c(a=a,b=xi[["b"]],c=xi[["alpha"]]/xi[["b"]]))
}
.pn_as_xi <- function(f,a,tau,alpha) {
    switch(f,gaussian=numeric(),student=c(a=a),linked=c(a=a,c=tau/a),
           beta=c(a=a,delta=a*(1-tau)/tau),ordinary=c(a=a,b=alpha*a/tau,alpha=alpha))
}
# For Re(z)>0, shift before Stirling expansion. No branch choice enters exp().
.pn_lgamma <- function(z) {
    w <- z+16
    u <- 1/w
    v <- u*u
    s <- (w-.5)*log(w)-w+log(2*pi)/2+
      u*(1/12+v*(-1/360+v*(1/1260+v*(-1/1680+v*(1/1188-v*691/360360)))))
    for(i in 0:15) s <- s-log(z+i)
    s
}
.pn_bank <- local({
    saved <- NULL
    function() {
        if(!is.null(saved))return(saved)
        # Design nodes, not constraints on raw units. Centered on order-one shapes.
        a <- exp(seq(log(1.5)-4,log(1.5)+4,length.out=33))
        tau <- plogis(seq(-4,4,length.out=9))
        al <- plogis(seq(-4,4,length.out=9))
        bank <- rbind(data.frame(f="gaussian",a=1,z=1,g=1),
             data.frame(f="student",a=a,z=0,g=0),
             expand.grid(f="linked",a=a,z=tau,g=0,stringsAsFactors=FALSE),
             expand.grid(f="beta",a=a,z=tau,g=1,stringsAsFactors=FALSE),
             expand.grid(f="ordinary",a=a,z=tau,g=al,stringsAsFactors=FALSE))
        aa <- bank$a
        cc <- bank$z/aa
        alpha <- bank$g
        b <- ifelse(bank$z==0,0,aa*alpha/bank$z)
        bank$b <- b
        bank$c <- cc
        w <- dnorm(log(aa/1.5),sd=1.25)
        ii <- bank$z>0 & bank$z<1
        w[ii] <- w[ii]*dnorm(qlogis(bank$z[ii]),sd=1.55)
        ii <- bank$f=="ordinary"
        w[ii] <- w[ii]*dnorm(qlogis(alpha[ii]),sd=1.65)
        bank$mass <- w/ave(w,bank$f,FUN=sum)
        lm <- log(aa)+log1p(cc)+lgamma(1+b)-lgamma(1+b+alpha)
        bank$shift <- lm-cc-digamma(aa)+alpha*digamma(1+b)
        bank$shift[1] <- 0
        freq <- c(.018,.04,.085,.16,.28,.45,.68,1,1.42,1.95,2.65,3.65,5)
        transform <- vapply(1i*freq,function(t) {
            cf <- (1-cc*t)*exp(t*lm +.pn_lgamma(aa-t)-lgamma(aa)+
                                   lgamma(1+b)-.pn_lgamma(1+b-t*alpha))
            cf[1L] <- 1
            cf
        },complex(nrow(bank)))
        stopifnot(max(Mod(transform))<=1+1e-10,all(is.finite(transform)))
        saved <<- list(bank=bank,freq=freq,transform=transform)
        saved
    }
})
.pn_features <- function(A) cbind(Re(A),Im(A))
.pn_mellin <- function(y,d,family,screen) {
    n <- length(y)
    h <- .pn_bank()
    ix <- if(family=="auto") seq_len(nrow(h$bank)) else which(h$bank$f==family)
    B <- h$bank[ix,,drop=FALSE]
    p <- d/2
    t <- 1i*h$freq
    c0 <- median(y)
    y <- y-c0
    base <- exp(.pn_lgamma(p+t)-lgamma(p))
    phi <- sweep(h$transform[ix,,drop=FALSE],2L,base,"*")
    ef <- .pn_features(exp(outer(y,t)))
    target <- colMeans(ef)
    # One common inverse covariance. The ridge bounds the amplification of noise.
    W <- chol2inv(chol(stats::cov(ef)+diag(.018,ncol(ef))))
    s <- mean(y)-digamma(p)-B$shift
    # Profile location in log-radius units with a safeguarded projected step.
    evaluate <- function(s) {
        f <- phi*exp(outer(s,t))
        r <- sweep(.pn_features(f),2L,target)
        wr <- r%*%W
        J <- .pn_features(sweep(f,2L,t,"*"))
        curv <- rowSums((J%*%W)*J)
        list(loss=rowSums(wr*r),step=-rowSums(wr*J)/pmax(1e-12,curv))
    }
    state <- evaluate(s)
    for(iteration in 1:6) {
        change <- pmax(-2,pmin(2,state$step))
        trial <- evaluate(s+change)
        better <- trial$loss<state$loss
        s[better] <- s[better]+change[better]
        state$loss[better] <- trial$loss[better]
        state$step <- ifelse(better,trial$step,.5*change)
    }
    # All weights below are working decision weights, never family probabilities.
    ell <- -n/2*(state$loss-min(state$loss))
    ref <- log(B$mass)+ell
    old <- exp(ref-max(ref))
    gaussian <- sum(old[B$f=="gaussian"])/sum(old)
    mass <- c(gaussian=.10,student=.15,linked=.15,beta=.30,ordinary=.30)
    prior <- dnorm(log(B$a/2.3),sd=1.28)
    j <- B$z>0&B$z<1
    prior[j] <- prior[j]*dnorm(qlogis(B$z[j]),mean=-.25,sd=2.2)
    j <- B$f=="ordinary"
    prior[j] <- prior[j]*dnorm(qlogis(B$g[j]),mean=.5,sd=2.2)
    prior <- prior/ave(prior,B$f,FUN=sum)*unname(mass[B$f])
    lw <- log(prior)+ell
    weights <- exp(lw-max(lw))
    weights <- weights/sum(weights)
    g <- unique(B$f)
    support <- setNames(vapply(g,function(k)sum(weights[B$f==k]),0.),g)
    fit <- lapply(g,function(k) {
        i <- B$f==k
        w <- exp(lw[i]-max(lw[i]))
        w <- w/sum(w)
        a <- exp(sum(w*log(B$a[i])))
        tau <- switch(k,gaussian=1,student=0,plogis(sum(w*qlogis(B$z[i]))))
        alpha <- switch(k,gaussian=1,student=0,linked=0,beta=1,plogis(sum(w*qlogis(B$g[i]))))
        xi <- .pn_as_xi(k,a,tau,alpha)
        abc <- .pn_as_abc(k,xi)
        list(family=k,xi=xi,abc=abc,s=sum(w*s[i])+c0,loss=min(state$loss[i]))
    })
    names(fit) <- g
    dg <- list(support=support,reference_gaussian=gaussian,dominant=names(which.max(support)),
        effective_nodes=1/sum(weights^2),candidates=fit)
    if(family!="auto") {
        u <- fit[[family]]
        u$diagnostic <- dg
        return(u)
    }
    u <- .pn_action(list(diagnostic=dg),B,s,weights,c0,d,n,balance=1.4)
    if(gaussian>.80 && screen>.01 && u$family!="gaussian") {
       v <- fit$gaussian
       v$diagnostic <- u$diagnostic
       v$diagnostic$choice <- "gaussian_guard"
       u <- v
    }
    if(u$family=="gaussian" && screen<=.01) {
       # A severe extreme can contradict a high-frequency central fit.
       alt <- fit$ordinary
       alt$diagnostic <- u$diagnostic
       alt$diagnostic$choice <- "extreme_guard"
       u <- alt
    }
    u
}
