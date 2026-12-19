# Embedded rule E, based on PNrecover 0.2.0.9002.
.pn_expand <- function(X,p,family) {
    y <- .pn_logradius(X,p$mu,p$V)
    n <- length(y); d <- ncol(p$V); nu <- d/2
    sn <- sqrt(n)
    freq_id <- seq_len(ceiling(log2(n)))
    block <- 2^floor(log2(freq_id))
    dyadic <- (2*(freq_id-block)+1)/(2*block)
    t <- sort(unique(c(.002,.005,.012,.028,.065,.14,.31,
              .018+1.56*dyadic,sqrt(nu)*c(.24,.46,.72,1,1.33,1.67,2))))
    med <- stats::median(y)
    y <- y-med
    obs <- vapply(t,function(u)Mod(mean(exp(1i*u*y))),0.)
    base <- exp(Re(.pn_lgamma(nu+1i*t))-lgamma(nu))
    fam <- c("gaussian","student","linked","beta","ordinary")
    if(!p$family%in%fam || !family%in%c("auto",fam) ||
       (family!="auto" && family!=p$family)) stop("Incompatible expansion pilot.")
    moments <- function(f,xi) {
        x <- .ps_chart(f,xi)
        if(length(x$z) && (max(x$a,x$b)>1e5 || x$a<1e-7 || (x$b>0 && x$b<1e-7)))
            stop("Expansion exceeds numerical scoring range.")
        m <- Mod(.ps_transform(1i*t,nu,x)$m)
        if(any(!is.finite(m)) || any(m>base+1e-7)) stop("Invalid expanded transform.")
        list(family=f,xi=xi,x=x,abc=.pn_as_abc(f,xi),loss=max(abs(obs-m)))
    }
    initial <- fit <- moments(p$family,p$xi)
    # Hold small-sample regularization unless bounded feature errors are large.
    # For fixed d the extra high-dimension allowance is o(n^(-1/2)).
    guard <- min(.16,(d/n)^2)
    limit <- 2.7/sn+guard
    trigger <- initial$loss>limit && family!="gaussian"
    original_loss <- initial$loss
    location_changed <- FALSE
    if(trigger && d==1L) {
        # The working t center can be far from the central mass for very
        # diffuse precisions. Use central neighbors, avoiding a tied odd median.
        z <- sort(as.numeric(X))
        h <- n%/%2L
        center <- z[h]/2+z[n-h+1L]/2
        if(!is.finite(center)||any(z==center))stop("Unresolved central spacing.")
        p$mu <- center
        y <- .pn_logradius(X,p$mu,p$V)
        med <- stats::median(y)
        y <- y-med
        obs <- vapply(t,function(u)Mod(mean(exp(1i*u*y))),0.)
        initial <- fit <- moments(p$family,p$xi)
        location_changed <- TRUE
    }
    active <- trigger && initial$loss>limit
    nodes <- 0
    stage <- NA_integer_
    improved <- FALSE
    if(active) {
        # Log coordinates are a, k-a and 1/alpha-1, when active.
        decode <- function(f,w) {
            if(f=="gaussian")return(numeric())
            a <- exp(w[1L])
            if(f=="student")return(c(a=a))
            g <- exp(w[2L])
            if(f=="linked")return(c(a=a,c=1/(a+g)))
            if(f=="beta")return(c(a=a,delta=g))
            r <- stats::plogis(-w[3L])
            c(a=a,b=(a+g)*r,alpha=r)
        }
        # Vectorized center and two simultaneous monotone corners per cell.
        model <- function(f,Z) {
            if(f=="gaussian")return(matrix(base,nrow(Z),length(t),byrow=TRUE))
            a <- exp(Z[,1L])
            h <- Re(.pn_lgamma(outer(a,1i*t,"+")))-lgamma(a)
            if(f!="student") {
                K <- a+exp(Z[,2L])
                if(f=="linked") {
                    h <- h+log1p(outer(1/K,t)^2)/2
                } else {
                    r <- if(f=="beta")1 else stats::plogis(-Z[,3L])
                    h <- h+lgamma(K*r)-Re(.pn_lgamma(outer(K,1i*t,"+")*r))
                }
            }
            sweep(exp(h),2L,base,"*")
        }
        gap <- function(M) {
            e <- abs(sweep(M,2L,obs,"-"))
            e[cbind(seq_len(nrow(e)),max.col(e,ties.method="first"))]
        }
        if(family=="student") {
            # In one dimension the two maximal one-sided errors cross once.
            stage <- min(log(9e4),log(n+1)+log(1+nu))
            value <- function(z)drop(model("student",matrix(z,1L)))-obs
            lo <- -stage; hi <- stage
            for(i in 1:45){
                mid <- (lo+hi)/2
                e <- value(mid)
                if(max(e)+min(e)>0) hi <- mid else lo <- mid
            }
            nodes <- 45
            best <- moments("student",c(a=exp((lo+hi)/2)))
        } else {
            explore <- function(j,target) {
                labels <- if(family=="auto") fam else family
                dim_chart <- c(gaussian=0L,student=1L,linked=2L,beta=2L,ordinary=3L)
                best <- list(loss=Inf)
                for(f in labels) {
                    k <- dim_chart[[f]]
                    lo <- matrix(-j,1L,k)
                    hi <- matrix(j,1L,k)
                    repeat {
                        B <- nrow(lo)
                        nodes <<- nodes+B
                        if(nodes>60000)stop("Expansion node limit. No accepted repair.")
                        mid <- (lo+hi)/2
                        m <- model(f,mid)
                        err <- gap(m)
                        if(any(!is.finite(err)))stop("Nonfinite expansion discrepancy.")
                        i <- which.min(err)
                        if(err[i]<best$loss)
                            best <- list(loss=err[i],family=f,xi=decode(f,mid[i,]))
                        if(best$loss<=target)return(best)
                        if(!k)break
                        a <- lo; b <- hi
                        a[,1] <- hi[,1]; b[,1] <- lo[,1]
                        upper <- model(f,a)
                        lower <- model(f,b)
                        if(any(!is.finite(c(lower,upper))) ||
                           any(lower>m+1e-7 | upper<m-1e-7))
                            stop("Expansion corner order failed.")
                        theta <- best$loss-.35/sn+1e-7
                        keep <- which(rowSums(sweep(upper,2L,obs,"-") < -theta |
                                               sweep(lower,2L,obs,"-") > theta)==0L)
                        if(!length(keep))break
                        # All active cells in this generation have equal edge lengths.
                        axis <- which.max(hi[1L,]-lo[1L,])
                        l <- lo[keep,,drop=FALSE]; h <- hi[keep,,drop=FALSE]
                        u <- l; v <- h
                        u[,axis] <- v[,axis] <- mid[keep,axis]
                        lo <- rbind(l,u); hi <- rbind(v,h)
                        if(any(lo>=hi))stop("Expansion subdivision exhausted.")
                    }
                }
                best
            }
            cutoff <- sqrt(log(n)/n)
            for(j in seq_len(9L)){
                g <- explore(j,cutoff)
                if(g$loss<=cutoff)break
            }
            if(g$loss>cutoff)stop("No compatible expansion layer.")
            stage <- j
            g <- explore(j+1L,1.25/sn)
            best <- moments(g$family,g$xi)
            if(abs(g$loss-best$loss)>1e-7)stop("Expanded transform cross-check failed.")
        }
        if(best$loss+.75/sn<initial$loss) {
            fit <- best
            improved <- TRUE
        }
    }
    if(trigger && fit$loss>max(.14,4.5/sn+guard))
        stop("Residual too large after support repair.")
    # Unwrap one phase around a sample median minus the model mean. The
    # frequency is chosen so the population resultant is at least .68.
    x <- fit$x
    offset <- digamma(nu)
    variance <- trigamma(nu)
    if(fit$family!="gaussian") {
        a <- x$a; b <- fit$abc[["b"]]; c0 <- fit$abc[["c"]]
        r <- b*c0; tau <- a*c0
        offset <- offset+x$lm-digamma(1+a)+(1-tau)/a+r*digamma(1+b)
        variance <- variance+trigamma(1+a)+(1-tau)*(1+tau)/a^2-r^2*trigamma(1+b)
    }
    if(!is.finite(variance) || variance<=0)stop("Unresolved expansion variance.")
    sig <- sqrt(variance)
    w <- .8/sig
    model_phase <- .ps_transform(1i*w,nu,x)$m
    empirical <- mean(exp(1i*w*(y+offset)))
    angle <- Arg(empirical/model_phase)
    phase_ok <- is.finite(angle) && Mod(model_phase)>=.68-1e-7 &&
        Mod(empirical)>=.12 && abs(angle)<=2.6
    if (!phase_ok) {
        # Under an explicit Gaussian restriction and fixed mu,V the
        # likelihood scale is mean(Q_V)/d. Compute its logarithm by
        # factoring out the largest log-radius. No phase is inferred.
        if (family!="gaussian" || fit$family!="gaussian")
            stop("Unresolved radial phase in support repair.")
        top <- max(y)
        candidate <- med+top+log(mean(exp(y-top)))-log(nu)
        if(!is.finite(candidate)) stop("Unresolved Gaussian profile scale.")
    } else candidate <- med-offset+angle/w
    scale_changed <- !phase_ok || location_changed || improved ||
        abs(candidate-p$s)>sig*(4.5/sn+guard)
    if(scale_changed) {
        p$s <- candidate
        p$Omega <- exp(candidate)*p$V
        if(any(!is.finite(p$Omega))) stop("Unrepresentable support repair.")
        invisible(chol(p$Omega))
    }
    p$family <- fit$family; p$xi <- fit$xi; p$abc <- fit$abc
    p$h <- p$s+x$lm
    if(!is.null(p$chart))p$chart <- fit$family
    p$diagnostic$expansion <- list(trigger=trigger,search=active,
        original_loss=original_loss,location_changed=location_changed,shape_changed=improved,
        scale_changed=scale_changed,initial_family=initial$family,initial_loss=initial$loss,
        final_loss=fit$loss,threshold=limit,stage=stage,nodes=nodes,
        phase_modulus=Mod(empirical),phase_scale=if(phase_ok) candidate else NULL)
    if (!phase_ok) p$diagnostic$expansion$gaussian_profile_scale <- candidate
    p
}

# Exact Gaussian null, per-row squared leverage after subtracting 1/n.
# Union bound over observations. Computes an upper bound on the p-value.
.pn_extreme <- function(X) {
    n <- nrow(X); d <- ncol(X)
    D <- sweep(X,2L,colMeans(X),"-")
    s <- apply(abs(D),2L,max)
    if(any(!is.finite(s)) || any(s==0))stop("Column has no numerical spread.")
    Q <- qr(cbind(1,sweep(D,2L,s,"/")))
    if(Q$rank!=d+1L)stop("Unresolved Gaussian leverage rank.")
    u <- max(rowSums(qr.Q(Q)^2)-1/n)*n/(n-1)
    if(u < -1e-9 || u>1+1e-9 || !is.finite(u))
        stop("Unresolved Gaussian leverage.")
    min(1,n*stats::pbeta(max(0,min(1,u)),d/2,(n-d-1)/2,lower.tail=FALSE))
}
