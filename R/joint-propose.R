.joint_propose <- local({
  domain <- list(a=c(.5,32), ac=c(1,127)/128, delta=c(1/32,32),
                 alpha=c(1/8,31/32))
  # Test endpoint membership on the represented law, also for a pilot using b.
  inside <- function(m) {
    if (m$family=="gaussian") return(TRUE)
    s <- lapply(as.list(m$shape),gmp::as.bigq)
    within_box <- function(x,k) length(x)==1L &&
        x>=gmp::as.bigq(domain[[k]][1]) && x<=gmp::as.bigq(domain[[k]][2])
    if (!within_box(s$a,"a")) return(FALSE)
    switch(m$family, student=TRUE, linked=within_box(s$a*s$c,"ac"),
           beta=within_box(s$delta,"delta"),
           ordinary=within_box(s$alpha,"alpha") &&
              within_box(if(is.null(s$delta)) s$b-s$alpha*s$a else s$delta,"delta"), FALSE)
  }
  # Log radial density, posterior mean precision and log-density derivatives.
  radial <- function(q,d,f,a,h,alpha) {
    if (f %in% c("ordinary","beta")) return(pn26_radial(q,d,a,alpha,h))
    p <- d/2
    b <- a+p
    m <- a+h
    v <- (b/a)*(m/(m+q))
    mix <- 1-h+h*v
    r <- h*v/mix
    logj <- -log1p(q/m)
    w <- (b+r)/(m+q)
    dm <- (q*w-p)/m
    cbind(lgamma(b)-lgamma(a)-p*log(m)+b*logj+log(mix),w,
          digamma(b)-digamma(a)+logj+dm+r*(1/b-1/a),0,dm+(v-1)/mix)
  }
  function(X, seconds=60) {
    t0 <- proc.time()[["elapsed"]]
    age <- function() proc.time()[["elapsed"]]-t0
    if (!is.numeric(seconds) || is.object(seconds) || length(seconds)!=1L ||
        !is.null(dim(seconds)) || !is.finite(seconds) || seconds<=0)
      stop("seconds must be a positive finite number.")
    if (is.data.frame(X)) {
      if (!all(vapply(X,function(z) is.numeric(z) && !is.object(z) &&
                        is.null(dim(z)),TRUE))) stop("Use plain numeric columns.")
      X <- as.matrix(X)
    }
    if (is.numeric(X) && !is.object(X) && is.null(dim(X))) X <- matrix(X,ncol=1)
    if (!is.matrix(X) || is.object(X) || !is.numeric(X) || !all(is.finite(X)) ||
        nrow(X)<1L || ncol(X)<1L || ncol(X)>8L || nrow(X)>100000L)
      stop("Use finite numeric observations in rows, 1 to 8 columns, at most 100000 rows.")
    labs <- colnames(X)
    if (!is.null(labs) && (anyNA(labs) || any(!nzchar(trimws(labs))) || anyDuplicated(labs)))
      stop("Variable names must be unique and nonempty.")
    storage.mode(X) <- "double"
    n <- nrow(X); d <- ncol(X)
    best <- ev <- endpoints <- pilot <- NULL
    winner <- NULL
    issues <- character()
    ranking <- trials <- data.frame()
    finalists <- list()
    times <- numeric()
    note <- function(s) issues <<- c(issues,s)
    checkpoint <- function(s) times[s] <<- age()
    # Student a=1/2 is included. Its worst-case flat threshold governs the union.
    gate <- fitPN(unname(X),list(mu=numeric(d),Omega=diag(d),
                family="student",shape=c(a=.5)),max_iter=0L)$existence
    checkpoint("screen")
    output <- function(status) {
      elapsed <- age()
      list(status=status, model=best,evaluation=ev,selected=winner,
           global_optimality_certified=FALSE,stationarity="not assessed",
           domain=domain,existence=gate, pilot=pilot, ranking=ranking,trials=trials,
           finalists=finalists,issues=issues,elapsed=elapsed,seconds=seconds,overrun=elapsed>seconds,
           stage_seconds=setNames(diff(c(0,times)),names(times)),
           complete=status=="candidate" && elapsed<=seconds && !length(issues) &&
             all(c("gaussian","student","linked","beta","ordinary") %in% ranking$id))
    }
    if (gate$status!="attained") return(output(gate$status))
    if (age()>=seconds) return(output("time_limit"))
    take <- function(m,id,proxy=NA_real_) {
      if (!inside(m)) stop("Model outside the search domain.")
      left <- seconds-age()
      if (left<=0) {note(paste(id,"skipped at deadline")); return(invisible(NULL))}
      z <- nllPN(X,m,tol="1e-9",diagnostics=TRUE,accelerated=TRUE,
                             control=list(max_seconds=min(35,left)))
      if (z$status!="certified") {
        note(paste(id,"NLL unavailable",z$reason)); return(invisible(NULL))
      }
      b <- .fn_interval(z,m)
      accept <- is.null(endpoints) || b[2L]<endpoints[1L]
      if (accept) {
        best <<- m; ev <<- z; endpoints <<- b; winner <<- id
      }
      finalists[[id]] <<- m
      ranking <<- rbind(ranking,data.frame(id=id,family=m$family,
        nll=as.numeric(z$value),error=as.numeric(z$abs_error),proposal_nll=proxy,
        lower=as.character(b[1]),upper=as.character(b[2]),accepted=accept))
      invisible(NULL)
    }
    # Exact Gaussian solver with a representable candidate, also the fallback.
    g <- fitPN(X,list(family="gaussian",mu=setNames(numeric(d),labs),
                                Omega=diag(d)),max_iter=0L)
    if (is.null(g$model)) return(output("unresolved"))
    take(g$model,"gaussian")
    checkpoint("gaussian")
    if (age()<seconds && n>=max(12,d+2L)) {
      h <- tryCatch(estimatePN(X),error=function(e) {
        note(paste("estimatePN",conditionMessage(e))); NULL})
      if (!is.null(h)) {
        ok <- isTRUE(h$replayable) && inside(h$model)
        pilot <- list(route=h$route,score_status=h$score_status,family=h$family,
                      replayable=h$replayable,in_domain=ok)
        if (ok) take(h$model,"estimatePN")
      }
    }
    checkpoint("pilot")
    if(age()>=seconds) {
      note("Multistart skipped at deadline.")
      return(output(if(is.null(best)) "time_limit" else "candidate"))
    }
    y <- unname(X)
    center <- colMeans(y)
    V <- sweep(y,2,center)
    scale <- sqrt(colMeans(V^2))
    if (any(!is.finite(scale)) || any(scale<=0)) {
      note("Unresolved sample scales.")
      return(output(if (is.null(best)) "unresolved" else "candidate"))
    }
    H <- crossprod(sweep(V,2,scale,"/"))/n
    if (!isTRUE(rcond(H)>1e-12)) {
      note("Sample correlation ill conditioned. Multistart skipped.")
      return(output(if (is.null(best)) "unresolved" else "candidate"))
    }
    C <- sweep(chol(H),2,scale,"*")
    W <- t(forwardsolve(t(C),t(V)))
    # Whitened precision factor D. Radius is ||W D - eta||^2 / 2.
    tri <- upper.tri(diag(d),diag=TRUE)
    ix <- seq_len(d); fac <- d+seq_len(sum(tri)); k <- max(fac)
    pack <- function(mu,S) {
      D <- backsolve(chol(S),diag(d))
      eta <- drop(mu%*%D)
      diag(D) <- log(diag(D))
      c(eta,D[tri])
    }
    unpack <- function(x) {
      D <- matrix(0,d,d); D[tri] <- x[fac]; diag(D) <- exp(diag(D)); D
    }
    # Common, downweighted and split starts in the same coordinates.
    mu <- numeric(d); S <- diag(d)
    starts <- list(moment=c(numeric(k),log(6)))
    robust <- tryCatch({
      for(i in seq_len(12L)) {
        Y <- forwardsolve(t(chol(S)),t(sweep(W,2,mu)))
        w <- (d+2)/(2+colSums(Y^2))
        mu <- drop(crossprod(w,W))/sum(w)
        S <- crossprod(sweep(W,2,mu)*sqrt(w))/n
      }
      c(pack(mu,S),0)
    }, error=function(e) {note(paste("robust start",conditionMessage(e)));NULL})
    if (!is.null(robust)) starts$robust <- robust
    cut <- max(d+1L,ceiling(n/4))
    if (2*cut<=n) {
      radii <- rowSums(W^2)
      dirs <- cbind(eigen(crossprod(W,radii*W),symmetric=TRUE)$vectors,
                    W[which.max(radii),]/sqrt(max(radii)))
      idx <- cut:(n-cut); gap <- -Inf
      for (j in seq_len(ncol(dirs))) {
        z <- drop(W%*%dirs[,j]); o <- order(z,method="radix")
        v <- diff(z[o])[idx]; i <- which.max(v)
        if (v[i]>gap) {gap <- v[i]; left <- o[seq_len(idx[i])]}
      }
      for (j in 1:2) {
        Y <- W[if(j==1) left else -left,,drop=FALSE]
        mu <- colMeans(Y)
        S <- .8*crossprod(sweep(Y,2,mu))/nrow(Y)+.2*diag(d)
        starts[[paste0("split",j)]] <- c(pack(mu,S),log(.65))
      }
    }
    checkpoint("initialization")
    run <- function(f,bank) {
      if (age()>=seconds) {note(paste(f,"skipped at deadline")); return(NULL)}
      # Strict inward guards for exp and for linked c=w/a rounding.
      bounds <- function(key,logscale=TRUE) {
        x <- domain[[key]]+c(1,-1)*1e-11
        if (logscale) log(x) else x
      }
      B <- cbind(bounds("a"), switch(f,linked=bounds("ac",FALSE),
                    beta=bounds("delta"),ordinary=cbind(bounds("delta"),bounds("alpha",FALSE))))
      lo <- c(rep(-Inf,k),B[1,]); hi <- c(rep(Inf,k),B[2,])
      shape <- function(x) c(exp(x[k+1]),switch(f,student=0,linked=x[k+2],
             beta=,ordinary=exp(x[k+2])),if(f=="ordinary") x[k+3] else 1)
      last <- cache <- NULL
      evaluate <- function(x) {
        if (age()>=seconds) stop("deadline")
        if (identical(last,x)) return(cache)
        D <- unpack(x); Z <- sweep(W%*%D,2,x[ix]); q <- rowSums(Z*Z)/2
        sh <- shape(x)
        L <- radial(q,d,f,sh[1],sh[2],sh[3])
        P <- L[,2]*Z
        G <- crossprod(W,P)/n
        diag(G) <- diag(G)*diag(D)-1
        val <- -sum(log(diag(D)))-mean(L[,1])
        gr <- c(-colMeans(P),G[tri],-sh[1]*mean(L[,3]),
                if (f!="student") -mean(L[,5])*(if(f=="linked") 1 else sh[2]),
                if (f=="ordinary") -mean(L[,4]))
        if (!all(is.finite(c(val,gr)))) stop("numerical proposal unavailable")
        last <<- x; cache <<- list(obj=val,gr=gr); cache
      }
      opt <- NULL
      for (id in names(bank)) {
        if (age()>=seconds) {note(paste(f,"stopped at deadline")); break}
        x <- pmin(hi,pmax(lo,bank[[id]]))
        fit <- tryCatch(stats::optim(x,function(z)evaluate(z)$obj,
            function(z)evaluate(z)$gr,method="L-BFGS-B",lower=lo,upper=hi,
            control=list(maxit=160L,factr=100,pgtol=1e-8,lmm=12L)),
            error=function(e) {note(paste(f,id,conditionMessage(e))); NULL})
        if (is.null(fit)) next
        val <- n*(fit$value+d/2*log(2*pi)+sum(log(diag(C))))
        trials <<- rbind(trials,data.frame(family=f,start=id,approx_nll=val,
            code=fit$convergence, calls=unname(fit$counts[1]),
            message=if(is.null(fit$message)) "" else fit$message))
        if (is.null(opt) || val<opt$value) opt <- list(x=fit$par,value=val)
      }
      if (is.null(opt)) return(NULL)
      x <- opt$x; sh <- unname(shape(x))
      a <- sh[1]; h <- sh[2]
      s <- switch(f,student=c(a=a),linked=c(a=a,c=h/a),
                  beta=c(a=a,delta=h),ordinary=c(a=a,delta=h,alpha=sh[3]))
      M <- backsolve(unpack(x),C)
      mu <- center+drop(x[ix]%*%M); names(mu) <- labs
      S <- crossprod(M); if(!is.null(labs)) dimnames(S) <- list(labs,labs)
      m <- pn_model(list(family=f,mu=mu,Omega=S,shape=s))
      take(m,f,opt$value)
      list(geom=x[seq_len(k)],a=a,h=h)
    }
    # A failed numerical path cannot contribute a candidate. Preserve earlier
    # verified models and disclose partial coverage instead of discarding them.
    path <- function(f,bank) tryCatch(run(f,bank),error=function(e) {
      note(paste(f,conditionMessage(e))); NULL
    })
    st <- path("student",starts)
    checkpoint("student")
    if (is.null(st)) st <- list(geom=numeric(k),a=2)
    z <- st$geom; a <- st$a
    path("linked",list(light=c(z,log(a),.2),heavy=c(z,log(max(.5,a-.7)),.85)))
    checkpoint("linked")
    be <- path("beta",list(wide=c(z,log(a),log(5)),middle=c(z,log(a*.55),log(.4)),
                          narrow=c(z,log(.6),log(.045))))
    checkpoint("beta")
    if (is.null(be)) be <- list(geom=z,a=a,h=1)
    path("ordinary",list(interior=c(z,log(a),log(.8),.45),
        beta_side=c(be$geom,log(be$a),log(be$h),.94),low=c(z,log(.6),log(.05),.7)))
    checkpoint("ordinary")
    if (!is.null(best)) output("candidate") else
      output(if(age()>=seconds) "time_limit" else "unresolved")
  }
})
