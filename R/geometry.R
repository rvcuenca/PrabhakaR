# Preserve the reduced precision law. In particular, a lower-dimensional
# marginal never reconstructs its shape from a rounded statistical summary.
projectPN <- function(model, A=NULL, ..., b=NULL, subset=NULL, diagnostics=FALSE) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(projectPN)),...length(),if(missing(A)) 1L else 2L,
          c(A=missing(A),b=missing(b),subset=missing(subset),diagnostics=missing(diagnostics)))
    if (missing(model)) .bad("Supply a model.")
    .flag(diagnostics,"diagnostics")
    if (is.null(A)==is.null(subset)) .bad("Supply just one of A and subset.")
    z <- .resolve(model,compact=TRUE)$record
    d <- z$d
    if (!is.null(subset)) {
        if (!.exact(subset) || !length(subset) || length(subset)>d || anyDuplicated(subset))
            .bad("Use distinct positive indices or distinct coordinate names.")
        j <- unname(subset)
        if (is.character(j)) {
            j <- match(j,z$variables)
            if (anyNA(j)) .bad("Unknown coordinate.")
        } else if (any(j<1 | j>d | j!=floor(j))) .bad("Invalid coordinate.")
        A <- diag(d)[j,,drop=FALSE]
        labels <- z$variables[j]
    } else {
        if (!.num(A) || !length(A) || length(A)>d*d || any(!is.finite(A)))
            .bad("Use a finite numeric contrast or matrix.")
        if (is.null(dim(A))) A <- matrix(A,nrow=1L,dimnames=list(NULL,names(A)))
        if (!is.matrix(A) || ncol(A)!=d || nrow(A)>d)
            .bad("A must have d columns and one to d rows.")
        .labels(z$variables,colnames(A))
        labels <- rownames(A)
    }
    k <- nrow(A)
    if (is.null(b)) b <- numeric(k)
    if (!.num(b) || !is.null(dim(b)) || length(b)!=k || any(!is.finite(b)))
        .bad("Supply one finite shift per output coordinate.")
    labels <- .labels(labels,names(b))
    a <- tryCatch(native_geometry(list(project=TRUE,mu=z$mu,Omega=z$Omega,A=A,b=b)),
                  error=native_failure)
    if (!is.null(labels)) {
        names(a$mu) <- labels
        dimnames(a$Omega) <- list(labels,labels)
    }
    # The output must be usable by the ordinary model validator as well.
    m <- tryCatch(pn_model(list(mu=a$mu,Omega=a$Omega,family=z$family,shape=z$shape)),
                  error=function(e) .bad(paste("Cannot represent projected model.",
                       conditionMessage(e)),"REPRESENTATION_LIMIT"))
    receipt <- a[c("exact","location_error2","scatter_error2")]
    m$conversion <- c(list(status="projected",
        scope="One affine map of the represented source law. Errors use the exact target scatter.",
        source_engine=z$engine,source_status=z$conversion$status),receipt)
    m$check$conversion <- m$conversion
    if (diagnostics) c(list(model=m),receipt) else m
}

.radius_rows <- function(x, m) {
    if (is.character(x) && !is.object(x)) {
        if (is.null(dim(x))) {
            if (m$d==1L) x <- matrix(x,ncol=1L,dimnames=list(names(x),NULL))
            else x <- matrix(x,nrow=1L,dimnames=list(NULL,names(x)))
        }
        if (!is.matrix(x) || ncol(x)!=m$d || anyNA(x))
            .bad("Invalid exact observation matrix.")
        .labels(m$variables,colnames(x))
    } else x <- .rows(x,m$d,m$variables,finite=TRUE)
    if (nrow(x)>1000000L || length(x)>4000000L ||
        (is.character(x) && any(nchar(x,type="bytes")>392L)))
        .bad("Observation batch or text exceeds the input budget.","RESOURCE_EXHAUSTED")
    x
}

radiusPN <- function(x,model,...,squared=FALSE,log=FALSE,tol="1e-12",
                     precision="auto",diagnostics=FALSE,control=NULL) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(radiusPN)),...length(),2L,
          c(squared=missing(squared),log=missing(log),tol=missing(tol),
            precision=missing(precision),diagnostics=missing(diagnostics),
            control=missing(control)))
    if (missing(x) || missing(model)) .bad("Supply x and model.")
    .flag(squared,"squared")
    .flag(log,"log")
    .flag(diagnostics,"diagnostics")
    precision <- .choice(precision,.precision_modes,"precision")
    if (!.exact(tol) || length(tol)!=1L) .bad("Expected a scalar tolerance.")
    if (is.character(tol) && nchar(tol,type="bytes")>392L)
        .bad("Tolerance text exceeds the input budget.","RESOURCE_EXHAUSTED")
    limits <- .batch_limits(control)
    z <- .resolve(model,compact=TRUE)$record
    X <- .radius_rows(x,z)
    n <- nrow(X)
    rn <- if (z$d==1L && is.null(dim(x))) names(x) else rownames(X)
    spec <- .batch_spec(precision,limits,project=FALSE,mu=z$mu,Omega=z$Omega,
                        x=as.vector(X),squared=squared,log=log,tol=tol)
    a <- tryCatch(native_geometry(spec),error=native_failure)
    why <- .batch_reason(a$why)
    .batch_result(a,precision,diagnostics,z,rn,
        list(index=seq_len(n),squared=rep(unname(squared),n),log=rep(unname(log),n)),
        why,zeros=if(log)"log" else "none")
}

