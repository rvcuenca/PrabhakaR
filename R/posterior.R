# The model supplies the prior precision law. Each observation updates
# its own precision independently, with no pooling or refitting.
posteriorPN <- function(x, model, ..., order=1, target="T", log=FALSE,
                        tol="1e-12", precision="auto", diagnostics=FALSE,
                        control=NULL) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(posteriorPN)),...length(),2L,
          c(order=missing(order),target=missing(target),log=missing(log),
            tol=missing(tol),precision=missing(precision),
            diagnostics=missing(diagnostics),control=missing(control)))
    if (missing(x) || missing(model)) .bad("Supply x and model.")
    target <- .choice(target,c("T","S"),"precision target")
    precision <- .choice(precision,.precision_modes,"precision")
    .flag(log,"log")
    .flag(diagnostics,"diagnostics")
    if (!.exact(order) || length(order)!=1L || !.exact(tol) || length(tol)!=1L)
        .bad("Use a scalar real order and a positive scalar tolerance.")
    if ((is.character(order) && nchar(order,type="bytes")>392L) ||
        (is.character(tol) && nchar(tol,type="bytes")>392L))
        .bad("Order or tolerance text exceeds the input budget.","RESOURCE_EXHAUSTED")
    limits <- .batch_limits(control)
    z <- .resolve(model,compact=TRUE)
    m <- z$record
    X <- .radius_rows(x,m)
    n <- nrow(X)
    rn <- if (m$d==1L && is.null(dim(x))) names(x) else rownames(X)
    a <- .posterior_run(as.vector(X),m,z$law,order,target,log,tol,precision,limits)
    why <- .batch_reason(a$why,.kernel_limit,
                         "Outside the open posterior moment domain.")
    .batch_result(a,precision,diagnostics,m,rn,
        list(index=seq_len(n),order=rep(unname(order),n),target=rep(target,n),
             log=rep(unname(log),n)),
        why,moments=TRUE,zeros=if(log)"log" else "none")
}

.posterior_run <- function(data,m,law,order,target,log,tol,precision,limits) {
    spec <- .batch_spec(precision,limits,law=law,mu=m$mu,Omega=m$Omega,x=data,
                        order=order,target=target,log=log,tol=tol)
    tryCatch(native_posterior(spec),error=native_failure)
}
