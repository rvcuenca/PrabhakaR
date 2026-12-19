# The standardization is by Omega. Geometry must be valid, but the
# floating-point resolution screen for translated observations is separate.
dPNrad <- function(x, model, ..., squared=FALSE, log=FALSE, tol="1e-12",
                   precision="double", diagnostics=FALSE, control=NULL) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(dPNrad)),...length(),2L,
          c(squared=missing(squared), log=missing(log), tol=missing(tol),
            precision=missing(precision), diagnostics=missing(diagnostics),
            control=missing(control)))
    if (missing(x) || missing(model)) .bad("Supply x and model.")
    .flag(squared,"squared")
    .flag(log,"log")
    .flag(diagnostics,"diagnostics")
    precision <- .choice(precision,.precision_modes,"precision")
    if (!pcm_exact_vector(x) || anyNA(x) || !.exact(tol) || length(tol)!=1L)
        .bad("Use a vector of radial arguments and a scalar tolerance.")
    .batch_budget(x,tol,"Radial")
    limits <- .batch_limits(control)
    z <- .resolve(model,compact=TRUE)
    request <- .batch_spec(precision,limits,law=z$law,d=z$record$d,x=x,
                           squared=squared,log=log,tol=tol)
    a <- tryCatch(native_rad_density(request),error=native_failure)
    why <- .batch_reason(a$why,.kernel_limit)
    n <- length(x)
    .batch_result(a,precision,diagnostics,z$record,names(x),
        list(x=unname(x),squared=rep(unname(squared),n),log=rep(unname(log),n)),
        why,zeros=if(log)"log" else "linear")
}

rPNrad <- function(n, model, ..., squared=FALSE) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(rPNrad)),...length(),2L,c(squared=missing(squared)))
    if(missing(n) || missing(model)) .bad("Supply n and model.")
    .flag(squared,"squared")
    .check_draw_count(n)
    z <- .resolve(model,compact=TRUE)
    request <- list(law=z$law,d=z$record$d,n=as.integer(n),squared=squared)
    out <- tryCatch(native_rad_draw(request),error=native_failure)
    if (length(out)!=n || any(!is.finite(out)) || any(out<.Machine$double.xmin))
        .bad("Unusable sample. The RNG may have advanced.","ENGINE")
    .model_result(out,FALSE,z$record,z$conversion)
}
