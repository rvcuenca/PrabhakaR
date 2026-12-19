.density <- function(x,z,log,tol,diagnostics,method) {
    X <- .rows(x,z$m$d,z$record$variables)
    out <- if (method=="row_nll")
        .pnd_row_log(X,z$m$mu,z$m$Omega,z$law,tol,diagnostics,NULL,recover=TRUE)
    else .pnd_unified_density(X,z$m$mu,z$m$Omega,z$law,tol,log,diagnostics,NULL,recover=log)
    v <- if (diagnostics) out$value else out
    if (length(v)!=nrow(X) || anyNA(v)) .bad("Invalid density result.","ENGINE")
    if (log && any(v==0)) attr(out,"log_zero_indices") <- which(v==0)
    if (!log && any(v==0)) {
        zero <- which(v==0 & rowSums(!is.finite(X))==0)
        if (length(zero)) attr(out,"rounded_zero") <- zero
    }
    .model_result(out,diagnostics,z$record,z$conversion)
}
dPN <- function(x, model, ..., log=FALSE, tol="1e-12", diagnostics=FALSE,
                method="density") {
    .args(match.call(definition=function(...) NULL, call=sys.call()),
          names(formals(dPN)),...length(), 2L,
          c(log=missing(log), tol=missing(tol), diagnostics=missing(diagnostics), method=missing(method)))
    if (missing(x) || missing(model)) .bad("Supply x and model.")
    .flag(log,"log")
    .flag(diagnostics,"diagnostics")
    method <- .choice(method,c("density","row_nll"),"density method")
    if (method=="row_nll" && !log) .bad("row_nll requires log = TRUE.")
    if (!missing(tol) && !identical(tol,"1e-12")) .tol(tol)
    z <- if (!diagnostics) native_direct(model,FALSE)
    if (is.null(z)) z <- .resolve(model, compact=TRUE)
    .density(x,z,log,tol,diagnostics,method)
}
rPN <- function(n, model, ..., return_log_density=FALSE, tol="1e-12") {
    .args(match.call(definition=function(...) NULL, call=sys.call()),
          names(formals(rPN)),...length(), 2L,
          c(return_log_density=missing(return_log_density), tol=missing(tol)))
    if (missing(n) || missing(model)) .bad("Supply n and model.")
    .flag(return_log_density,"return_log_density")
    .check_draw_count(n)
    if (!missing(tol) && !identical(tol,"1e-12")) .tol(tol)
    z <- if (!return_log_density) native_direct(model,n>0)
    if (is.null(z)) z <- .resolve(model, compact=TRUE, draw=n>0)
    if (n*z$m$d > 1e7) .bad("At most ten million entries per call.")
    law <- z$law
    x <- tryCatch(native_unified_sample(as.integer(n),NULL,z$m$mu,z$m$Omega,
                        law$family,law$a,law$alpha,law$delta,law$weight),
                  error=native_failure)
    if (!identical(dim(x),c(as.integer(n),z$m$d)) || any(!is.finite(x)))
        .bad("Unusable sample. The RNG may have advanced.","ENGINE")
    if (!is.null(z$record$variables)) colnames(x) <- z$record$variables
    if (z$conversion$status!="native") {
        attr(x,"conversion") <- z$conversion
        attr(x,"model") <- z$record
    }
    if (!return_log_density) return(x)
    score <- tryCatch(.density(x,z,TRUE,tol,TRUE,"density"), error=identity)
    failed <- inherits(score,"error")
    list(x=x,model=z$record,conversion=z$conversion,
         score_status=if (failed) "unavailable" else "complete",
         reason=if (failed) conditionMessage(score) else NULL,
         log_density=if (failed) NULL else score$value,
         abs_error=if (failed) NULL else score$abs_error)
}
