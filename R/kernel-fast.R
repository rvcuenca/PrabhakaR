prabhakar_cm <- function(x, alpha, beta, gamma, ..., log=FALSE, tol="1e-12",
                         precision="double", diagnostics=FALSE, control=NULL) {
    if (missing(x) || missing(alpha) || missing(beta) || missing(gamma))
        .bad("Supply x, alpha, beta and gamma.")
    # Call the native evaluator once on the ordinary double path. It declines
    # to handle dots forwarding, unsupported syntax and non-default precision.
    # A NULL also triggers the portable fallback for unresolved inputs.
    if (!...length()) {
        result <- .Call(`_PrabhakaR_native_cm`,sys.call(),x,alpha,beta,gamma,
                        tol,log,diagnostics,precision,control)
        if (!is.null(result)) {
            if (diagnostics) {
                v <- result$value
                labels <- if (length(x)==length(v)) names(x)
                result <- evaluation_table(v,result$abs_error,labels)
                zero <- which(result$value==0)
                if (length(zero))
                    attr(result,if(log) "log_zero_indices" else "rounded_zero") <- zero
            } else if (any(result==0)) {
                attr(result,if(log) "log_zero_indices" else "rounded_zero") <- which(result==0)
            }
            return(result)
        }
    }
    .args(match.call(definition=function(...) NULL, call=sys.call()),
          names(formals(prabhakar_cm)),...length(), 4L,
          c(log=missing(log), tol=missing(tol), precision=missing(precision), diagnostics=missing(diagnostics), control=missing(control)))
    .flag(log,"log")
    .flag(diagnostics,"diagnostics")
    precision <- .choice(precision,.precision_modes,"precision")
    if (!all(vapply(list(x,alpha,beta,gamma,tol),.exact,logical(1))))
        .bad("Use real numbers or exact decimal and rational strings.")
    if (!is.null(control)) .check_control_fields(control)
    z <- evaluate_prabhakar(x,alpha,beta,gamma,log=log,tol=tol,
             precision=precision,diagnostics=diagnostics,control=control)
    v <- if (diagnostics) z$value else z
    zero <- which(v==0)
    if (length(zero) && !log) attr(z,"rounded_zero") <- zero
    if (length(zero) && log) attr(z,"log_zero_indices") <- zero
    z
}
