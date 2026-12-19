# Domain endpoints are strings throughout. A positive shape can be outside
# binary64 or differ from a threshold by less than one binary64 ulp.
.model_domains <- function(law, d) {
    normal <- law$family == "gaussian"
    if (!normal) a <- gmp::as.bigq(law$a)
    lower <- if (normal) "-Inf" else as.character(-a)
    target <- c("S","T","R","R2")
    data.frame(target=target,
               lower=c(lower, lower, as.character(-d),
                       as.character(-gmp::as.bigq(d,2L))),
               upper=c("Inf", "Inf", if (normal) c("Inf","Inf") else
                       as.character(c(2L*a,a))),
               lower_closed=FALSE, upper_closed=FALSE, row.names=target)
}

# Keep the same adaptive order and checked fractional display as a fit.
# Use the reduced shape: the active input can be exact decimal/rational text.
.model_statistical <- function(z, eta, info=.pnd_shape_info(z$law)) {
    if (is.null(eta)) {
        if (z$law$family == "gaussian") eta <- 1 else {
            nu_q <- 2L * gmp::as.bigq(z$law$a)
            nu <- .pnd_stat_display(nu_q)
            eta <- .adaptive_eta(nu)
            if (!is.finite(nu) || eta <= 0)
                return(list(status="unresolved", nu_exact=as.character(nu_q),
                    reason="Adaptive eta or nu is outside the positive binary64 range."))
        }
    }
    # .resolve has already checked the entire record, including Omega.
    # Only the exact canonical shape is needed in addition to those fields.
    m <- z$m
    if (!inherits(m,"pnd_model")) m$abc <- info$abc
    .fit_statistical(m, eta)
}

.summary_order <- function(call, extras, eta, absent) {
    .args(call, c("object","eta"), extras, 1L, c(eta=absent))
    if (!is.null(eta) && (!.finite_scalar(eta) || eta<=0)) .bad("Invalid fractional order.")
}

summary.PN_model <- function(object, ..., eta=NULL) {
    .summary_order(match.call(definition=function(...) NULL,call=sys.call()),
                   ...length(), eta, missing(eta))
    if (!identical(class(object),"PN_model")) .bad("Supply an intact PN_model.")
    z <- .resolve(object, compact=TRUE)
    m <- z$record
    info <- .pnd_shape_info(z$law)
    statistical <- tryCatch(.model_statistical(z, eta, info),
        error=function(e) list(status="unresolved", reason=conditionMessage(e)))
    list(schema=m$schema, engine=m$engine, d=m$d, variables=m$variables,
         family=m$family, shape=m$shape, mu=m$mu, Omega=m$Omega,
         scatter_convention=info$scatter_convention,
         moment_domains=.model_domains(z$law,m$d),
         mean_exists=info$mean_exists, mean=if (info$mean_exists) m$mu,
         covariance_exists=info$covariance_exists,
         covariance_formula=if (info$covariance_exists) "E[T^(-1)] * Omega",
         statistical=statistical, adaptive=is.null(eta), conversion=z$conversion,
         scope="Represented native law. Fractional summaries are numerical displays.")
}
