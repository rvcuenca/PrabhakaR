# Probability arguments pass to the native engine on their input scale.
# In particular, do not form exp(p), 1-p or q^2 in R.
pPNrad <- function(q, model, ..., squared=FALSE, lower.tail=TRUE, log.p=FALSE,
                   tol="1e-12", precision="double", diagnostics=FALSE, control=NULL) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(pPNrad)),...length(),2L,
          c(squared=missing(squared), lower.tail=missing(lower.tail),
            log.p=missing(log.p), tol=missing(tol), precision=missing(precision),
            diagnostics=missing(diagnostics), control=missing(control)))
    if (missing(q) || missing(model)) .bad("Supply q and model.")
    .radial_prob(q,model,squared,lower.tail,log.p,tol,precision,diagnostics,
                 control,inverse=FALSE)
}

qPNrad <- function(p, model, ..., squared=FALSE, lower.tail=TRUE, log.p=FALSE,
                   tol="1e-12", precision="auto", diagnostics=FALSE, control=NULL) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(qPNrad)),...length(),2L,
          c(squared=missing(squared), lower.tail=missing(lower.tail),
            log.p=missing(log.p), tol=missing(tol), precision=missing(precision),
            diagnostics=missing(diagnostics), control=missing(control)))
    if (missing(p) || missing(model)) .bad("Supply p and model.")
    .radial_prob(p,model,squared,lower.tail,log.p,tol,precision,diagnostics,
                 control,inverse=TRUE)
}

pPN1 <- function(q, model, ..., lower.tail=TRUE, log.p=FALSE,
                   tol="1e-12", precision="double", diagnostics=FALSE, control=NULL) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(pPN1)),...length(),2L,
          c(lower.tail=missing(lower.tail),
            log.p=missing(log.p), tol=missing(tol), precision=missing(precision),
            diagnostics=missing(diagnostics), control=missing(control)))
    if (missing(q) || missing(model)) .bad("Supply q and model.")
    .radial_prob(q,model,FALSE,lower.tail,log.p,tol,precision,diagnostics,
                 control,univariate=TRUE,inverse=FALSE)
}

qPN1 <- function(p, model, ..., lower.tail=TRUE, log.p=FALSE,
                   tol="1e-12", precision="auto", diagnostics=FALSE, control=NULL) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(qPN1)),...length(),2L,
          c(lower.tail=missing(lower.tail),
            log.p=missing(log.p), tol=missing(tol), precision=missing(precision),
            diagnostics=missing(diagnostics), control=missing(control)))
    if (missing(p) || missing(model)) .bad("Supply p and model.")
    .radial_prob(p,model,FALSE,lower.tail,log.p,tol,precision,diagnostics,
                 control,univariate=TRUE,inverse=TRUE)
}

.radial_prob <- function(x, model, squared, lower, logp, tol, precision,
                         diagnostics, control, inverse, univariate=FALSE) {
    .flag(squared,"squared")
    .flag(lower,"lower.tail")
    .flag(logp,"log.p")
    .flag(diagnostics,"diagnostics")
    precision <- .choice(precision,.precision_modes,"precision")
    if (!pcm_exact_vector(x) || length(tol)!=1L || !.exact(tol))
        .bad("Use a vector of arguments and one positive tolerance.")
    .batch_budget(x,tol,"Probability")
    if (anyNA(x)) .bad("Missing values and NaN are not allowed.")
    if (inverse && !is.character(x)) {
        if (logp && any(x>0)) .bad("Log probabilities must be nonpositive.")
        if (!logp && (any(x<0) || any(x>1))) .bad("Probabilities must lie in [0,1].")
    }
    limits <- .batch_limits(control)
    z <- .resolve(model,compact=TRUE)
    request <- .batch_spec(precision,limits,law=z$law,d=z$record$d,x=x,
                           squared=squared,lower=lower,log=logp,inverse=inverse,tol=tol)
    if (univariate) {
        if (z$record$d!=1L) .bad("A univariate model with d = 1 is required.")
        request$location <- as.double(z$record$mu)
        request$scatter <- as.double(z$record$Omega)
    }
    a <- tryCatch(native_rad_prob(request),error=native_failure)
    why <- .batch_reason(a$why)
    if (diagnostics) {
        n <- length(x)
        inputs <- list(q=unname(x),squared=rep(unname(squared),n),
                       lower.tail=rep(unname(lower),n),log.p=rep(unname(logp),n))
        if (univariate) inputs$squared <- NULL
        if (inverse) names(inputs)[1L] <- "p"
    } else inputs <- NULL
    .batch_result(a,precision,diagnostics,z$record,names(x),inputs,why,
        iterations=TRUE,zeros=if(inverse)"none" else if(logp)"log" else "linear")
}
