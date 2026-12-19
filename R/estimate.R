# Rule E retains active shapes and an explicit pilot route. Its statistical
# summaries are derived views and never substitute for a fitted model.
estimatePN <- function(x, ..., family="auto") {
    .args(match.call(definition=function(...) NULL, call=sys.call()),
          names(formals(estimatePN)),...length(), 1L,
          c(family=missing(family)))
    if (missing(x)) .bad("Supply the observations.")
    family <- .choice(family,c("auto",.families),"family restriction")
    X <- .rows(x,finite=TRUE)
    variables <- .labels(colnames(X))
    d <- ncol(X)
    n <- nrow(X)
    if (n<max(12L,d+2L)) .bad("Require at least max(12,d+2) rows.")
    f <- tryCatch(.pn_fit(X,family),
                  error=function(e) .bad(conditionMessage(e),"FIT_REFUSED"))
    mu <- f$mu
    names(mu) <- variables
    O <- f$Omega
    if (!is.null(variables)) dimnames(O) <- list(variables,variables)
    spec <- list(family=f$family,mu=mu,Omega=O)
    if (f$family!="gaussian") spec$shape <- f$xi
    # A resolved law can still fail the pre-draw resolution screen.
    z <- tryCatch(.resolve(spec,compact=TRUE,draw=TRUE),error=identity)
    replay <- !inherits(z,"error")
    route <- f$method
    eligible <- .pn_eligible(n,d,family)
    why <- if (route=="student_rescue") "diffuse_radii" else if (route=="calibrated")
        "calibrated" else if (family=="gaussian")
        "specified_gaussian" else if (!eligible) "outside_calibration_design" else
        "outside_calibration_output"
    out <- list(status=if(replay) "point" else "model_unavailable",
        replayable=replay,model=if(replay) z$record else NULL,
        replay_issue=if(!replay) conditionMessage(z) else NULL,
        point=if (!replay) spec else NULL, rule="E",engine="PNrecover-0.2.0.9002",
        calibration="PNrecover-0.2.0.9002/embedded",role="experimental point",
        family=f$family,assumed=family,identification=if(family=="auto")
            "unconfirmed" else "specified", n=n,d=d,variables=variables,
        route=route,route_reason=why,calibration_eligible=eligible,
        shape_limited=f$diagnostic$shape_limited,
        dimension_caution=f$diagnostic$dimension_caution,
        expansion=f$diagnostic$expansion,score_status=f$scoring$status,
        score_rows=f$scoring$nonzero,
        inference="not assessed",global_optimality="not assessed")
    if (route=="student_rescue") {
        out$engine <- paste0(.model_tag,"/student_rescue")
        out$calibration <- "none"
        out$tail_caution <- TRUE
        out$rescue <- f$diagnostic$rescue
    }
    if (isTRUE(f$tail_extreme)) out$tail_caution <- TRUE
    out$check <- .pn_fit_fields(out)
    structure(out,class="PN_fit")
}

# Detect accidental edits to the law and its interpretation. The inactive
# point slot is never consulted when a reusable fitted model is available.
.pn_fit_fields <- function(x) {
    raw <- unclass(x)
    raw[["check"]] <- NULL
    if (isTRUE(raw[["replayable"]])) raw[["point"]] <- NULL
    raw
}

.pn_validate_fit <- function(x) {
    if (!identical(class(x),"PN_fit") || !is.list(x) || anyDuplicated(names(x)) ||
        !identical(x[["check"]],.pn_fit_fields(x)))
        .bad("Inconsistent fitted record.")
    if (!isTRUE(x$replayable)) return(NULL)
    z <- .resolve(x$model,compact=TRUE)
    m <- z$record
    if (!identical(m$family,x$family) || !identical(m$d,x$d) ||
        !identical(m$variables,.labels(x$variables))) .bad("Inconsistent fitted record.")
    z
}

coef.PN_fit <- function(object,...) {
    if (...length()) .bad("No coefficient options. Use summary for statistical coordinates.")
    z <- .pn_validate_fit(object)
    if (is.null(z)) .bad("Model unavailable.","REPLAY")
    z$record
}

print.PN_fit <- function(x,...) {
    if (...length()) .bad("Unsupported print option.")
    .pn_validate_fit(x)
    why <- switch(x$route_reason,
        calibrated="",
        diffuse_radii=" (extreme radial spread)",
        specified_gaussian=" (Gaussian specified)",
        outside_calibration_design=" (outside calibration design)",
        outside_calibration_output=" (prediction outside calibration range)")
    cat("Experimental PN rule E | n = ",x$n,", d = ",x$d,
        "\nPilot ",x$route,why,
        "\nRepresentative ",x$family," | family ",x$identification,"\n",sep="")
    if (isTRUE(x$tail_caution)) {
        cat("Extreme radial spread detected. Treat location, scatter and shape as provisional.\n")
        if (isTRUE(x$rescue$automatic_restriction))
            cat("Automatic search restricted to a Student working model. Family unconfirmed.\n")
        if (!is.null(x$rescue) && !isTRUE(x$rescue$converged))
            cat("Update tolerance not reached within the pilot budget.\n")
    }
    if (x$n<96L && x$assumed %in% c("auto","student"))
        cat("Small samples with very heavy tails can give extreme scatter errors even when fitting succeeds.\n")
    if (isTRUE(x$expansion$trigger))
        cat("Support check triggered. Initial family ",x$expansion$initial_family,".\n",sep="")
    if (isTRUE(x$shape_limited)) cat("Weak shape information under regularization.\n")
    if (isTRUE(x$dimension_caution)) cat("Small sample relative to dimension.\n")
    if (!x$replayable) cat("Model unavailable. ",x$replay_issue,"\n",sep="")
    cat("No family test, uncertainty assessment or global optimality claim.\n")
    invisible(x)
}

summary.PN_fit <- function(object,...,eta=NULL) {
    .summary_order(match.call(definition=function(...) NULL,call=sys.call()),
                   ...length(), eta, missing(eta))
    law <- .pn_validate_fit(object)
    if (is.null(law))
        return(structure(list(fit=object,statistical=list(status="unavailable",
            reason=object$replay_issue),adaptive=is.null(eta),
            scope="Fitted point has no reusable model"),class="PN_summary"))
    adaptive <- is.null(eta)
    z <- tryCatch(.model_statistical(law,eta),
                  error=function(e) list(status="unresolved",reason=conditionMessage(e)))
    structure(list(fit=object,statistical=z,adaptive=adaptive,
                   scope="Summaries of fitted representative only"),class="PN_summary")
}

print.PN_summary <- function(x,...) {
    if (...length()) .bad("Unsupported summary option.")
    print(x$fit)
    cat(x$scope,"\n")
    print(x$statistical)
    invisible(x)
}

# Protect the forward display as well as the inverse. Exact proportionality
# is checked against the represented multiplier, not a true moment oracle.
.fit_statistical <- function(m, eta) {
    z <- .pnd_statistical_resolved(m, eta)
    if (m$family == "gaussian" || is.null(z$C_eta)) return(z)
    problem <- tryCatch({
        unit <- pnd_model(shape=m$input$shape, family=m$family)
        factor <- .pnd_statistical_resolved(unit, eta)$C_eta
        if (is.null(factor)) stop("Unresolved dispersion multiplier.")
        target <- flint::fmpq(unname(m$Omega)) * flint::fmpq(factor[1L])
        .geometry_squared(target, flint::fmpq(unname(z$C_eta)))
        NULL
    }, error=conditionMessage)
    if (!is.null(problem)) {
        z$status <- "unresolved"
        z$reason <- paste("Displayed dispersion geometry.", problem)
        z["C_eta"] <- list(NULL)
    }
    z
}
