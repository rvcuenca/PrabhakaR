# Keep the original active input instead of a recomputed coefficient view.
pn_model <- function(spec, ...) {
    .args(match.call(definition=function(...) NULL, call=sys.call()),
          "spec", ...length(), 1L)
    if (missing(spec)) .bad("Supply a model specification or PN_model.")
    .resolve(spec, compact=TRUE)$record
}

.record <- function(m, vars, conversion, engine) {
    x <- list(schema=1L, engine=engine, d=m$d,
              variables=vars, family=m$family, mu=m$mu, Omega=m$Omega,
              shape=m$input$shape,conversion=conversion)
    x$check <- x
    structure(x, class="PN_model")
}
# Serialized compatibility identifiers are independent of the package version.
.model_tags <- paste0("PrabhakaR-0.2.0.", 9000:9031)
.tree_tags <- paste0("PrabhakaR-0.2.0.", 9029:9031)
.model_tag <- .model_tags[[length(.model_tags)]]
.valid_tag <- function(tag, supported) {
    is.character(tag) && length(tag) == 1L && is.null(attributes(tag)) &&
        tag %in% supported
}

.resolve <- function(model, compact=FALSE, draw=FALSE) {
    engine <- .model_tag
    law <- NULL
    screened <- FALSE
    stored <- identical(class(model),"PN_model")
    if (stored) {
        if (!is.list(model)) .bad("Invalid model record.")
        raw <- unclass(model)
        if (!identical(names(raw),c("schema","engine","d","variables","family",
                                    "mu","Omega","shape","conversion","check")) ||
            !identical(raw$schema,1L) ||
            !.valid_tag(raw$engine,.model_tags) ||
            !identical(raw$check,raw[1:9]))
            .bad("Unsupported or changed model record.")
        # A matching copy alone does not establish usable metadata. Check it
        # before a sampler can consume any part of the random stream.
        receipt <- raw[["conversion"]]
        if (typeof(receipt)!="list" || !"status" %in% .fields(receipt) ||
            !.valid_tag(receipt[["status"]],c("native","numerical","projected")))
            .bad("Invalid model conversion status.")
        engine <- raw$engine
        model <- raw[c("mu","Omega","family","shape")]
    }
    if (!is.list(model)) .bad("Supply a law specification or fit$model.")
    keys <- .fields(model)
    native <- "family" %in% keys
    required <- if (native) c("mu","Omega","family") else
        c("mu","C_eta","nu","kappa_eta","D_eta")
    optional <- if (native) "shape" else "eta"
    if (!all(required %in% keys) || !all(keys %in% c(required,optional)))
        .bad("Use a single complete model specification with exact field names.")
    mu <- model[["mu"]]
    if (!.num(mu) || !is.null(dim(mu)) || any(!is.finite(mu)) ||
        !length(mu) || length(mu)>64L) .bad("Invalid location.")
    S <- model[[if(native) "Omega" else "C_eta"]]
    tag <- attr(S,"pnd_scatter",exact=TRUE)
    if (!is.null(tag) && (!native || !identical(tag,"omega")))
        .bad("Scatter convention mismatch.")
    if (!.num(S)) .bad("Expected numeric geometry.")
    if (length(S)==1L && is.null(dim(S))) {
        # Preserve the single axis label on both axes before the shared
        # coordinate check. matrix() alone silently discards this name.
        label <- .labels(names(S))
        S <- matrix(unname(S),1L,1L,dimnames=if (!is.null(label)) list(label,label))
    }
    if (!is.matrix(S) || !identical(dim(S),rep(length(mu),2L)) ||
        any(!is.finite(S)) || any(S!=t(S))) .bad("Check matrix dimension and symmetry.")
    if (any(diag(S)<=0)) .bad("Expected positive definite scatter.")
    vars <- if (!is.null(names(mu)) || !is.null(dimnames(S)))
        .labels(names(mu),rownames(S),colnames(S))
    # Older records could retain non-name attributes on their coordinate
    # labels. Require exactly the old labels on every supplied axis before
    # preserving any such attributes. The coordinate check above still runs.
    if (stored && !identical(vars,raw$variables) &&
        engine %in% c("PrabhakaR-0.2.0.9000","PrabhakaR-0.2.0.9001")) {
        axes <- Filter(Negate(is.null), list(names(mu),rownames(S),colnames(S)))
        if (length(axes) && all(vapply(axes, function(x)
            identical(unname(x),raw$variables), logical(1L))))
            vars <- raw$variables
    }
    if (native) {
        family <- .choice(model[["family"]],.families,"family")
        s <- .shape(model[["shape"]],family)
        if (compact) {
            # Exact native reduction for numeric vectors. Text, including
            # mixed lists, retains the original exact parser and its budgets.
            id <- family
            values <- NULL
            if (!is.null(s)) {
                if (.num(s)) {
                    id <- .shape_chart_id(family,names(s))
                    values <- s[.shape_keys[[id]]]
                } else id <- "parsed"
            }
            if (draw) .draw_scale(mu,S)
            law <- tryCatch(native_prepare(mu,S,draw,id,values),error=native_failure)
        }
        if (is.null(law)) {
            m <- pnd_model(shape=s, family=family,location=mu,scatter=S)
        } else {
            if (id=="parsed") law <- .pnd_unified_shape(s,family)
            screened <- draw
            if (!is.null(tag)) attr(S,"pnd_scatter") <- NULL
            m <- list(family=family,d=length(mu),mu=mu,Omega=S,input=list(shape=s))
        }
        conversion <- if (stored) raw$conversion else list(status="native", scope="Represented native law")
    } else {
        z <- .pn_stat_resolve(mu,S,model[["nu"]],model[["kappa_eta"]],
                             model[["D_eta"]],model[["eta"]])
        m <- z$model
        conversion <- z$conversion
        conversion$requested <- model
    }
    if (draw && !screened) .draw_guard(m)
    if (compact && is.null(law)) law <- .pnd_unified_shape(m$input$shape,m$family)
    record <- .record(m,vars,conversion,engine)
    if (stored && !identical(unclass(record),raw)) .bad("Inconsistent model record.")
    list(m=m,record=record,conversion=conversion,law=law)
}

print.PN_model <- function(x,...) {
    if (...length()) .bad("Unsupported model print option.")
    m <- .resolve(x, compact=TRUE)$record
    cat("PN ",m$family," | d = ",m$d," | mean-one precision\n",sep="")
    if (!is.null(m$shape)) print(m$shape)
    print(m$mu)
    print(m$Omega)
    invisible(x)
}

# Even when every marginal has ample resolution, rounding a vector to
# binary64 may destroy its small contrasts. Evaluate the entire matrix
# inequality over the exact represented dyadics, including mu^2. Do not
# claim an error bound on a random sample from this screening rule.
.screen_failure <- function() .bad(paste(
        "Location can erase variation or scatter can lose contrast resolution.",
        "Center the model or simulate in better-conditioned coordinates."),
        "REPRESENTATION_LIMIT")
.draw_scale <- function(mu,S) {
    if (any(abs(mu)*.Machine$double.eps >= sqrt(diag(S)))) .screen_failure()
}
.draw_guard <- function(m) {
    .draw_scale(m$mu,m$Omega)
    d <- m$d
    Q <- gmp::as.bigq
    A <- Q(m$Omega)
    buffer <- Q(unname(m$mu))^2L * Q(2L)^(-104L) +
        Q(unname(diag(m$Omega))) * d * Q(2L)^(-84L)
    for (j in seq_len(d)) A[j,j] <- A[j,j] - buffer[j]
    if (is.null(.fg_gmp_factor(A))) .screen_failure()
    invisible(NULL)
}
