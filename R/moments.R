# Convert only certified dyadic payloads. Check the stored values again
# after S4 assignment (including mixed double/MPFR batches).
.moment_mp <- function(x, text, bits) {
    answer <- Rmpfr::mpfr(x,53L)
    ix <- which(!is.na(text))
    if(length(ix)) {
        for (i in split(ix,bits[ix])) {
            exact <- gmp::as.bigq(text[i])
            answer[i] <- Rmpfr::mpfr(exact, bits[i[1L]])
            # An exact zero (including a zero error bound) has no ordinary
            # exponent. Verify every stored entry via the zero-safe converter.
            if (!isTRUE(all(.pcm_mpfr_as_bigq(answer[i])==exact)))
                .bad("Moment readback failed.", "UNRESOLVED")
        }
    }
    answer
}

momentPN <- function(order, model, ..., target, log=FALSE, tol="1e-12",
                     precision="double", diagnostics=FALSE, control=NULL) {
    .args(match.call(definition=function(...) NULL, call=sys.call()),
          names(formals(momentPN)), ...length(), 2L,
          c(target=missing(target), log=missing(log), tol=missing(tol), precision=missing(precision), diagnostics=missing(diagnostics), control=missing(control)))
    if (missing(order) || missing(model) || missing(target))
        .bad("Supply order, model and an explicit target.")
    target <- .choice(target,c("S","T","R","R2"),"moment target")
    precision <- .choice(precision,.precision_modes,"precision")
    .flag(log,"log")
    .flag(diagnostics,"diagnostics")
    if (!.exact(order) || !.exact(tol) || length(tol)!=1L)
        .bad("Use finite orders and a scalar tolerance, as numbers or exact text.")
    .batch_budget(order,tol,"Order")
    limits <- .batch_limits(control)
    z <- .resolve(model, compact=TRUE)
    spec <- .batch_spec(precision,limits,law=z$law,d=z$record$d,order=order,
                        target=target,log=log,tol=tol)
    a <- tryCatch(native_moments(spec),error=native_failure)
    why <- .batch_reason(a$why,
        "Precision or representation limit. Try log output, MPFR or more bits.",
        "Outside the open moment domain.")
    n <- length(order)
    .batch_result(a,precision,diagnostics,z$record,names(order),
        list(order=unname(order),target=rep(target,n),log=rep(unname(log),n)),
        why,moments=TRUE,zeros=if(log)"log" else "none")
}
