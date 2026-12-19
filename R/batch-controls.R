.families <- c("gaussian","student","linked","beta","ordinary")
# Shared numerical inputs for geometry, probability, density and precision
# batches. The standalone CM evaluator has its own precision schedule.
.batch_defaults <- list(precision_start=128L, precision_step=128L,
                        precision_max=2048L, max_seconds=35)
.check_control_fields <- function(control) {
    if (!is.list(control) || !all(.fields(control) %in% names(.batch_defaults)) ||
        !all(vapply(control,.finite_scalar,logical(1))))
        .bad("Use named numerical resource limits.")
}
.batch_limits <- function(control) {
    if (is.null(control)) return(.batch_defaults)
    .check_control_fields(control)
    limits <- .batch_defaults
    limits[names(control)] <- control
    tryCatch(pcm_limits(limits), error=function(e) .bad(conditionMessage(e)))
}

# Promote both displayed quantities as a unit. The native state (including
# divergence or refusal) remains the caller's responsibility.
.batch_values <- function(a, precision, diagnostics) {
    if (precision!="mpfr" && !any(!is.na(a$mp_value))) return(a)
    a$value <- .moment_mp(a$value,a$mp_value,a$bits)
    if (diagnostics) a$error <- .moment_mp(a$error,a$mp_error,a$bits)
    a
}

.precision_modes <- c("double","mpfr","auto")
# Pass exact tokens unchanged. Each caller has already checked types,
# missing values (except in probability batches) and tolerance length.
.batch_budget <- function(x,tol,kind) {
    if (length(x)>1000000L ||
        (is.character(x) && any(nchar(x,type="bytes")>392L,na.rm=TRUE)) ||
        (is.character(tol) && nchar(tol,type="bytes")>392L))
        .bad(paste(kind,"batch or text exceeds the input budget."),"RESOURCE_EXHAUSTED")
}
.batch_spec <- function(precision,limits,...) {
    list(...,mode=match(precision,.precision_modes)-1L,
         start=limits$precision_start,step=limits$precision_step,
         cap=limits$precision_max,seconds=limits$max_seconds)
}
.kernel_limit <- "Precision, representation or kernel enclosure limit."
.batch_reason <- function(code,limit="Precision, representation or enclosure limit.",
                          domain=NA_character_)
    c(NA_character_,limit,domain,"Soft time budget exhausted.")[1L+code]

# The fast path may omit the record on native, non-diagnostic calls.
.model_result <- function(out,diagnostics,record,conversion=record$conversion) {
    if (diagnostics || conversion$status!="native") {
        attr(out,"model") <- record
        attr(out,"conversion") <- conversion
    }
    out
}

# Preserve the input columns and their order. Only moment routines may
# label a divergent value. A failed enclosure is never a divergent moment.
.batch_result <- function(a, precision, diagnostics, record, labels, inputs,
                          reason, moments=FALSE, iterations=FALSE,
                          zeros="none") {
    bad <- which(if (moments) a$state==2L else a$state!=0L)
    if (!diagnostics && length(bad))
        pcm_abort("UNRESOLVED",reason[bad[1L]],bad[1L])
    output <- .batch_values(a,precision,diagnostics)
    value <- output$value
    if (diagnostics) {
        cols <- c(inputs,list(value=value,abs_error=output$error))
        if (moments) cols$exists <- a$state!=1L
        cols$status <- if (moments)
            c("certified","divergent","unresolved")[1L+a$state]
        else c("certified","unresolved")[1L+(a$state!=0L)]
        cols$reason <- reason
        cols$precision_bits <- a$bits
        if (iterations) cols$iterations <- a$iterations
        if (!is.null(labels)) cols$label <- labels
        out <- structure(cols,row.names=.set_row_names(length(value)),
                         class=c("prabhakar_evaluation","data.frame"))
    } else {
        out <- value
        if (!is.null(labels)) names(out) <- labels
    }
    if (zeros!="none") {
        idx <- if (zeros=="log") which(value==0) else which(a$value==0 & a$error>0)
        if (length(idx))
            attr(out,if (zeros=="log") "log_zero_indices" else "rounded_zero") <- unname(idx)
    }
    .model_result(out,diagnostics,record)
}
