# Preserve all numerical state across the schema-3 upgrade. Model tags occur
# both on the record and in the redundant check used by the model parser.
.tree_current <- function(z) {
    if (identical(z$engine,.model_tag)) return(z)
    tag <- .model_tag
    update <- function(m) {
        if (!identical(m$engine,z$engine) || !identical(m$check$engine,z$engine))
            .bad("Inconsistent legacy model versions.")
        m$engine <- m$check$engine <- tag
        m
    }
    z$model <- update(z$model)
    for (f in c("student","beta","linked"))
        z$proof[[f]]$model <- update(z$proof[[f]]$model)
    if (length(z$proof[["polish"]])) {
        for (i in seq_along(z$proof$polish))
            z$proof$polish[[i]]$model <- update(z$proof$polish[[i]]$model)
    }
    z$engine <- tag
    z
}

accelerateJointPN <- function(x,certificate,...,steps=2048L,gap_cap=0.01,
                              polish=TRUE,trials=2L,fair=FALSE,seconds=180) {
    start <- proc.time()[["elapsed"]]
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(accelerateJointPN)),...length(),2L,
          c(steps=missing(steps),gap_cap=missing(gap_cap),polish=missing(polish),
            trials=missing(trials),fair=missing(fair),seconds=missing(seconds)))
    .ordinary_batch(x,certificate,steps,gap_cap,fair,seconds,start,1L,polish,trials)
}
