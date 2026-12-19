# Each operation appends an immutable batch replayed under its own method.
interiorJointPN <- function(x,certificate,...,steps=4096L,gap_cap=0.01,
                            fair=FALSE,seconds=600,reciprocal=FALSE,stationary=FALSE) {
    start <- proc.time()[["elapsed"]]
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(interiorJointPN)),...length(),2L,
          c(steps=missing(steps),gap_cap=missing(gap_cap),
            fair=missing(fair),seconds=missing(seconds),reciprocal=missing(reciprocal),
            stationary=missing(stationary)))
    .flag(reciprocal,"reciprocal")
    .flag(stationary,"stationary")
    mode <- if(stationary)4L else if(reciprocal)3L else 2L
    .ordinary_batch(x,certificate,steps,gap_cap,fair,seconds,start,mode)
}

# Keep an explicit selector for replay. The tree stores a method per
# batch so a mixed history can be reconstructed with the original kernels.
.c38_interior <- function(x,certificate,...)
    interiorJointPN(x,certificate,...,stationary=TRUE)

.c36_interior <- function(x,certificate,...,steps=4096L,gap_cap=0.01,
                            fair=FALSE,seconds=600) {
    start <- proc.time()[["elapsed"]]
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(.c36_interior)),...length(),2L,
          c(steps=missing(steps),gap_cap=missing(gap_cap),
            fair=missing(fair),seconds=missing(seconds)))
    .ordinary_batch(x,certificate,steps,gap_cap,fair,seconds,start,3L)
}

# The native selector is 1 for acceleration and 2, 3 or 4 for the
# successive interior methods. Only acceleration can change the incumbent.
.ordinary_batch <- function(x,certificate,steps,gap_cap,fair,seconds,start,mode,
                            polish=FALSE,trials=0L) {
    cfg <- .tree_begin(x,certificate,seconds)
    z <- cfg$tree
    price <- mode==1L
    if (price) .flag(polish,"polish")
    .flag(fair,"fair")
    fair <- unname(fair)
    steps <- .fitpn_count(steps,"steps",100000L)
    if (price) {
        polish <- unname(polish)
        trials <- .fitpn_count(trials,"trials",128L)
        if (!polish && !steps) .bad("Enable polishing or use positive steps.")
        if (!polish) trials <- 0L
    } else if (!steps) .bad("Use a positive step budget.")
    gap_cap <- z$control$gap_cap <- .tree_cap(gap_cap,z$control$gap_cap)
    if (price && polish) {
        p <- .pn30_price(cfg$X,z,.tree_time(start,cfg$seconds),trials)
        z$proof$polish <- c(z$proof$polish,list(p))
        z$model <- p$model
        z$upper <- p$upper
        z <- .tree_update(z)
    }
    if (steps) z <- .tree_advance(z,"ordinary",steps,fair,.tree_time(start,cfg$seconds),
                                  gap_cap,mode)
    method <- c("accelerate","interior","interior36","interior38")[[mode]]
    batch <- list(method=method,steps=steps,gap_cap=gap_cap)
    if (price) batch <- c(batch,list(polish=polish,trials=trials))
    batch$fair <- fair
    .tree_commit(z,certificate,batch,start,cfg$seconds,fixed_upper=!price)
}
