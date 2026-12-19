library(PrabhakaR)
local({
    queue <- utils::getFromNamespace(".completion_queue","PrabhakaR")
    commit <- utils::getFromNamespace(".completion_commit","PrabhakaR")
    digest <- utils::getFromNamespace(".tree_digest","PrabhakaR")
    Q <- gmp::as.bigq
    entry <- function(x,i) list(lb=x,depth=as.integer(i))
    # These first two rational keys coincide after binary64 rounding.
    high <- entry("9007199254740993/9007199254740992",0)
    low <- entry("1",4)
    short <- entry("1",2)
    zero <- entry("0",10)
    h <- queue(list())
    stopifnot(h$size()==0L, identical(h$snapshot(),list()))
    for(v in list(high,low,short,zero)) h$push(v)
    snapshot <- h$snapshot()
    twin <- queue(unserialize(serialize(snapshot,NULL)))
    stopifnot(identical(snapshot,twin$snapshot()))
    for(v in list(zero,short,low,high)) {
        stopifnot(identical(h$pop(),v),identical(twin$pop(),v),
                  identical(h$snapshot(),twin$snapshot()))
    }
    twin$rebuild(list(high,short))
    twin$rebuild(list(low,zero,short))
    stopifnot(h$size()==0L, twin$size()==3L,identical(twin$pop(),zero),
              identical(twin$pop(),short),identical(twin$pop(),low),
              identical(twin$snapshot(),list()))
    # An exact target boundary and an event counter above 2^53.
    z <- list(events="9007199254740993",priced="0",bounded="0",radial="0")
    out <- commit(z,1L,1L,0L,2L,Q(1),Q("4/3"),Q(2),Q("1/3"))
    stopifnot(out$events=="9007199254740995",out$gap=="1/3",
              out$global_value_certified,identical(out$checksum,digest(out)))
    out <- commit(z,1L,1L,0L,2L,Q(1),Q("4/3"),Q(2),Q("1/3")-Q(2)^(-100L))
    stopifnot(out$status=="open_gap",!out$global_value_certified,
              identical(out$checksum,digest(out)))
})
