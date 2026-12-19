# Critical comparisons are rational comparisons of the actual output doubles.
certifyPN <- function(x, family, ..., shape=NULL, extended=FALSE, bits=160L,
                      max_steps=4096L, seconds=60) {
    start <- proc.time()[["elapsed"]]
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(certifyPN)),...length(),2L,
          c(shape=missing(shape),extended=missing(extended),bits=missing(bits),
            max_steps=missing(max_steps),seconds=missing(seconds)))
    if (missing(x) || missing(family)) .bad("Supply data and a family.")
    family <- .choice(family,c("student","beta","linked","ordinary","unrestricted"),"family")
    .flag(extended,"extended")
    extended <- unname(extended)
    if (extended && family!="student") .bad("Only the Student domain can be extended.")
    bits <- .fitpn_count(bits,"bits",1024L)
    max_steps <- .fitpn_count(max_steps,"max_steps",100000L)
    if (bits<100L || max_steps<3L || !.finite_scalar(seconds) || seconds<=0)
        .bad("Invalid precision, steps or time.")
    seconds <- as.double(seconds)
    X <- .rows(x,finite=TRUE)
    n <- nrow(X)
    d <- ncol(X)
    if (!n) .bad("Supply at least one observation.")
    if (n>100000L || n*(d+1)>200000) .bad("Certificate size limit exceeded.")
    X <- matrix(as.double(X),n,d,dimnames=dimnames(X))
    student <- family=="student"
    q <- gmp::as.bigq
    par <- numeric(3L)
    if (student || family=="unrestricted") {
        if (!is.null(shape)) .bad("The selected domain has no fixed shape.")
        mode <- as.integer(extended)
        a <- q("1/2")
    } else {
        keys <- switch(family,beta=c("a","delta"),linked=c("a","c"),
                       ordinary=c("a","delta","alpha"))
        if (!.num(shape) || !setequal(.fields(shape),keys) ||
            any(!is.finite(shape)) || any(shape<=0))
            .bad("Supply positive finite numeric coordinates for this fixed shape.")
        par[seq_along(keys)] <- shape[keys]
        shape <- par[seq_along(keys)]
        names(shape) <- keys
        a <- q(par[1L])
        if (a<=q("1/2") || (family=="linked" && a*q(par[2L])>=1L) ||
            (family=="ordinary" && par[3L]>=1))
            .bad("Fixed shapes require a > 1/2 and an interior active chart.")
        mode <- match(family,c("beta","linked","ordinary"))+1L
    }
    domain <- list(family=family,shape=shape,extended=extended,
                   a_range=if (student) c(0.5,if (extended) Inf else 32),
                   gaussian_limit=extended)
    result <- list(schema=1L,engine=.model_tag,domain=domain,
                   status="undetermined",attainment="undetermined",
                   global_value_certified=FALSE,global_optimality_certified=FALSE,
                   lower=-Inf,upper=Inf,gap=Inf,model=NULL,proof=NULL,
                   control=list(bits=bits,max_steps=max_steps))
    elapsed <- function() proc.time()[["elapsed"]]-start
    finish <- function(status) {
        result$elapsed <- elapsed()
        if (result$elapsed>=seconds && status!="unbounded") status <- "timeout"
        result$status <- status
        result$global_value_certified <- status=="value_certified"
        result
    }
    if (family=="unrestricted") {
        result$attainment <- "unbounded"
        result$proof <- list(family="student",a=paste0(d,"/",4L*n),
                             mu=X[1L,],path="Omega = t I, t decreases to zero")
        return(finish("unbounded"))
    }
    existence <- .pn_existence(unname(X),a,max_flats=10000L)
    result$attainment <- existence$status
    result$proof <- list(existence=existence)
    if (existence$status!="attained") return(finish(existence$status))
    remaining <- seconds-elapsed()
    if (remaining<=0) return(finish("timeout"))
    v <- native_certify_value(X,mode,par,bits,max_steps,remaining)
    if (!v$code %in% 0:1) return(finish(.iv_fail(v$code)))
    w <- v$out
    if (any(!is.finite(w[1:6])) || w[1L]>w[2L] ||
        q(w[2L])-q(w[1L])>q(w[3L]) ||
        (v$code==0L && 100L*q(w[3L])>1L)) return(finish("unresolved"))
    result$proof$data <- X
    if (student) {
        mesh <- v$mesh[seq_len(w[6L])]
        if (length(mesh)<2L || any(!is.finite(mesh)) || any(diff(mesh)<=0) ||
            mesh[1L]!=0.5 || mesh[length(mesh)]!=(if (extended) 65536 else 32) ||
            !w[4L] %in% mesh || !32 %in% mesh ||
            (extended && (!is.finite(w[7L]) || w[7L]<w[1L]))) return(finish("unresolved"))
        shape <- c(a=w[4L])
        result$proof$mesh <- mesh
        if (extended) result$proof$tail_lower <- w[7L]
    } else {
        if (any(!is.finite(c(v$wl,v$wh,w[7L]))) || w[7L]<=0 ||
            any(v$wl<=0 | v$wh<v$wl)) return(finish("unresolved"))
        result$proof$weights <- cbind(lower=v$wl,upper=v$wh)
        result$proof$steps <- w[4L]
        result$proof$effective_bits <- w[6L]
        result$proof$anchor_scale <- w[7L]
    }
    model <- .iv_model(v,X,family,shape)
    if (is.null(model)) return(finish("model_refusal"))
    result$model <- model
    result$lower <- w[1L]
    result$upper <- w[2L]
    result$gap <- w[3L]
    finish(if (v$code==0L) "value_certified" else "open_gap")
}

# The caller supplies the problem, including shape. No stored inequality,
# geometry or coverage claim is used as an input to the recomputation.
verifyPN <- function(x, certificate, family, ..., shape=NULL, extended=FALSE,
                     seconds=60) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(verifyPN)),...length(),3L,
          c(shape=missing(shape),extended=missing(extended),seconds=missing(seconds)))
    if (missing(x) || missing(certificate) || missing(family)) .bad("Supply data, certificate and family.")
    .iv_replay(certificate,function(b,s)
        certifyPN(x,family,shape=shape,extended=extended,bits=b,max_steps=s,seconds=seconds),
        single=TRUE)
}
