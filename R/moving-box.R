# Global value enclosures on closed shape boxes. All tolerances refer to the
# total negative log-likelihood. The exact global optimum flag is never set.
.iv_controls <- function(x,bits,max_steps,seconds,joint=FALSE) {
    X <- .rows(x,finite=TRUE)
    n <- nrow(X)
    d <- ncol(X)
    if (n<1L || n>100000L || d>64L || n*(d+1)>200000 ||
        (joint && (n>2048L || d>8L))) .bad("Unsupported sample dimensions.")
    bits <- .fitpn_count(bits,"bits",1024L)
    steps <- .fitpn_count(max_steps,"max_steps",100000L)
    if (bits<128L || steps<4L || !.finite_scalar(seconds) || seconds<=0)
        .bad("Invalid precision, steps or time.")
    list(X=matrix(as.double(X),n,d,dimnames=dimnames(X)),bits=bits,
         max_steps=steps,seconds=as.double(seconds))
}
.iv_bounds <- function(family,lower,upper) {
    k <- switch(family,beta=c("a","delta"),linked=c("a","c"),
                ordinary=c("a","delta","alpha"))
    clean <- function(z) {
        if (!.num(z) || !setequal(.fields(z),k) || any(!is.finite(z)) ||
            any(z<=0)) .bad("Invalid shape endpoint.")
        setNames(as.double(z[k]),k)
    }
    l <- clean(lower)
    h <- clean(upper)
    q <- gmp::as.bigq
    if (any(l>h) || l[1L]<.5 || h[1L]>32 ||
        (family=="linked" && (q(l[1L])*q(l[2L])<q("1/128") ||
                              q(h[1L])*q(h[2L])>q("127/128"))) ||
        (family!="linked" && (l[2L]<1/32 || h[2L]>32)) ||
        (family=="ordinary" && (l[3L]<1/8 || h[3L]>31/32)))
        .bad("Box outside the closed prototype or out of order.")
    list(family=family,lower=l,upper=h)
}
.iv_blank <- function(ctrl,domain,a) {
    screen <- .pn_existence(unname(ctrl$X),gmp::as.bigq(a),max_flats=10000L)
    list(schema=2L,engine=.model_tag,domain=domain,
         status="undetermined",attainment=screen$status,
         global_value_certified=FALSE,global_optimality_certified=FALSE,
         lower=-Inf,upper=Inf,gap=Inf,model=NULL,
         proof=list(existence=screen,data=ctrl$X),control=ctrl[c("bits","max_steps")])
}
.iv_end <- function(z,status,start,budget) {
    z$elapsed <- proc.time()[["elapsed"]]-start
    if (z$elapsed>=budget && status!="unbounded") status <- "timeout"
    z$status <- status
    z$global_value_certified <- identical(status,"value_certified")
    z
}
.iv_fail <- function(code) c("timeout","invalid","unresolved","internal_error","resource_limit")[code-1L]
# The validated model must reproduce all supplied native coordinates exactly.
.iv_model <- function(v,X,family,sh) {
    if (!is.null(colnames(X))) {
        names(v$mu) <- colnames(X)
        dimnames(v$Omega) <- list(colnames(X),colnames(X))
    }
    m <- tryCatch(pn_model(list(family=family,shape=sh,mu=v$mu,Omega=v$Omega)),
                  error=function(e) NULL)
    if (is.null(m) || !identical(m$mu,v$mu) || !identical(m$Omega,v$Omega) ||
        !identical(m$shape,sh)) return(NULL)
    m
}
.iv_solved <- function(z,v,X,family,sh) {
    q <- gmp::as.bigq
    w <- v$out
    if (any(!is.finite(w)) || w[1L]>w[2L] || q(w[2L])-q(w[1L])>q(w[3L]) ||
        (v$code==0L && q(w[3L])*100L>1L)) return(NULL)
    m <- .iv_model(v,X,family,sh)
    if (is.null(m)) return(NULL)
    z$model <- m
    z$lower <- w[1L]
    z$upper <- w[2L]
    z$gap <- w[3L]
    z
}
certifyBoxPN <- function(x,family,lower,upper,...,bits=160L,max_steps=256L,seconds=60) {
    start <- proc.time()[["elapsed"]]
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(certifyBoxPN)),...length(),4L,
          c(bits=missing(bits),max_steps=missing(max_steps),seconds=missing(seconds)))
    if(missing(x) || missing(family) || missing(lower) || missing(upper))
        .bad("Supply x, family, lower and upper.")
    f <- .choice(family,c("beta","linked","ordinary"),"family")
    box <- .iv_bounds(f,lower,upper)
    ctrl <- .iv_controls(x,bits,max_steps,seconds)
    X <- ctrl$X
    z <- .iv_blank(ctrl,box,box$lower[1L])
    done <- function(status) .iv_end(z,status,start,ctrl$seconds)
    if (z$attainment!="attained") return(done(z$attainment))
    pad <- function(s) c(unname(s),rep(1,3L-length(s)))
    left <- ctrl$seconds-(proc.time()[["elapsed"]]-start)
    if (left<=0) return(done("timeout"))
    v <- native_certify_value(X,match(f,c("beta","linked","ordinary"))+4L,
                  c(pad(box$lower),pad(box$upper)),ctrl$bits,ctrl$max_steps,left)
    if (!v$code %in% 0:1) return(done(.iv_fail(v$code)))
    w <- v$out
    sh <- setNames(v$shape[seq_along(box$lower)],names(box$lower))
    if (any(!is.finite(c(sh,v$wl,v$wh))) || any(sh<box$lower | sh>box$upper) ||
        any(v$wl<=0 | v$wh<v$wl)) return(done("unresolved"))
    sol <- .iv_solved(z,v,X,f,sh)
    if (is.null(sol)) return(done("model_refusal"))
    z <- sol
    z$proof$weights <- cbind(lower=v$wl,upper=v$wh)
    z$proof$steps <- w[4L]
    z$proof$effective_bits <- w[6L]
    z$proof$anchors <- w[7L]
    z$proof$rho <- w[8L]
    z$proof$geometry_cost <- w[9L]
    z$proof$interpolation_cost <- w[10L]
    z$proof$transfer_cost <- w[11L]
    z$proof$vertex_lower <- w[if (f=="ordinary") 12:13 else 12:15]
    done(if (v$code==0L) "value_certified" else "open_gap")
}
# Schema 1 historically uses R's default numeric identity. The newer
# schemas compare bit patterns and ignore only recorded replay timings.
.iv_verify <- function(z,run) .iv_replay(z,run,single=FALSE)
.iv_replay <- function(z,run,single) {
    tryCatch({
        if (!is.list(z) || is.object(z) || anyDuplicated(names(z)) ||
            !identical(z[["global_value_certified"]],TRUE) ||
            !identical(z[["status"]],"value_certified") ||
            !is.list(z[["control"]]) || is.object(z[["control"]]) ||
            !.num(z[["elapsed"]]) || length(z[["elapsed"]])!=1L ||
            !is.finite(z[["elapsed"]]) || z[["elapsed"]]<0) return(FALSE)
        v <- run(z[["control"]][["bits"]],z[["control"]][["max_steps"]])
        if (!v$global_value_certified) return(FALSE)
        if (!single && identical(v$domain$id,"prototype")) for (f in c("student","linked","beta")) {
            e <- z$proof[[f]][["elapsed"]]
            if (!.num(e) || length(e)!=1L || !is.finite(e) || e<0) return(FALSE)
            v$proof[[f]]$elapsed <- z$proof[[f]]$elapsed <- NULL
        }
        v$elapsed <- z$elapsed <- NULL
        identical(v,z,num.eq=single)
    },error=function(e) FALSE)
}
verifyBoxPN <- function(x,certificate,family,lower,upper,...,seconds=60) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(verifyBoxPN)),...length(),5L,c(seconds=missing(seconds)))
    .iv_verify(certificate,function(b,s)
        certifyBoxPN(x,family,lower,upper,bits=b,max_steps=s,seconds=seconds))
}
.iv_up <- function(t) {
    x <- as.numeric(t)
    if (!is.finite(x)) .bad("Endpoint overflow.")
    if (gmp::as.bigq(x)<t) x <- x+max(abs(x)*2^-50,2^-1074)
    if (!is.finite(x) || gmp::as.bigq(x)<t) .bad("Cannot round the endpoint upward.")
    x
}
# A missing proposal is recoverable. A failed enclosure of a proposed
# price cannot change the incumbent. The caller supplies the budget
# expression so the tree's hard timeout stays inside the proposal guard.
.iv_propose <- function(z,X,left,budget) {
    s <- tryCatch(.joint_propose(X,seconds=budget),error=function(e) NULL)
    if (is.null(s$model)) return(z)
    z$proof$proposals <- s$ranking
    z$proof$issues <- s$issues
    price <- nllPN(X,s$model,tol="1e-10",diagnostics=TRUE,accelerated=TRUE,
                   control=list(max_seconds=max(1e-6,min(30,left()))))
    if (identical(price$status,"certified")) {
        u <- .iv_up(.fn_interval(price,s$model)[2L])
        if (u<z$upper) {
            z$model <- s$model
            z$upper <- u
        }
    }
    z
}

# Tree and one-shot fits use the same analytic cover and transfers.
.iv_cover <- function(v) {
    nm <- c("a_min","a_max","student_at_a","all_shapes_above","ordinary","beta",
            "h","h_floor","g","g_floor")
    m <- matrix(v$cover,96L,10L,dimnames=list(NULL,nm))
    if (any(!is.finite(c(m,v$wl,v$wh,v$out[1L]))) || any(v$wl<=0 | v$wh<v$wl) ||
        m[1L,1L]!=.5 || m[96L,2L]!=32 || any(m[,1L]>=m[,2L]) ||
        any(m[-1L,1L]!=m[-96L,2L]) || any(diff(m[,4L])<0)) return(NULL)
    m
}
.iv_floors <- function(cover,gaussian,student,linked,beta) {
    base <- unname(cover[1L,4L])
    c(gaussian=gaussian,student=max(base,student),linked=max(base,linked),
      beta=max(min(cover[,6L]),beta),ordinary=min(cover[,5L]))
}
.iv_ordinary_fields <- c("lower","attempts","column_hits","refusals",
    "weight_steps","columns","leaves","a_min","a_max","r_min","r_max",
    "nodes","alpha_min","alpha_max","linked_attempts")

certifyJointPN <- function(x,domain="prototype",...,bits=160L,max_steps=12000L,seconds=180,gap_cap=3,keep_tree=FALSE) {
    start <- proc.time()[["elapsed"]]
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(certifyJointPN)),...length(),if (missing(domain)) 1L else 2L,
          c(domain=missing(domain),bits=missing(bits),max_steps=missing(max_steps),seconds=missing(seconds),
            gap_cap=missing(gap_cap),keep_tree=missing(keep_tree)))
    if(missing(x)) .bad("Supply the observations.")
    domain <- .choice(domain,c("prototype","linked","beta"),"domain")
    .flag(keep_tree,"keep_tree")
    if (domain!="prototype" && keep_tree) .bad("Only the prototype supports keep_tree.")
    if (domain!="prototype" && !missing(gap_cap)) .bad("gap_cap applies only to the prototype.")
    if (!.finite_scalar(gap_cap) || gap_cap<=0 || gap_cap>3) .bad("Invalid total NLL gap cap.")
    gap_cap <- as.double(gap_cap)
    cfg <- list(id=domain,a=c(.5,32),ac=c(1,127)/128)
    if (domain=="beta") {
        cfg$ac <- NULL
        cfg$delta <- c(1/32,32)
    }
    if (domain=="prototype") {
        cfg$families <- .families
        cfg$delta <- c(1/32,32)
        cfg$alpha <- c(1/8,31/32)
    }
    ctrl <- .iv_controls(x,bits,max_steps,seconds,TRUE)
    X <- ctrl$X
    z <- .iv_blank(ctrl,cfg,.5)
    if (domain=="prototype") z$control$gap_cap <- gap_cap
    left <- function() ctrl$seconds-(proc.time()[["elapsed"]]-start)
    done <- function(status) .iv_end(z,status,start,ctrl$seconds)
    if (z$attainment!="attained") return(done(z$attainment))
    if (left()<=0) return(done("timeout"))
    q <- gmp::as.bigq
    if (domain!="prototype") {
        beta <- domain=="beta"
        if (beta && (nrow(X)>1000L || ctrl$max_steps<13L))
            return(done("resource_limit"))
        v <- native_certify_value(X,if (beta) 10L else 8L,numeric(3L),
                                  ctrl$bits,ctrl$max_steps,max(left(),1e-12))
        if (!v$code %in% 0:1) return(done(.iv_fail(v$code)))
        w <- v$out
        sh <- setNames(v$shape[1:2],c("a",if (beta) "delta" else "c"))
        if (any(!is.finite(sh)) || sh[1L]<.5 || sh[1L]>32 ||
            (beta && (sh[2L]<1/32 || sh[2L]>32)) ||
            (!beta && (q(sh[1L])*q(sh[2L])<q("1/128") ||
                       q(sh[1L])*q(sh[2L])>q("127/128"))))
            return(done("unresolved"))
        sol <- .iv_solved(z,v,X,domain,sh)
        if (is.null(sol)) return(done("model_refusal"))
        z <- sol
        fields <- if (beta) c("determinant_calls","leverage_cap") else c("transfers","max_rho")
        z$proof$search <- setNames(w[6:10],c("vertices","iterations",fields,"leaves"))
        key <- if (beta) "delta" else "ac"
        z$proof$lowest_cell <- setNames(w[11:14],c("a_lower","a_upper",paste0(key,c("_lower","_upper"))))
        return(done(if (v$code==0L) "value_certified" else "open_gap"))
    }
    if (left()<=0) return(done("timeout"))
    if (keep_tree) {
        if (nrow(X)>1000L || nrow(X)<=ncol(X)+1L || ctrl$max_steps<13L)
            return(done("resource_limit"))
        return(tryCatch(.tree_start(z,start,ctrl$seconds), PN_error=function(e) {
            if (!e$status %in% c("timeout","unresolved","resource_limit","internal_error",
                                  "model_refusal","invalid")) stop(e)
            done(e$status)
        }))
    }
    student <- certifyPN(X,"student",bits=ctrl$bits,max_steps=ctrl$max_steps,
                         seconds=max(left(),1e-12))
    z$proof$student <- student
    if (!is.null(student$model)) {
        z$upper <- student$upper
        z$model <- student$model
    }
    if (left()<=0) return(done("timeout"))
    linked <- certifyJointPN(X,"linked",bits=ctrl$bits,max_steps=ctrl$max_steps,
                             seconds=max(left(),1e-12))
    z$proof$linked <- linked
    if (!is.null(linked$model) && linked$upper<z$upper) {
        z$upper <- linked$upper
        z$model <- linked$model
    }
    if (left()<=0) return(done("timeout"))
    z <- .iv_propose(z,X,left,max(left(),1e-12))
    if (left()<=0) return(done("timeout"))
    beta <- certifyJointPN(X,"beta",bits=ctrl$bits,max_steps=ctrl$max_steps,
                           seconds=max(left(),1e-12))
    z$proof$beta <- beta
    if (!is.null(beta$model) && beta$upper<z$upper) {
        z$upper <- beta$upper
        z$model <- beta$model
    }
    if (left()<=0) return(done("timeout"))
    if (is.null(z$model)) return(done("unresolved"))
    v <- native_certify_value(X,9L,c(z$upper,beta$lower,student$lower,gap_cap),ctrl$bits,ctrl$max_steps,max(left(),1e-12))
    if (v$code!=0L) return(done(.iv_fail(v$code)))
    cover <- .iv_cover(v)
    if (is.null(cover)) return(done("unresolved"))
    z$proof$weights <- cbind(lower=v$wl,upper=v$wh)
    z$proof$cover <- cover
    L <- .iv_floors(cover,v$out[1L],student$lower,linked$lower,beta$lower)
    if (!is.null(v$ordinary)) {
        w <- v$ordinary
        if (length(w)!=15L || any(!is.finite(w)) || w[2L]<0 ||
            w[4L]<0 || w[4L]>w[2L] || w[7L]<1 || w[8L]>=w[9L] ||
            w[10L]>=w[11L] || w[13L]>=w[14L]) return(done("unresolved"))
        z$proof$ordinary <- setNames(w,.iv_ordinary_fields)
        L["ordinary"] <- max(L["ordinary"],w[1L])
    }
    z$proof$family_lower <- L
    z$lower <- min(L)
    if (z$lower>z$upper) .bad("Lower and upper bounds disagree.","INTERNAL_ERROR")
    z$gap <- .iv_up(q(z$upper)-q(z$lower))
    z$proof$excluded_from <- if (any(cover[,4L]>z$upper))
        min(cover[cover[,4L]>z$upper,1L]) else Inf
    done(if (q(z$gap)<=q(gap_cap)) "value_certified" else "open_gap")
}
verifyJointPN <- function(x,certificate,domain="prototype",...,seconds=180) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(verifyJointPN)),...length(),if (missing(domain)) 2L else 3L,
          c(domain=missing(domain),seconds=missing(seconds)))
    if (identical(domain,"prototype") && is.list(certificate) &&
        !is.object(certificate) && identical(certificate[["schema"]],3L))
        return(identical(certificate[["global_value_certified"]],TRUE) &&
               verifyTreePN(x,certificate,seconds=seconds))
    .iv_verify(certificate,function(b,s)
        if (identical(domain,"prototype"))
            certifyJointPN(x,domain,bits=b,max_steps=s,seconds=seconds,
                           gap_cap=certificate[["control"]][["gap_cap"]])
        else certifyJointPN(x,domain,bits=b,max_steps=s,seconds=seconds))
}
