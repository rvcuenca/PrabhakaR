# Exact geometry stopping and finite-mesh bounds for the new engine.
.c34_check <- function(z) {
    if(!is.list(z)||!identical(z[["engine"]],"regret-9034-v1")||
       !identical(.tree_digest(z),z[["checksum"]]))
        .bad("Supply an intact 9034 completion checkpoint.")
}
.c34_init <- function(X,seed,seconds,target,accelerate=FALSE,fast_seconds=60,
                      replay=FALSE,ord36=FALSE,ord38=FALSE) {
    z <- .c33_init(X,seed,seconds,target,accelerate,fast_seconds,replay,ord36,ord38)
    z$engine <- "regret-9034-v1"
    z$work <- c(shape=0,geometry=0,frozen=0,vertex=0,local=0,excluded=0,
                retired=0,screened=0,skipped=0)
    if(z$status!="unbounded" && !z$global_optimality_certified &&
       z$point$source=="exact_geometry" && .c34_univar(X,z$geometry)){
        z$global_optimality_certified <- TRUE
        z$gaussian_test <- "scalar"
        z$chart <- "gaussian"
        z$lower <- z$gaussian_lower
    }
    z$stack <- list()
    z$frontier_peak <- 0L
    z$path_limit <- z$path_used <- 0
    z
}
.c34_log <- function(x)
    gmp::sizeinbase(gmp::numerator(x),2L)-gmp::sizeinbase(gmp::denominator(x),2L)
.c34_axes <- function(f) switch(f,1L,2L,2L,3L)

.c34_stage <- function(z,eps) {
    q <- gmp::as.bigq
    z$stack <- list()
    z$park <- NULL
    z$roots34 <- NULL
    z$path_limit <- z$path_used <- 0
    z <- .c33_stage(z,eps)
    if(z$global_optimality_certified || !length(z$queue))return(z)
    X <- z$data
    n <- nrow(X)
    d <- ncol(X)
    D <- d+1L
    g <- z$geometry
    group <- z$chart=="group"
    # These floors only have to hold at an unrestricted optimum on
    # strict data. They never replace the critical clipping threshold.
    pin <- if(g$status=="strict") .c34_pin(X,g) else NULL
    if(!is.null(z$seed)){
        old <- q(z$seed$proof$weights[,1L])
        if(is.null(pin))pin <- as.character(old) else {
            t <- q(pin)
            t[t<old] <- old[t<old]
            pin <- as.character(t)
        }
    }
    if(!is.null(pin)) {
        stopifnot(length(pin)==n,all(q(pin)>0L),all(q(pin)<=D))
        z$pin <- pin
    }
    cutoff <- q(z$cutoff)
    if(!is.null(pin))cutoff <- max(cutoff,min(q(pin)))
    if(!group && !is.null(pin)){
        strongest <- .c34_covfloor(z$request$design,z$request$count,
                                     pin[.c33_groups(X)$id],d)
        if(!is.null(strongest))cutoff <- max(cutoff,q(strongest))
    }
    z$geometry_floor <- as.character(cutoff)
    if(!group) {
        xx <- matrix(z$request$design,d)
        mult <- z$request$count
        z$variance <- vapply(seq_len(d),function(j)
            as.character(sum(mult*q(xx[j,])^2L)/n),"")
    }
    # Optional simultaneous lower bounds over whole shape slabs.
    tab <- tryCatch(.c34_floors(X,g,z$cutoff,z$allowance,z$non_gaussian),
                    error=function(e)NULL)
    z$table34 <- tab
    roots <- list()
    for(node in z$queue) {
        h <- .c34_axes(node$f)
        ids <- seq_along(node$l)[-seq_len(h)]
        if(group){
            floor <- rep(as.character(cutoff),length(ids))
            if(!is.null(pin)) {
                b <- q(pin[z$map$id])
                b[b<cutoff] <- cutoff
                floor <- as.character(b)
            }
            node$l[ids] <- floor
        } else {
            # All diagonal pivots of L are at least sqrt(cutoff).
            # Round DOWN, then verify before strengthening a lower endpoint.
            power <- .c34_log(cutoff)%/%2L
            a <- q(2L)^power
            if(a*a>cutoff)a <- a/2L
            stopifnot(a*a<=cutoff)
            j <- seq_len(d)
            ix <- h+d+(j*(j+1L))%/%2L
            node$l[ix] <- as.character(max(q(node$l[ix[1L]]),a))
        }
        node$sd <- node$gd <- 0L
        if(!is.null(tab))node <- .c34_clip(tab,node,z$upper)
        if(!is.null(node))node <- .c34_contract(z,node)
        if(is.null(node)){
            z$work["excluded"] <- z$work["excluded"]+1
            next
        }
        if(q(node$lb)<=q(z$upper))roots[[length(roots)+1L]] <- node
    }
    z$queue <- list()
    while(length(roots)){
        j <- 1L
        for(k in seq_along(roots))if(q(roots[[k]]$lb)<q(roots[[j]]$lb))j <- k
        z$queue <- c(z$queue,roots[j])
        roots <- roots[-j]
    }
    z$frontier_peak <- max(z$frontier_peak,length(z$queue))
    z$roots34 <- lapply(z$queue,function(v)
        list(family=.families[v$f+1L],l=v$l,h=v$h,lb=v$lb))
    names(z$roots34) <- vapply(z$roots34,function(v)v$family,"")
    z$path_limit <- .c34_limit(z,eps)
    z$mesh_target <- as.character(eps)
    z
}

# Retain all exact geometry endpoints across a tolerance change. 'fixed'
# means the same center can be used for every remaining shape in this box.
.c34_gate <- function(z,node,eps,n,d) {
    q <- gmp::as.bigq
    h <- .c34_axes(node$f)
    g <- seq_along(node$l)[-seq_len(h)]
    l <- node$l[g]
    u <- node$h[g]
    group <- z$chart=="group"
    a <- q(l)
    b <- q(u)
    # A guaranteed global charge in addition to the sharper local charge.
    # Geometry comparisons use exact rationals, even at subnormal targets.
    charge <- NULL
    if(group){
        width <- (b-a)/(b+a)
        r <- max(width)
        if(r<1L) charge <- q(n*(d+1L))*r*r/(4L*(1L-r))
    } else {
        width <- b-a
        width[seq_len(d)] <- (d+1L)*width[seq_len(d)]
        s <- sum(width*(b-a))/4L
        lambda <- q(z$geometry_floor)
        if(4L*s<=lambda)charge <- 4L*n*s/lambda
        if(is.null(charge)||charge>eps/4L){
            v <- native_complete32(list(n=n,d=d,bits=128L,level=0L,
                    regret34=TRUE,chart33=FALSE,lo=l,hi=u))
            if(!is.null(v$value)) {
                t <- q(v$value)
                charge <- if(is.null(charge)) t else min(t,charge)
            }
        }
    }
    j <- which(width==max(width))[1L]
    list(fixed=!is.null(charge)&&charge<=eps/4L,axis=g[j],
         cost=if(!is.null(charge))as.character(charge) else NA_character_)
}

# For widely separated positive endpoints, divide the exponent interval
# first. Exact arithmetic bisection takes over once h/l is at most four.
.c34_mid <- function(l,h,logarithmic) {
    q <- gmp::as.bigq
    a <- q(l)
    b <- q(h)
    if(logarithmic && a>0L && b>4L*a){
        t <- q(2L)^((.c34_exponent(a)+.c34_exponent(b)+1L)%/%2L)
        if(t>a && t<b)return(as.character(t))
    }
    as.character((a+b)/2L)
}
# A best-first frontier with bounded breadth. At capacity, finish one
# branch depth-first while retaining every sibling's certified floor.
.c34_batch <- function(z,target,steps) {
    current <- identical(z[["engine"]],"adaptive-9037-v1")
    profile <- current || identical(z[["engine"]],"profile-9036-v1")
    modern <- profile || identical(z[["engine"]],"joint-9035-v1")
    q <- gmp::as.bigq
    z$target <- target
    z$batches <- c(z$batches,list(list(target=target,steps=steps)))
    if(z$status=="unbounded"){
        z$checksum <- .tree_digest(z)
        return(z)
    }
    eps <- q(target)
    u <- q(z$upper)
    l <- q(z$lower)
    gl <- q(z$gaussian_lower)
    if(l>u) .bad("Inconsistent starting bracket.","internal_error")
    if(!z$global_optimality_certified && u-l>eps &&
       (z$chart=="pending" || q(z$allowance)>eps/8L ||
       (!is.null(z$park) && q(z$park)<u-eps/2L)))
        z <- if(current).c37_stage(z,eps) else if(profile).c36_stage(z,eps) else if(modern).c35_stage(z,eps) else .c34_stage(z,eps)
    if(length(z$roots34) && eps<q(z$mesh_target)){
        # Bound remaining depth from the original root boxes, even if
        # the previous run already stopped subdividing some geometries.
        cover <- z
        cover$queue <- lapply(seq_along(z$roots34),function(j){
            r <- z$roots34[[j]]
            list(f=match(r$family,.families)-1L,l=r$l,h=r$h)
        })
        if(modern){
            z$cubic35 <- .c35_cubic(cover,eps)
            cover$cubic35 <- z[["cubic35"]]
        }
        limit <- if(modern).c35_limit(cover,eps) else .c34_limit(cover,eps)
        # A retained 9036 path may have been split under an older gate.
        # Allow its full used depth plus the new bound from the original
        # roots. Never reduce a carried limit on this stage.
        z$path_limit <- if(current && z$allocation$legacy_batches>0L)
            max(z$path_limit,z$path_used+limit) else limit
        z$mesh_target <- target
    }
    ancestor <- NULL
    if(current && steps>0L && z$allocation$legacy_batches>0L &&
       is.null(z$allocation[["ancestor"]]) && u-q(z$lower)>eps &&
       .c37_first_turn(z)){
        ancestor <- tryCatch(.c37_ancestor(z,eps),error=function(e)NULL)
        if(is.null(ancestor) && !is.null(z$roots34[["linked"]]) &&
           sum(vapply(c(z$queue,z$stack),function(v)v$f==2L,logical(1L)))>=64L)
            z$allocation$ancestor <- list(attempted=TRUE,subdivisions=0L,lifted=0L)
    }
    l <- q(z$lower)
    cost <- q(z$allowance)
    n <- nrow(z$data)
    d <- ncol(z$data)
    g <- z$geometry
    cap <- 2048L
    stack <- z$stack
    peak <- z$frontier_peak
    park <- if(!is.null(z$park))q(z$park)
    cache <- new.env(hash=TRUE,parent=emptyenv())
    counts <- z$work
    cells <- .completion_queue(z$queue)
    z$queue <- NULL
    heap <- cells$heap
    done <- priced <- bounded <- radial <- 0L
    lowest <- function(){
        t <- gl
        if(cells$size())t <- min(t,q(heap[["1"]]$lb))
        if(length(stack))t <- min(t,q(stack[[length(stack)]]$least))
        if(!is.null(park))t <- min(t,park)
        t
    }
    put <- function(v,use_stack){
        if(!use_stack){cells$push(v);return(invisible(NULL))}
        v$least <- if(!length(stack))v$lb else
            as.character(min(q(v$lb),q(stack[[length(stack)]]$least)))
        stack[[length(stack)+1L]] <<- v
        invisible(NULL)
    }
    retire <- function(b) {
        park <<- if(is.null(park))b else min(park,b)
        counts["retired"] <<- counts["retired"]+1
    }
    if(!is.null(ancestor)){
        floor <- q(ancestor$lb)
        if(q(ancestor$ub)<u){
            u <- q(ancestor$ub)
            z$point <- ancestor$point
        }
        a <- .c37_lift(cells$snapshot(),floor,2L)
        b <- .c37_lift(stack,floor,2L)
        if(a$lifted)cells$rebuild(a$cells)
        if(b$lifted){
            stack <- list()
            for(v in b$cells)put(v,TRUE)
        }
        z$allocation$ancestor <- list(attempted=TRUE,subdivisions=ancestor$subdivisions,
            lifted=a$lifted+b$lifted,lower=ancestor$lb,upper=ancestor$ub)
    }
    # A pending cover is empty when an existing bracket already suffices.
    # Its emptiness says nothing about any non-Gaussian family.
    if(z$chart!="pending")l <- max(l,lowest())
    while(done<steps && u-l>eps){
        if(current && z$allocation$enabled && !is.null(z$seed) && !z$allocation$stopped){
            if(z$allocation$wait>0L){
                z$allocation$wait <- z$allocation$wait-1L
            }else if(.c37_binding(cells$size(),heap,stack,l)){
                old <- z$seed$proof$family_lower[["ordinary"]]
                z <- .c37_extend(z,done,u,l,eps)
                fresh <- z$seed$proof$family_lower[["ordinary"]]
                if(fresh>old){
                    # Raising a key may change heap order and every
                    # following stack minimum. Rebuild both in place.
                    a <- .c37_lift(cells$snapshot(),q(fresh))
                    b <- .c37_lift(stack,q(fresh))
                    if(a$lifted)cells$rebuild(a$cells)
                    if(b$lifted){
                        stack <- list()
                        for(v in b$cells)put(v,TRUE)
                    }
                    z$allocation$lifted <- z$allocation$lifted+a$lifted+b$lifted
                    l <- max(l,lowest())
                    if(l>u).bad("Inconsistent family floor.","internal_error")
                    if(u-l<=eps)break
                }
            }
        }
        # All live keys, including deferred siblings, count in 'lowest'.
        iscell <- (cells$size() && q(heap[["1"]]$lb)<=gl) ||
                  (length(stack)>0L && q(stack[[length(stack)]]$least)<=gl)
        if(!iscell){
            z$gaussian_level <- z$gaussian_level+1L
            ev <- .completion_gaussian(z$gaussian_level,n,d,g)
            gl <- max(gl,q(ev$gl))
            if(q(ev$gu)<u){
                u <- q(ev$gu)
                z$point <- list(family="gaussian",source="exact_geometry")
            }
        } else {
            deep <- length(stack)>0L || cells$size()>=cap
            if(length(stack)){
                node <- stack[[length(stack)]]
                stack[[length(stack)]] <- NULL
                node$least <- NULL
            } else node <- cells$pop()
            b <- max(l,q(node$lb))
            depth <- node$depth
            f <- node$f
            h <- .c34_axes(f)
            if(is.na(depth)||depth>=.Machine$integer.max)
                .bad("Cell depth limit.","resource_limit")
            # Give shape screening a finite head start. A tightly localized
            # beta seed can continue directly in arbitrary precision.
            if(b<u-eps/2L && depth>0L && is.null(node$gate)){
                node <- .c34_contract(z,node)
                if(is.null(node)){
                    counts["screened"] <- counts["screened"]+1
                    done <- done+1L
                    l <- max(l,lowest())
                    if(l>u).bad("Inconsistent total bounds.","internal_error")
                    next
                }
            }
            vertex <- NULL
            extra <- modern && f!=3L && b<u-eps/2L && !is.null(z[["pin"]]) &&
                     (node$gd==0L || f==4L) && z$geometry$status=="strict"
            if(extra){
                if(length(cache)>508L)cache <- new.env(hash=TRUE,parent=emptyenv())
                bits <- min(2048,max(160,104-.c34_log(eps)))
                vertex <- tryCatch(.c35_test(z,node,as.integer(bits),cache),
                                   error=function(e)NULL)
                if(!is.null(vertex)){
                    metric <- if(vertex$method=="chord")"chord" else .families[f+1L]
                    counts[metric] <- counts[metric]+1
                } else if(f<=2L)counts["miss"] <- counts["miss"]+1
            }
            if(f==3L && b<u-eps/2L && !is.null(z$pin) &&
               (node$sd<384L || node$sd%%4L==0L) &&
               (n<=64L || !is.null(z$seed)) &&
               max(q(node$h[1:2])-q(node$l[1:2]))<=q("1/32")){
                bits <- 192+32*floor(node$sd/32)
                if(bits<.Machine$integer.max){
                    if(length(cache)>508L) cache <- new.env(hash=TRUE,parent=emptyenv())
                    if(node$sd%%16L==0L && max(q(node$h[1:2])-q(node$l[1:2]))<=q("1/1000")){
                        vertex <- tryCatch(.c34_betabox(z,node,as.integer(max(bits,min(2048,96-.c34_log(eps))))),
                                           error=function(e)NULL)
                        if(!is.null(vertex))counts["local"] <- counts["local"]+1
                    }
                    if(is.null(vertex))vertex <- tryCatch(.c34_vertex(z,node,as.integer(bits),cache),
                                                         error=function(e)NULL)
                }
            }
            if(profile && f>=3L && node$gd==0L && is.null(vertex) &&
               b<u-eps/2L && !is.null(z[["pin36"]]) && node$sd<64L &&
               is.null(z$seed) && !is.null(z$table34)){
                support <- tryCatch(.c36_anchor(z$table34,node,n,d),error=function(e)NULL)
                if(!is.null(support) && q(support)>b){
                    b <- q(support)
                    counts["support"] <- counts["support"]+1
                }
            }
            if(profile && f>=3L && node$gd==0L && is.null(vertex) &&
               b<u-eps/2L && !is.null(z[["pin36"]]) && node$sd<64L &&
               .c36_worth(node,n,!is.null(z$seed))){
                if(length(cache)>508L)cache <- new.env(hash=TRUE,parent=emptyenv())
                vertex <- tryCatch(.c36_box(z,node,160L,cache,single=n>128L && is.null(z$seed)),error=function(e)NULL)
                if(!is.null(vertex)){
                    key <- if(f==4L)"profile_ordinary" else "profile_beta"
                    counts[key] <- counts[key]+1
                } else counts["profile_miss"] <- counts["profile_miss"]+1
            }
            if(!is.null(vertex)){
                if(f==3L)counts["vertex"] <- counts["vertex"]+1
                b <- max(b,q(vertex$lb))
                bounded <- bounded+1L
                priced <- priced+1L
                if(q(vertex$ub)<u){
                    u <- q(vertex$ub)
                    z$point <- vertex$point
                }
            }
            if(current && !is.null(z[["packet37"]]) && node$gd==0L &&
               node$sd<32L && b<u-eps/2L){
                if(length(cache)>504L)cache <- new.env(hash=TRUE,parent=emptyenv())
                alt <- tryCatch(.c37_packet(z,node,cache),error=function(e)NULL)
                if(!is.null(alt)){
                    if(is.null(vertex)||q(alt$lb)>b)vertex <- alt
                    b <- max(b,q(alt$lb))
                    bounded <- bounded+1L
                    counts["packets"] <- counts["packets"]+1
                }
            }
            pilot <- if(!is.null(vertex)&&node$sd<384L)TRUE else
                     if(extra && f==4L && node$sd<24L &&
                        max(q(node$h[1:3])-q(node$l[1:3]))<=q("1/500"))TRUE else
                     node$sd < switch(f,3L,5L,8L,9L)
            if(b<u-eps/2L){
                gate <- node$gate
                if(!pilot && is.null(gate)){
                    gate <- if(modern).c35_gate(z,node,eps,n,d) else .c34_gate(z,node,eps,n,d)
                    node$gate <- gate
                }
                fixed <- !is.null(gate)&&!is.na(gate$cost)&&q(gate$cost)<=eps/4L
                cubic <- modern && !fixed && !pilot && !is.null(z[["cubic35"]]) &&
                         .c35_freeze(z,node,gate)
                # One complete cycle of shapes per geometry sweep. Once
                # the geometry budget holds, only shape axes are needed.
                shape <- pilot || fixed || cubic || node$sd <= h*(1+floor(node$gd/(length(node$l)-h)))
                if(shape){
                    i <- 1L+node$sd%%h
                    if(!is.null(vertex)&&node$sd<384L){
                        i <- vertex$axis
                        if(modern && (f!=3L || (profile && identical(vertex$method,"physical"))) && (node$sd%%8L==7L ||
                               identical(node$l[i],node$h[i]))){
                            width <- q(node$h[seq_len(h)])-q(node$l[seq_len(h)])
                            i <- which(width==max(width))[1L]
                        }
                    }
                    if(pilot && is.null(vertex) && node$sd<2L)i <- 1L
                    if(profile && f==4L && node$gd==0L && is.null(vertex) &&
                       node$sd<9L && !is.null(z[["pin36"]])){
                        ratio <- q(node$h[1:3])/q(node$l[1:3])
                        i <- which(ratio==max(ratio))[1L]
                    }
                } else i <- gate$axis
                broad <- f>=3L && !fixed && !shape &&
                    node$gd<length(node$l)-h && !pilot
                if(broad)counts["skipped"] <- counts["skipped"]+1
                early <- is.null(vertex) && node$sd==0L &&
                         (f<=2L || (f==3L && n<=12L))
                if((!pilot && !broad) || early){
                    lev <- max(0,floor(node$sd/h)-3)
                    if(lev>(.Machine$integer.max-192)/32)
                        .bad("Cell precision limit.","resource_limit")
                    if(cubic){
                        field <- if(isTRUE(z$cubic35$quartic37))"quartic" else "cubic"
                        counts[field] <- counts[field]+1
                        ev <- .c35_model(z,node,lev,192+32*lev)
                        if(isTRUE(ev$exclude)){
                            counts["screened"] <- counts["screened"]+1
                            done <- done+1L
                            l <- max(l,lowest())
                            if(l>u).bad("Inconsistent cubic bounds.","internal_error")
                            next
                        }
                        if(length(ev)){
                            counts["modeled"] <- counts["modeled"]+1
                            bounded <- bounded+1L
                            priced <- priced+1L
                            b <- max(b,q(ev$lb))
                            if(q(ev$ub)<u){
                                u <- q(ev$ub)
                                z$point <- .c35_witness(z,node,ev)
                            }
                        }
                    } else {
                        # A failed radial enclosure leaves the older key intact.
                        # The quadratic bound uses the same center at every
                        # shape in the cell. Its error is charged before pruning.
                        lo <- node$l
                        hi <- node$h
                        risk <- q(0L)
                        if(fixed){
                            ix <- seq_along(lo)[-seq_len(h)]
                            lo[ix] <- hi[ix] <- as.character((q(lo[ix])+q(hi[ix]))/2L)
                            risk <- q(gate$cost)
                            counts["frozen"] <- counts["frozen"]+1
                        }
                        price <- early || f<=2L || fixed || (shape && lev>=3L)
                        ev <- native_complete32(c(z$request,list(family=f,level=as.integer(lev),
                            bits=as.integer(192+32*lev),lo=lo,hi=hi,price=price)))
                        if(!is.na(ev$ub)){
                            priced <- priced+1L
                            if(q(ev$ub)<u){
                                u <- q(ev$ub)
                                z$point <- list(family=.families[f+1L],source=z$chart,
                                    theta=as.character((q(lo)+q(hi))/2L))
                            }
                        }
                        if(!is.na(ev$lb)){
                            bounded <- bounded+1L
                            radial <- radial+as.integer(ev$radial)
                            b <- max(b,q(ev$lb)-cost-risk)
                        }
                    }
                }
            }
            if(b>u){
                counts["excluded"] <- counts["excluded"]+1
            } else if(b>=u-eps/2L){
                retire(b)
            } else {
                node$lb <- as.character(b)
                node$depth <- depth+1L
                if(shape) {
                    if(i==1L)node$gate <- NULL
                    node$sd <- node$sd+1L
                    counts["shape"] <- counts["shape"]+1
                } else {
                    node$gd <- node$gd+1L
                    z$path_used <- max(z$path_used,node$gd)
                    if(z$path_used>z$path_limit)
                        .bad("Geometry split limit exceeded.","internal_error")
                    counts["geometry"] <- counts["geometry"]+1
                    node$gate <- NULL
                }
                mid <- .c34_mid(node$l[i],node$h[i],
                                if(shape)i<=2L else z$chart=="group")
                a <- node
                a$h[i] <- mid
                node$l[i] <- mid
                for(v in if(identical(a$l[i],node$h[i]))list(node) else list(node,a)){
                    if(modern && shape && !is.null(z[["support35"]]) && v$sd<=128L){
                        trimmed <- .c35_trim(v,z$support35,u)
                        if(!identical(v,trimmed))counts["pieces"] <- counts["pieces"]+1
                        if(is.null(trimmed)){
                            counts["excluded"] <- counts["excluded"]+1
                            next
                        }
                        v <- trimmed
                    }
                    if(shape && !is.null(z$table34))
                        v$lb <- as.character(.c34_floor(z$table34,v))
                    t <- q(v$lb)
                    if(t>u)counts["excluded"] <- counts["excluded"]+1
                    else if(t>=u-eps/2L)retire(t)
                    else put(v,deep)
                }
                peak <- max(peak,cells$size()+length(stack))
            }
        }
        done <- done+1L
        l <- max(l,lowest())
        if(l>u) .bad("Inconsistent total bounds.","internal_error")
    }
    if(l>u) .bad("Inconsistent total bounds.","internal_error")
    z$queue <- cells$snapshot()
    z$stack <- stack
    z$frontier_peak <- peak
    z$work <- counts
    if(!is.null(park))z$park <- as.character(park)
    .completion_commit(z,priced,bounded,radial,done,l,u,gl,eps)
}

# The projected minimum belongs to these closed intervals. A refusal
# leaves all endpoints alone. Preserve the geometry gate if unchanged.
.c34_contract <- function(z,node) {
    h <- .c34_axes(node$f)
    ix <- seq_along(node$l)[-seq_len(h)]
    r <- z$request
    v <- native_complete32(list(n=r$n,d=r$d,bits=96L,level=0L,
             contract34=TRUE,chart33=r$chart33,variance=z$variance,
             count=r$count,lo=node$l[ix],hi=node$h[ix],a=node$l[1L]))
    if(v$empty)return(NULL)
    if(!is.null(v$lo)){
        node$gate <- NULL
        node$l[ix] <- v$lo
        node$h[ix] <- v$hi
    }
    node
}

# Conservative cap on geometry bisections along any path in one stage.
# The count excludes subdivisions in shape and the optional prepass.
.c34_exponent <- function(v) {
    k <- .c34_log(v)
    if(gmp::as.bigq(2L)^k>v)k <- k-1L
    k
}
.c34_limit <- function(z,eps){
    if(!length(z$queue))return(0)
    q <- gmp::as.bigq
    n <- nrow(z$data)
    D <- ncol(z$data)+1L
    group <- z$chart=="group"
    lambda <- q(z$geometry_floor)
    max(vapply(z$queue,function(node) {
        h <- .c34_axes(node$f)
        a <- q(node$l[-seq_len(h)])
        b <- q(node$h[-seq_len(h)])
        k <- length(a)
        if(group){
            s <- min(q("1/4"),eps/(2L*n*D))
            e <- .c34_exponent(s)%/%2L
            sum(vapply(seq_len(k),function(i){
                span <- .c34_exponent(b[i])-.c34_exponent(a[i])
                if(span>1L)span <- as.integer(gmp::sizeinbase(gmp::as.bigz(span-1L),2L))
                else span <- 0L
                span+1-e
            },numeric(1L)))
        } else {
            s <- lambda*min(q(1L),eps/(4L*n))/k
            e <- .c34_exponent(s)%/%2L
            w <- b-a
            j <- seq_len(D-1L)
            w[j] <- w[j]*D
            sum(pmax(0,1+.c34_log(w[w>0L])-e))
        }
    },numeric(1L)))
}
