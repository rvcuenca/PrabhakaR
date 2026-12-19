# Optional finite prepass for validated data and a canonical fraction target.
# Return a candidate seed for the normal full replay. A time limit, numerical
# refusal or cap in this prepass never supplies a reason to stop completion.
.c33_fast <- function(X, target, seed=NULL, seconds=60, ord36=FALSE, ord38=FALSE) {
    now <- function() proc.time()[["elapsed"]]
    until <- now()+seconds
    left <- function() max(1e-9,until-now())
    q <- gmp::as.bigq
    eps <- q(target)
    # The double threshold schedules work only. The outer gap comparison
    # remains exact even when the request is below representable spacing.
    cap <- max(1e-13,as.numeric(min(q(3L),eps)))
    if(q(cap)>eps && cap>1e-13) cap <- cap*(1-1e-14)
    z <- seed
    if(!is.null(z)) cap <- min(cap,z$control$gap_cap)
    if(is.null(z)) {
        trial <- tryCatch(certifyJointPN(X,max_steps=128L,keep_tree=TRUE,
                           gap_cap=cap,seconds=left()),error=function(e) NULL)
        if(!identical(trial$schema,3L)) return(NULL)
        z <- trial
    }
    active <- function(f) {
        now()<until && q(z$upper)-q(z$proof$family_lower[[f]])>eps
    }
    if(!length(z$proof[["polish"]]) && now()<until && q(z$upper)-q(z$lower)>eps)
        z <- tryCatch(accelerateJointPN(X,z,steps=0L,polish=TRUE,trials=2L,
                            gap_cap=cap,seconds=left()),error=function(e) z)
    order <- c("student","linked","beta","ordinary")
    advance <- if(ord38).c38_interior else if(ord36).c36_interior else interiorJointPN
    if(ord36 && active("ordinary")){
        # First attempt the broad ordinary comparison while a useful
        # proof can still fit within the cooperative prepass budget.
        trial <- tryCatch(advance(X,z,steps=1024L,gap_cap=cap,
                       seconds=left()),error=function(e)NULL)
        if(!is.null(trial))z <- trial
    }
    for(f in order) {
        # Remaining heavy-tail branches have direct completion chords.
        if(ord36 && identical(z$model$family,"student") &&
           !active("ordinary") && f%in%c("linked","beta"))next
        stages <- switch(f,student=c(32L,64L),linked=c(128L,256L,512L),
                        beta=if(eps<q("1/10000000"))c(480L,1024L,1024L) else c(128L,256L,512L),ordinary=c(2048L,4096L,8192L))
        for(s in stages) {
            if(!active(f)) break
            attempt <- tryCatch({
                if(f=="ordinary") advance(X,z,steps=s,fair=FALSE,
                                                 gap_cap=cap,seconds=left())
                else refineJointPN(X,z,steps=s,family=f,fair=FALSE,
                            gap_cap=cap,seconds=left(),sharpen_beta=f=="beta")
            },error=function(e) NULL)
            if(is.null(attempt)) break
            improved <- attempt$upper<z$upper || attempt$lower>z$lower ||
                        attempt$proof$family_lower[[f]]>z$proof$family_lower[[f]]
            # Preserve progress inside the prepass even on a plateau. The
            # stored tree records all operations needed to reproduce it.
            z <- attempt
            if(!improved && f!="ordinary" && s>=256L) break
        }
    }
    if(!is.null(seed) && z$upper>=seed$upper && z$lower<=seed$lower &&
       all(z$proof$family_lower<=seed$proof$family_lower)) seed else z
}
