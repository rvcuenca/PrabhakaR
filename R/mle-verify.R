# Second calculation on the original labeled rows. Eliminate the intercept
# in the augmented Gram matrix to obtain n*S. The product of its remaining
# pivots gives n^d det(S). The hat diagonal checks the half squared radii.
.pms_check_scatter <- function(X,z) {
    q <- gmp::as.bigq
    E <- z$proof$empirical
    n <- nrow(X)
    d <- ncol(X)
    S <- z$sites
    V <- gmp::matrix(q(cbind(1L,unname(X))),nrow=n,ncol=d+1L)
    H <- gmp::crossprod(V)
    stopifnot(all(H[-1L,1L]/n==q(E$mu)))
    V1 <- gmp::`%*%`(V,solve(H))
    lever <- Reduce("+",lapply(seq_len(d+1L),function(k) V1[,k]*V[,k]))
    stopifnot(all(n*lever==1L+2L*q(E$Q)[S$site]))
    det <- q(1L)
    for (j in seq_len(d+1L)) {
        stopifnot(H[j,j]>0L)
        det <- det*(H[j,j]/n)
        if (j<=d) for (i in (j+1L):(d+1L))
            H[i,] <- H[i,]-H[j,]*(H[i,j]/H[j,j])
        if (j==1L) {
            entries <- do.call(c,lapply(2:(d+1L),function(k) H[k:(d+1L),k]))
            A <- q(z$guard)
            stopifnot(all(entries==n*q(E$S)),
                      all(2L*A*n*q(z$outer$Omega_upper)==(2L*A+d)*entries))
        }
    }
    stopifnot(det==q(E$det))
    invisible(TRUE)
}

.pms_check_flats <- function(z) {
    X <- z$sites$x
    w <- z$sites$counts
    n <- sum(w)
    d <- ncol(X)
    A <- gmp::as.bigq(z$guard)
    stopifnot(length(z$flats)>0L,length(z$flats)==length(z$dimensions),
              !anyDuplicated(z$flats))
    for (k in seq_along(z$flats)) {
        I <- z$flats[[k]]
        # Independent row reduction, without the extension search. A
        # missing label in the closure would violate the proven upper bound.
        r <- 0L
        if (length(I)>1L) {
            R <- lapply(seq_len(d),function(j) {
                v <- gmp::as.bigq(X[I,j])
                v-v[1L]
            })
            while (length(R)) {
                u <- R[[1L]]
                R <- R[-1L]
                a <- which(u!=0L)
                if (length(a)) {
                    i <- a[1L]
                    r <- r+1L
                    R <- lapply(R,function(v) v-u*(v[i]/u[i]))
                }
            }
        }
        m <- sum(w[I])
        stopifnot(r==z$dimensions[k],m<n,(n-m)*(2L*A+d)==n*(d-r))
    }
    invisible(TRUE)
}

.pms_claims <- function(z) {
    if (z$schema>=2L) .pms_transfer_check(z)
    def <- z$guard_complete
    decided <- z$attainment!="unresolved"
    exact <- z$mle_set=="exact"
    empty <- z$mle_set=="empty"
    if (def) {
        .pms_check_scatter(z$data,z)
        .pms_check_flats(z)
    }
    if (z$escape=="strict") stopifnot(z$attainment=="attained")
    if (z$attainment=="nonattained") stopifnot(z$escape=="tie",z$student_escape=="proved")
    if (empty || exact) {
        k <- length(z$maximizers)
        stopifnot(decided,k==z$multiplicity$exact,k==z$multiplicity$lower,
                  identical(z$coverage,.pms_domain$families),is.list(z$maximizers),
                  (k==0L)==empty,(z$attainment=="attained")==exact)
        if (exact) {
            laws <- z$maximizers
            stopifnot(!anyDuplicated(laws),def)
            if (laws[[1L]]$family=="Gaussian") {
                E <- z$proof$empirical
                stopifnot(k==1L,identical(E$mu,laws[[1L]]$mu),
                    identical(E$S,laws[[1L]]$Omega),z$escape=="strict",
                    identical(laws[[1L]]$moments,rep("1",14L)))
            } else {
                L <- z$proof$line
                stopifnot(L$transfer,L$exact,z$student$status=="exact",
                          identical(z$student$winners,laws),length(L$winners)==k)
                for (i in seq_len(k)) {
                    u <- laws[[i]]
                    stopifnot(identical(u[names(L$winners[[i]])],L$winners[[i]]),
                        u$family=="Student",u$A==z$guard,
                        identical(u$moments,z$outer$moments_upper))
                }
            }
        }
    } else stopifnot(is.null(z$maximizers),is.na(z$multiplicity$exact))
    c(guard=def,guard_bounds=all(!is.na(z$guard_bounds)),ties_complete=z$ties_complete,
      flats=length(z$flats)>0L,points_only=!is.na(z$points_only),
      attainment=decided,escape=z$escape %in% c("strict","tie"),
      student_escape=z$student_escape=="proved",mle_set=exact || empty,
      maximizers=exact || empty,coverage=exact || empty,value=!is.null(z$value),
      multiplicity_lower=z$multiplicity$lower>0L || empty,
      multiplicity_exact=exact || empty,separation=!is.null(z$multiplicity$separation),
      excluded_families=length(z$excluded_families)>0L,
      excluded_slices=length(z$excluded_slices)>0L,outer=!is.null(z$outer),
      student=!is.null(z$student) && z$student$status!="unresolved",
      cutoff=!is.null(z$cutoff) && z$cutoff!="unknown")
}

.pms_identical <- function(a,b)
    identical(a,b,num.eq=FALSE,single.NA=FALSE,attrib.as.set=FALSE)

verifyMLESetPN <- function(x,certificate,...,details=FALSE) {
    .args(match.call(definition=function(...) NULL,call=sys.call()),
          names(formals(verifyMLESetPN)),...length(),2L,c(details=missing(details)))
    if (missing(x) || missing(certificate)) .bad("Supply observations and a certificate.")
    .flag(details,"details")
    X <- .c32_data(x)
    rejected <- if (details) list(valid=FALSE,verified=NULL) else FALSE
    if (typeof(certificate)!="list" || !identical(class(certificate),"PN_mle_set") ||
        isS4(certificate)) return(rejected)
    z <- unclass(certificate)
    # Never dispatch a method on supplied evidence. Replay only with
    # bounded, canonical plain integers. No input polynomial is evaluated.
    current <- identical(z[["schema"]],3L)
    ext <- current || identical(z[["schema"]],2L)
    if ((!ext && !identical(z[["schema"]],1L)) || !identical(z[["domain"]],.pms_domain) ||
        !.pms_identical(z[["data"]],X) ||
        !identical(serialize(dimnames(z[["data"]]),NULL,version=2L),
                   serialize(dimnames(X),NULL,version=2L))) return(rejected)
    limits <- z[["control"]]
    if (typeof(limits)!="list" || is.object(limits) ||
        !identical(attributes(limits),list(names=names(.pms_caps))) ||
        !all(vapply(limits,function(u)
            typeof(u)=="integer" && is.null(attributes(u)) && length(u)==1L &&
            !is.na(u) && u>=0L,logical(1L))) ||
        any(unlist(limits,use.names=FALSE)>.pms_caps)) return(rejected)
    proof <- z[["proof"]]
    if (typeof(proof)!="list" || is.object(proof) ||
        !identical(proof[["limits"]],unlist(limits))) return(rejected)
    trial <- NULL
    if (ext) {
        P <- proof[["line4"]]
        if (!is.null(P)) {
            if (typeof(P)!="list" || is.object(P) || isS4(P)) return(rejected)
            trial <- P[["trial"]]
            if (typeof(trial)!="integer" || !is.null(attributes(trial)) ||
                isS4(trial) || !(length(trial) %in% c(0L,4L))) return(rejected)
        }
    }
    expected <- .pms_compute(X,limits,ext,TRUE,trial)
    if (current) expected <- .pms_extend5(expected)
    if (ext) expected <- .pms_fibers(expected)
    if (!.pms_identical(certificate,expected)) return(rejected)
    verified <- .pms_claims(expected)
    if (ext) verified <- c(verified,representatives=expected$mle_set!="unresolved")
    verified[!verified] <- NA
    if (details) list(valid=TRUE,verified=verified) else TRUE
}
