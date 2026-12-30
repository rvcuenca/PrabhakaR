# Extra sufficient tests for mleSetPN. All frequencies refer to the full
# primitive multiset, even when evaluating a proper subset of the sites.

# AS 10. Entries of z are in distinct groups with weights f and H
# coefficients h. Return the numerator in increasing powers of t=x-A.
.pms_tilt_poly <- function(A,p,z,f,h,limit) {
    q <- gmp::as.bigq
    k <- length(z)
    u <- A+z
    v <- A+2L*z-p
    offsets <- c(A,u,u,u+1L)
    bits <- 2*(.pna_bits(c(offsets,v,f,h))+32)
    if (bits>limit) return(list(stop="tilt_bit_limit"))
    if (sum(f*v/(u*u)+h/(u*(u+1L)))<1L/A) return(NULL)
    multiply <- function(a,drop) {
        w <- offsets[-drop]
        for (i in seq_along(w)) a <- c(a*w[i],0L)+c(q(0L),a)
        a
    }
    P <- multiply(q(-1L),1L)
    for (j in seq_len(k)) {
        idx <- 1L+j
        P <- P+multiply(f[j]*c(v[j],1L),c(idx,idx+k))+
            c(multiply(h[j],c(idx,idx+2L*k)),0L)
    }
    if (all(P>=0L)) list(numerator=as.character(P),bits=as.integer(bits))
}

# Use the rank-one subset consisting of all labels at a heaviest site.
.pms_tilt_rank <- function(A,freq,limit) {
    q <- gmp::as.bigq
    nu <- 1L/(2L*A)
    g <- 1L-nu
    s <- A+1L
    z <- q(c(4L,-3L))/4L
    if (A+z[2L]<=nu*s) return(NULL)
    a <- g*(A+z[2L])/(A+z[2L]-nu*s)
    id <- which.max(freq)
    f <- q(freq[id])/sum(freq)
    r <- max(q(0L),(s*f-q(1L)/2L)/g)
    if (r>A || a<=1L) .bad("Inconsistent rank bound.","INTERNAL_ERROR")
    b <- s*f-r+(a-1L)*(A-r)
    P <- .pms_tilt_poly(A,q(1L),z,c(f,1L-f),c(b,1L-b),limit)
    if (!is.null(P$stop)) return(P)
    if (!is.null(P)) c(list(site=id,rank=1L,r0=as.character(r),
                           alpha=as.character(a)),P)
}

.pms_tilt_simplex <- function(A,freq,limit) {
    q <- gmp::as.bigq
    nu <- 1L/(2L*A)
    g <- 1L-nu
    s <- A+1L
    z <- q(c(-8L,-3L,7L))/8L
    u <- A+z
    if (any(u<=nu*u[3L])) return(NULL)
    id <- order(freq,method="radix")
    f <- q(freq[id])/sum(freq)
    R <- (s*f-q(1L)/2L)/g
    if (any(R<0L)) .bad("Inconsistent simplex guard.","INTERNAL_ERROR")
    a <- g*u/(u-nu*u[3L])
    h <- s*f-a*R
    h[3L] <- h[3L]+sum((a-1L)*R)
    P <- .pms_tilt_poly(A,q(1L),z,f,h,limit)
    if (!is.null(P$stop)) return(P)
    if (!is.null(P)) c(list(sites=id,tilts=as.character(z)),P)
}

# ET 4 and SC 5, for an affinely independent on-flat set. A prefix
# failure only rejects this sufficient test. The iteration cap applies
# to the last order tested, including the first term alone.
.pms_prefix <- function(m,n,p,s,ctl) {
    q <- gmp::as.bigq
    f <- q(m)/n
    b <- sum(f)
    v <- 1L/(2L*f)-1L/(2L*b)
    D <- 1L-b
    T <- q(1L)
    V <- q(rep.int(1L,length(m)))
    stopped <- function(h,why) list(pass=FALSE,order=h,stop=why)
    for (h in seq_len(ctl$max_prefix)) {
        # At n<=1000, h<=1024, each new rational factor uses <=48
        # bits for numerator and denominator together. Allow for sums.
        if (64*(length(m)+3)*(h+1)>ctl$max_bits)
            return(stopped(h-1L,"prefix_bit_limit"))
        D <- D*(s+(h-1L))
        T <- T*(p+(h-1L))
        if (h>=2L && D>=T) return(list(pass=TRUE,order=h))
        V <- V*v
        if (h>=2L && D+sum(f*V)<T) return(list(pass=FALSE,order=h))
    }
    stopped(ctl$max_prefix,"prefix_order_limit")
}

# On a simplex the minimum sites are interchangeable. The critical
# faces omit one or more of them. Testing one omitted site by SC 5
# already covers all subfaces for the escape conclusion.
.pms_faces <- function(freq,d,A,p,s,flats,complete,ctl) {
    n <- sum(freq)
    simplex <- length(freq)==d+1L
    j <- seq_len(d)
    r <- d-j
    # An integer number of rows off a critical flat is necessary. The
    # site case can be checked directly even if tie search was stopped.
    m <- n-n*j/(2L*s)
    admissible <- gmp::denominator(m)==1L & m>=r+1L & m<=n-j
    admissible[d] <- m[d]==max(freq)
    count <- rep.int(NA_integer_,d)
    count[admissible] <- as.integer(gmp::numerator(m[admissible]))
    if (simplex) {
        sites <- which(freq==min(freq))
        omit <- seq_len(min(length(sites),d))
        flats <- lapply(omit,function(k) seq_along(freq)[-sites[seq_len(k)]])
        complete <- TRUE
    }
    id <- if (length(flats)) {
        mass <- vapply(flats,function(i) sum(freq[i]),integer(1L))
        match(mass,count)
    } else integer()
    if (anyNA(id) || (complete && !length(id)))
        .bad("Inconsistent critical flats.","INTERNAL_ERROR")
    possible <- if (complete) sort(unique(id)) else j[admissible]
    if (!length(possible)) .bad("No possible critical dimension.","INTERNAL_ERROR")
    first <- 2L*A*A*j>=r*(2L*A+r)
    second <- r<=A*pmin(j,4L)
    todo <- possible[!first[possible] & !second[possible]]
    ok <- !length(todo)
    ev <- list(possible=possible,complete=complete,first=j[first],second=j[second])
    stops <- character()
    sc <- FALSE
    if (length(todo) && complete) {
        target <- which(id %in% todo)
        # In the simplex case id is in increasing codimension order.
        # The one-site deletion is tested first, including when other
        # dimensions are handled by an inequality.
        if (simplex && A*2L>1L && !1L %in% target)
            target <- c(1L,target)
        reports <- vector("list",length(target))
        ok <- TRUE
        for (i in seq_along(target)) {
            k <- target[i]
            F <- flats[[k]]
            if (length(F)!=r[id[k]]+1L) {
                ok <- FALSE
                reports[[i]] <- list(flat=k,pass=FALSE,reason="dependent")
                break
            }
            z <- .pms_prefix(freq[F],n,p,s,ctl)
            stops <- c(stops,z$stop)
            reports[[i]] <- c(list(flat=k),z)
            if (simplex && A*2L>1L && id[k]==1L) sc <- z$pass
            if (!z$pass && id[k] %in% todo) {
                ok <- FALSE
                break
            }
        }
        ev$prefix <- reports[seq_len(i)]
    }
    scope <- if (simplex && d==2L) "SC5_all" else if (ok) {
        if (A*2L>1L) "ET4_all" else if (all(first[possible]) &&
            (A*2L==1L || d==1L)) "SC2_all" else "ET4_except_student_at_guard"
    } else "unknown"
    ev$SC5_subfaces <- sc
    list(known=sort(unique(id)),possible=possible,student_escape=ok || sc,
         cutoff=scope,proof=ev,stops=unique(stops))
}

# AS 10 block certificates for non-point critical flats, II 11 at
# a critical point. See tests/mle-rules.R for the threshold polynomials.
.pms_uniform <- function(d,A,faces) {
    if (d<2L) return(NULL)
    j <- seq_len(d)
    threshold <- if (d==2L) gmp::as.bigq(c(25L,12L))/8L else
        gmp::as.bigq(c(7L*d,rep.int(6L*d,d-2L),6L))/4L
    use <- j[A>=threshold]
    hit <- intersect(use,faces$known)
    if (length(hit)) {
        list(codimension=hit,threshold=as.character(threshold[hit]))
    } else if (all(faces$possible %in% use)) {
        list(all_possible=faces$possible,threshold=as.character(threshold[faces$possible]))
    }
}

# SC 5, equation for log(G/S)/n. Gamma recursions and a rational
# enclosure for e give a power comparison in even dimensions. Otherwise
# enclose the log ratio by Arb, restoring the caller's precision.
.pms_ratio <- function(freq,d,A,p,s,ctl) {
    q <- gmp::as.bigq
    n <- sum(freq)
    m <- min(freq)
    v <- freq[freq>m]
    h <- v-m
    y <- A*s*h/((A-q(1L)/2L)*v)
    if (d%%2L==0L) {
        # Sum through 1/20!, then bound the remainder by 1/(20*20!).
        E <- q(c("6613313319248080001/2432902008176640000",
                 "10174328183458584617/3742926166425600000"))
        K2 <- .pna_K2(A,d)
        bits <- n*.pna_bits(s)+m*(.pna_bits(A)+.pna_bits(K2)+d*.pna_bits(E))+
            sum(h)*.pna_bits(y)
        if (bits<=ctl$max_bits) {
            T <- s^n/(A^m*K2^m*prod(y^h))
            e <- E^(d*m)
            sign <- if (T>e[2L]) 1L else if (T<e[1L]) -1L else 0L
            if (sign!=0L)
                return(list(sign=sign,method="powers",bits=as.integer(bits)))
        }
    }
    if (ctl$max_bits<192L)
        return(list(sign=0L,stop="simplex_bit_limit"))
    old <- options(flint.prec=192L)
    on.exit(options(old))
    ball <- function(x) flint::arb(flint::fmpq(as.character(x)))
    a <- ball(A)
    u <- ball(s)
    w <- ball(q(h)/(2L*m))
    lg <- flint::arb_hypgeom_lgamma
    z <- u*log(u)-ball(p)+lg(a)-lg(u)-log(a)/2L-sum(w*log(ball(y)))
    if (isTRUE(is.finite(z))) {
        I <- pcm_interval(z)
        sign <- if (isTRUE(I$lo>0L)) 1L else if (isTRUE(I$hi<0L)) -1L else 0L
        if (sign!=0L) return(list(sign=sign,method="arb_log",precision=192L))
    }
    list(sign=0L,stop="simplex_unseparated")
}

# ER 6. Scale the truncated derivative by (b+p)_2 and fold the
# subtracted tail into the terminal value of its backwards recurrence.
.pms_direction <- function(Q,freq,A,p,ctl) {
    fail <- function(why) list(stop=why)
    N <- ctl$max_direction
    if (N<2L) return(fail("direction_order_limit"))
    # Each reduced moment denominator divides n*(2*prod(den(Q)))^j.
    # Allow also j!, the b+p+i factors, sizes of moments and transient
    # products of two such fractions. See the arithmetic notes.
    cap <- floor(ctl$max_bits/(2*(.pna_bits(Q)+80)))
    if (cap<2L) return(fail("direction_bit_limit"))
    q <- gmp::as.bigq
    k <- as.integer(min(N+1L,cap))
    m <- max(Q)
    n <- sum(freq)
    z <- Q
    P <- p
    d <- vector("list",k)
    nonzero <- positive <- FALSE
    for (j in 2L:k) {
        z <- z*Q
        P <- P*(p+(j-1L))
        u <- sum(z*freq)/n-P
        if (u>0L) {
            if (!nonzero && j<=N)
                return(list(method="first_positive",order=j))
            positive <- TRUE
        }
        if (!nonzero && u!=0L) nonzero <- TRUE
        # Once this inequality holds, every subsequent d_j is <=0.
        if (!positive && u<=0L && m<=p+j) return(NULL)
        d[[j]] <- u
    }
    stopped <- if (k<N+1L) "direction_bit_limit" else "direction_order_limit"
    if (k<3L || u>0L || m>p+k) return(fail(stopped))
    B <- c(q(c(8L,4L,2L,1L,16L,32L,64L)),A)
    B <- B[B>=A]
    v <- -P*(1L+(B+p)/k)/B
    for (j in (k-1L):2L) v <- d[[j]]/j+v/(B+p+j)
    if (any(v>0L)) {
        i <- which(v>0L)[1L]
        return(list(method="beta",b=as.character(B[i]),order=k-1L,
                    scaled_lower=as.character(v[i])))
    }
    fail(stopped)
}

.pms_rules <- function(X,freq,A,Q,flats,complete,ctl) {
    q <- gmp::as.bigq
    freq <- as.integer(freq)
    d <- ncol(X)
    p <- q(d)/2L
    s <- A+p
    simplex <- length(freq)==d+1L
    above <- 2L*A>1L
    faces <- .pms_faces(freq,d,A,p,s,flats,complete,ctl)
    proof <- list(faces=faces$proof,cutoff=faces$cutoff)
    stops <- faces$stops
    boundary <- faces$student_escape
    if (above) proof$critical_student <- "AS10_escape_only"
    if (simplex && above) proof$all_student <- "AS11_12_simplex"
    gaussian <- strict <- exclude <- FALSE
    if (d<=4L && A>=1L) {
        # Only the proved positive side of the site-shell threshold.
        # This comparison is safe also for denominators above 1000.
        cut <- .pna_cuts[d+8L,1:2]
        if (A*cut[2L]<=s*cut[1L] &&
            (simplex || all(Q>=p/(2L*A) & Q<=s-q(1L)/2L))) {
            proof$virtual_shell <- list(method=if (simplex) "simplex" else "radii",
                                        frequency=as.character(A/s),cut=cut)
            gaussian <- strict <- TRUE
        }
    }
    if (simplex && above) {
        ratio <- .pms_ratio(freq,d,A,p,s,ctl)
        proof$simplex_ratio <- ratio
        stops <- c(stops,ratio$stop)
        if (ratio$sign>0L && boundary) strict <- TRUE
        if (ratio$sign<0L) exclude <- TRUE
    }
    uniform <- .pms_uniform(d,A,faces)
    if (!is.null(uniform)) proof$uniform <- uniform
    empty <- !is.null(uniform)
    if (d==2L && above && !empty) {
        rank <- .pms_tilt_rank(A,freq,ctl$max_bits)
        grouped <- if (simplex) .pms_tilt_simplex(A,freq,ctl$max_bits)
        stops <- c(stops,rank$stop,grouped$stop)
        if (!is.null(rank$numerator)) proof$rank_tilt <- rank
        if (!is.null(grouped$numerator)) proof$grouped_tilt <- grouped
        empty <- !is.null(rank$numerator) || !is.null(grouped$numerator)
    }
    if (!gaussian && !exclude && !empty) {
        result <- .pms_direction(Q,freq,A,p,ctl)
        stops <- c(stops,result$stop)
        if (!is.null(result$method)) {
            proof$direction <- result
            exclude <- TRUE
        }
    }
    if ((strict && empty) || (gaussian && exclude))
        .bad("Incompatible likelihood certificates.","INTERNAL_ERROR")
    list(gaussian=gaussian,strict=strict,nonattained=empty,
         student_escape=boundary || empty,exclude_gaussian=exclude || empty,
         exclude_student=(simplex && above) || gaussian || empty,
         exclude_at_guard=above || gaussian || empty,
         cutoff=faces$cutoff!="unknown",proof=proof,stops=unique(stops))
}
