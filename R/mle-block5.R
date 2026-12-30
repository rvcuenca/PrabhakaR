# Collect simple and double poles of the sum of translates. All coefficients
# are ascending in y=x-A. Each step adds m/(y+u) + e/(y+u)^2 to P/D.
.pms_poles5 <- function(A,p,z,h,f,v,t,L) {
    q <- gmp::as.bigq
    j <- seq_len(L)-1L
    u <- c(A+j,A+h,A+h+L)
    a <- c(q(rep.int(-1L,L)),t,-t)
    b <- q(integer(L+2L))
    for (i in seq_along(z)) {
        u <- c(u,A+z[i]+0:L)
        a <- c(a,f[i]+c(v[i],q(integer(L-1L))),-v[i])
        b <- c(b,f[i]*(z[i]-p)+q(integer(L)),q(0L))
    }
    .pms_assert(all(u>0L) && length(u)==length(a) && length(a)==length(b))
    mul <- function(P,w) c(P*w,q(0L))+c(q(0L),P)
    P <- q(0L)
    D <- q(1L)
    for (k in which(!duplicated(as.character(u)))) {
        I <- u==u[k]
        m <- sum(a[I])
        e <- sum(b[I])
        if (m==0L && e==0L) next
        P <- mul(P,u[k])+c(D*m,q(0L))
        if (e!=0L) P <- mul(P,u[k])+c(D*e,q(c(0L,0L)))
        D <- mul(D,u[k])
        if (e!=0L) D <- mul(D,u[k])
    }
    .pms_assert(length(P)==length(D) && all(D>0L))
    if (all(P>=0L)) list(numerator=as.character(P),denominator=as.character(D))
}

# Restrict to an injective coordinate projection on a critical affine span.
# These are per-copy proposal weights and per-copy inclusion probabilities.
.pms_mass5 <- function(X,m,A,p,J,r) {
    q <- gmp::as.bigq
    n <- sum(m)
    R <- lapply(seq_len(ncol(X)),function(i) {
        y <- q(X[J,i])
        y-y[1L]
    })
    axes <- integer()
    for (i in seq_along(R)) {
        a <- R[[i]]
        pivot <- which(a!=0L)
        if (!length(pivot)) next
        j <- pivot[1L]
        axes <- c(axes,i)
        R <- lapply(R,function(y) y-a*(y[j]/a[j]))
    }
    .pms_assert(length(axes)==r && (n-sum(m[J]))*(A+p)*2L==n*(ncol(X)-r))
    high <- m[J]==max(m[J])
    w <- q(ifelse(high,10L,1L))/10L
    H <- .pms_gram(X[J,axes,drop=FALSE],w*m[J])
    ell <- w*H$diagonal
    .pms_assert(all(ell>0L) && sum(ell*m[J])==r+1L)
    cr <- (A+p-q(n)*ell/2L)/((1L-1L/(2L*A))*w)
    bound <- max(cr)
    .pms_assert(bound>0L)
    # Outward round the light group's upper bound on a fixed grid.
    upper <- min(A,bound*sum(w[!high]*m[J][!high])/n)
    unit <- 1048576L
    rounded <- q(gmp::as.bigz(upper*unit))/unit
    if (rounded<upper) rounded <- min(A,rounded+1L/unit)
    .pms_assert(rounded>=upper)
    list(sites=J[high],reference=list(flat=J,axes=axes,weight=as.character(w),
        inclusion=as.character(ell),ratios=as.character(cr),upper=as.character(upper)),
        mass=rounded)
}

# Optional extension of the version 2 tests. A missed proposal, negative
# coefficient or insufficient arithmetic allowance never implies attainment.
.pms_block5 <- function(S,A,flats,dimensions,ctl) {
    if (2L*A<=1L) return(NULL)
    q <- gmp::as.bigq
    m <- S$primitive
    n <- sum(m)
    k <- length(m)
    d <- ncol(S$x)
    p <- q(d)/2L
    D <- d+1L
    s <- A+p
    nu <- 1L/(2L*A)
    g <- 1L-nu
    if (!ctl$max_prefix) return(list(stop="translate_order_limit"))
    if (!ctl$max_bits) return(list(stop="translate_bit_limit"))
    cost <- 0
    stops <- character()
    compare <- function(groups,z,h,R,orders,reference=NULL) {
        r <- (A+z)/(A+h)
        if (any(z>p | r<=nu) || h<=-A) return(NULL)
        f <- q(vapply(groups,function(i) sum(m[i]),integer(1L)))/n
        .pms_assert(all(f>0L) && sum(f)==1L && all(R>=0L) && all(R<=A))
        mid <- (1L+r)/2L
        neg <- r<1L
        mid[neg] <- r[neg]/mid[neg]
        b <- g*(r/(r-nu)+mid/(mid-nu))/2L
        v <- s*f-b*R
        t <- sum(b*R)-A
        width <- .pna_bits(c(A,p,z,h,f,v,t))+64
        previous <- 0L
        endpoint <- q(0L)
        for (L in orders) {
            # A negative value at the left endpoint rejects this particular
            # sufficient condition. Charge generation separately from clearing.
            cost <<- cost+32*L
            if (cost>ctl$max_work) {
                stops <<- union(stops,"translate_work_limit")
                return(NULL)
            }
            if (8*(L+2)*width>ctl$max_bits) {
                stops <<- union(stops,"translate_bit_limit")
                return(NULL)
            }
            x <- A+(previous:(L-1L))
            endpoint <- endpoint-sum(1L/x)+t*(1L/(A+h+previous)-1L/(A+h+L))
            for (i in seq_along(z)) {
                y <- x+z[i]
                endpoint <- endpoint+f[i]*sum((y+z[i]-p)/y^2L)+
                    v[i]*(1L/(A+z[i]+previous)-1L/(A+z[i]+L))
            }
            previous <- L
            if (endpoint<0L) next
            degree <- (1L+2L*length(z))*L+length(z)+2L
            cost <<- cost+8*(degree+1)^2
            if (cost>ctl$max_work) {
                stops <<- union(stops,"translate_work_limit")
                return(NULL)
            }
            bits <- 8*(degree+2)*width
            if (bits>ctl$max_bits) {
                stops <<- union(stops,"translate_bit_limit")
                return(NULL)
            }
            P <- .pms_poles5(A,p,z,h,f,v,t,L)
            if (!is.null(P)) return(c(list(groups=groups,z=as.character(z),
                center=as.character(h),mass=as.character(R),slope=as.character(b),
                reference=reference,L=L,at_guard=as.character(endpoint),
                bits=bits,work=cost,stop=stops),P))
        }
        NULL
    }

    # Only one verified critical flat is needed, even with incomplete ties.
    # Try a nonsimplex flat with a genuine split of its copy counts.
    for (j in seq_along(flats)) {
        J <- flats[[j]]
        if (length(J)<=dimensions[j]+1L || min(m[J])==max(m[J])) next
        cost <- cost+16*length(J)*D^2
        if (cost>ctl$max_work) return(list(stop="translate_work_limit"))
        if (n>ctl$max_basis) {
            stops <- "translate_basis_limit"
            break
        }
        if (128*D*(.pms_qwidth(q(S$x[J,,drop=FALSE]))+32)>ctl$max_bits) {
            stops <- "translate_bit_limit"
            break
        }
        U <- .pms_mass5(S$x,m,A,p,J,dimensions[j])
        I <- U$sites
        # The high group's H_c-H_z vanishes. Its surrogate mass is zero.
        P <- compare(list(I,setdiff(seq_len(k),I)),p*q(c(4L,-3L))/4L,p,
                     c(q(0L),U$mass),1L,U$reference)
        if (!is.null(P)) return(P)
        break
    }

    # Each site's augmented rank is one. Bound the second and third
    # complement ranks by the number of sites and the ambient rank.
    id <- order(m,method="radix")
    groups <- list(id[1L],id[-c(1L,k)],id[k])
    f <- q(c(m[id[1L]],sum(m[groups[[2L]]]),m[id[k]]))/n
    sizes <- c(1L,k-2L,1L)
    lo <- (s*f-q(pmin(sizes,D))/2L)/g
    hi <- (s*f-q(pmax(D-k+sizes,0L))/2L)/g
    lo[lo<0L] <- q(0L)
    hi[hi>A] <- A
    .pms_assert(all(lo<=hi))
    orders <- unique(pmin(ctl$max_prefix,c(10L,15L,30L,60L,120L,240L,480L,960L,1024L)))
    for (a in list(c(-7L,-3L,7L),c(-8L,-2L,7L))) {
        z <- p*a/8L
        h <- 5L*p/8L
        R <- lo
        R[z<h] <- hi[z<h]
        P <- compare(groups,z,h,R,orders)
        if (!is.null(P)) return(P)
    }
    if (length(stops)) list(stop=stops)
}
