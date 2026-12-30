# Three groups with rank bounds valid for every reference probability.
.pms_block <- function(A,p,freq,ctl) {
    if (2L*A<=1L || length(freq)<3L) return(NULL)
    q <- gmp::as.bigq
    id <- order(freq,method="radix")
    k <- length(id)
    m <- c(freq[id[1L]],sum(freq[id[-c(1L,k)]]),freq[id[k]])
    f <- q(m)/sum(m)
    D <- as.integer(2L*p+1L)
    sizes <- c(1L,k-2L,1L)
    nu <- 1L/(2L*A)
    g <- 1L-nu
    s <- A+p
    lo <- (s*f-q(pmin(sizes,D))/2L)/g
    hi <- (s*f-q(pmax(D-k+sizes,0L))/2L)/g
    lo[lo<0L] <- q(0L)
    hi[hi>A] <- A
    .pms_assert(all(lo<=hi))
    if (ctl$max_prefix<1L) return(list(stop="block_order_limit"))
    cost <- 0
    for (a in list(c(-10L,2L,6L,5L),c(-8L,-2L,7L,5L),c(-6L,0L,8L,6L))) {
        z <- p*a[1:3]/8L
        h <- p*a[4L]/8L
        u <- A+z
        if (any(z>p | u<=nu*(A+h))) next
        r <- u/(A+h)
        mid <- (1L+r)/2L
        neg <- r<1L
        mid[neg] <- 2L*r[neg]/(1L+r[neg])
        b <- g*(r/(r-nu)+mid/(mid-nu))/2L
        # Keep -sum(R) H_c exact and bound only b(H_c-H_z) R.
        R <- lo
        R[neg] <- hi[neg]
        W <- b*R
        v <- s*f-W
        t <- sum(W)-A
        for (L in unique(c(1L,min(5L,ctl$max_prefix)))) {
            degree <- 12L*L
            cost <- cost+(degree+1L)*L
            if (cost>ctl$max_work) return(list(stop="block_work_limit"))
            bits <- 8*(degree+1)*(.pna_bits(c(A,p,z,h,f,v,t))+16*degree)
            if (bits>ctl$max_bits) return(list(stop="block_bit_limit"))
            evalG <- function(x,poly=FALSE) {
                H <- 1L/((x+h)*(x+h+1L))
                G <- -1L/x+t*H
                den <- x/H
                for (i in 1:3) {
                    y <- x+z[i]
                    G <- G+f[i]*(y+z[i]-p)/y^2L+v[i]/(y*(y+1L))
                    if (poly) den <- den*y^2L*(y+1L)
                }
                list(G=G,den=den)
            }
            if (sum(evalG(A+seq_len(L)-1L)$G)<0L) next
            e <- evalG(A+0:(degree+L-1L),TRUE)
            val <- q(0L)
            den <- q(1L)
            for (i in seq_len(L)) {
                val <- val+e$G[i+0:degree]
                den <- den*e$den[i+0:degree]
            }
            if (any(val<0L)) next
            # Exact Newton interpolation with all denominators cleared.
            v0 <- val*den
            P <- q(integer(degree+1L))
            for (j in 0:degree) {
                P[j+1L] <- v0[1L]
                if (j<degree) v0 <- (v0[-1L]-v0[-length(v0)])/(j+1L)
            }
            B <- P[degree+1L]
            for (j in (degree-1L):0L)
                B <- c(P[j+1L],B)-c(j*B,q(0L))
            if (all(B>=0L))
                return(list(sites=id,z=as.character(z),center=as.character(h),
                            slope=as.character(b),mass=as.character(R),L=L,
                            numerator=as.character(B),bits=as.integer(bits)))
        }
    }
    NULL
}
