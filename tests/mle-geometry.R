library(PrabhakaR)
N <- asNamespace("PrabhakaR")
q <- gmp::as.bigq
defaults <- list(max_flats=10000L,max_work=10000000L,max_pairs=1000000L,
                 max_basis=1000L,max_bits=2097152L)
probe_geometry <- function(x,control=defaults,legacy=NULL) {
    s <- N$.pms_sites(x)
    w <- s$primitive
    X <- s$x
    Y <- X[rep.int(seq_along(w),w),,drop=FALSE]
    if (is.null(legacy))
        legacy <- criticalGuardPN(Y,max_flats=control$max_flats,max_work=control$max_work)
    M <- N$.pms_empirical(X,w)
    N$.pms_geometry(X,w,legacy,M$Q,control)
}

# The grouped curve tests exact distinct-site indexing.
curve <- rbind(c(0,0),c(0,0),cbind(10+0:7,(0:7)^2))
a <- probe_geometry(curve)
b <- probe_geometry(curve[c(1,3:6,2,7:10),])
stopifnot(identical(a,b),a$guard=="1/4",a$points_only,a$complete,
          identical(a$flats,list(1L)))
# A complete guard with curtailed work cannot prove points-only.
for (lim in c("max_flats","max_work")) {
    ctl <- defaults
    ctl[[lim]] <- 0L
    z <- probe_geometry(curve,ctl,criticalGuardPN(curve))
    stopifnot(z$guard=="1/4",!z$complete,!z$points_only,
              identical(z$flats,list(1L)),lim %in% z$stops)
}

# The original order gives a sharp block upper bound. A single compressed
# prefix reaches it while leaving the enumeration incomplete.
mixed <- rbind(c(0,0),c(0,0),c(1,0),c(5,1),c(2,0),c(3,0),c(4,0),c(6,2))
ctl <- defaults
ctl$max_work <- 14L
raw <- criticalGuardPN(mixed,max_work=14L)
stopifnot(raw$lower=="1/3",raw$upper=="1",raw$examined==0L)
z <- probe_geometry(mixed,ctl,raw)
stopifnot(z$guard=="1",!z$complete,z$dimensions==1L,
          identical(z$flats,list(1:5)),z$certificate$work==14)

H <- rbind(rep(0,5),diag(5))[rep(1:6,c(8,8,1,1,1,1)),]
for (k in 0:3) {
    i <- c(16L+seq_len(k),1:16,seq.int(17L+k,20L))
    z <- probe_geometry(H[i,])
    stopifnot(z$guard=="15/2",z$reference,z$complete,length(z$flats)==15L,
              identical(tabulate(z$dimensions,4L),c(1L,4L,6L,4L)))
}
for (d in c(1L,3L,8L)) {
    z <- probe_geometry(rbind(0L,diag(d)))
    stopifnot(z$guard=="1/2",length(z$flats)==2^(d+1)-2L,z$complete,
              z$split,z$strict,z$gaussian,z$certificate$basis$order==1L+choose(d+2L,2L))
}

# The nonsimplex square pyramid has constant leverage within each
# direct summand. Changing one vertex preserves the sharp upper bound
# and destroys the reference certificate.
pyramid <- rbind(c(-1,-1,0),c(-1,1,0),c(1,-1,0),c(1,1,0),c(0,0,1))[
                    rep(1:5,c(2,2,2,2,1)),]
ctl <- defaults
ctl$max_flats <- 0L
ctl$max_pairs <- 10L
z <- probe_geometry(pyramid,ctl)
stopifnot(z$guard=="3",z$complete,z$reference,length(z$flats)==1L,
          z$dimensions==2L,z$certificate$pairs==10L,
          identical(z$reference_r,c("27/8","27/8","0","27/8","27/8")))
tilted <- pyramid
tilted[7:8,1] <- 2
z <- probe_geometry(tilted,ctl)
stopifnot(z$complete,z$guard=="3",!z$reference)
ctl$max_pairs <- 9L
z <- probe_geometry(pyramid,ctl)
stopifnot(is.na(z$guard),!z$complete,!z$reference,!length(z$flats),
          z$lower=="3/7",z$upper=="3",all(c("max_pairs","max_flats") %in% z$stops))
ctl$max_flats <- 10000L
z <- probe_geometry(pyramid,ctl)
stopifnot(z$guard=="3",z$complete,!z$reference)

for (m in c(4L,5L,10L,15L,100L)) {
    x <- rbind(matrix(c(0,1),m,2,byrow=TRUE),cbind(seq_len(2L*m),0))
    z <- probe_geometry(x)
    stopifnot(z$complete,z$guard=="1/2",z$split,z$strict,!z$gaussian,
              identical(z$dimensions,0:1),length(z$components)==2L,
              "component_count" %in% z$proof)
}
# In dimension four two blocks alone are insufficient. In the first
# case the exact balancing solution gives 89/5 effective observations.
V <- rbind(c(0,0,0,0),diag(4)[1:3,],c(1,1,1,0),c(0,0,0,1))
x <- V[rep(1:6,c(rep(4L,5L),5L)),]
z <- probe_geometry(x)
stopifnot(z$split,z$strict,!z$gaussian,"component_balance" %in% z$proof,
          !("component_count" %in% z$proof),z$certificate$balance$effective=="89/5",
          z$certificate$basis$status=="above_cutoff")
ctl <- defaults
ctl$max_basis <- 24L
z <- probe_geometry(x,ctl)
stopifnot(z$split,!z$strict,!z$gaussian,"max_basis" %in% z$stops)
i <- 1:8
z <- probe_geometry(rbind(cbind(i,i^2,i^3,0),c(0,0,0,1),c(0,0,0,1)))
stopifnot(z$split,!z$strict,!z$gaussian,z$certificate$basis$status=="negative")
z <- probe_geometry(rbind(c(0,0),c(0,0),c(1,0),c(0,1),c(1,1),c(2,3)))
stopifnot(z$guard=="1/2",!z$split,!z$strict,!z$gaussian)

# A singular consistent proposal. Check it independently by enumerating
# every labeled triple, summing exact squared areas and all marginals.
six <- rbind(c(0,1),c(0,1),cbind(c(1,17/16,-1,-17/16),0))
z <- probe_geometry(six)
B <- z$certificate$basis
stopifnot(z$split,z$gaussian,z$strict,B$status=="certified",B$order==7L,B$rank==6L,
          B$minimum=="558080/592961",B$cost=="3267/592961",B$cutoff=="1/56")
for (Y in list(six[rep(6:1,each=25L),],cbind(2^1000*six[,1],2^-1074*six[,2]),
               cbind(17*six[,1]+3*six[,2],15*six[,1]+2*six[,2]))) {
    v <- probe_geometry(Y)
    stopifnot(v$gaussian,v$certificate$basis$minimum==B$minimum,
              v$certificate$basis$cost==B$cost)
}
c0 <- q(B$adjustment)[N$.pms_sites(six)$site]
x <- q(six[,1])
y <- q(six[,2])
triples <- combn(6,3,simplify=FALSE)
areas <- do.call(c,lapply(triples,function(I) {
    i <- I[1]
    j <- I[2]
    k <- I[3]
    ((x[j]-x[i])*(y[k]-y[i])-(x[k]-x[i])*(y[j]-y[i]))^2L
}))
adj <- do.call(c,lapply(triples,function(I) 1L+sum(c0[I])))
p0 <- areas/sum(areas)
p <- p0*adj
stopifnot(sum(areas)==q(B$normalizer),min(adj[areas>0L])==q(B$minimum),sum(p)==1L,
          3L*sum(p0*(adj-1L)^2L)==q(B$cost))
for (i in 1:6) stopifnot(2L*sum(p[vapply(triples,function(I) i %in% I,logical(1L))])==1L)
for (lim in c("max_basis","max_bits")) {
    ctl <- defaults
    ctl[[lim]] <- 0L
    z <- probe_geometry(six,ctl)
    stopifnot(z$strict,z$split,!z$gaussian,lim %in% z$stops)
}
ctl <- defaults
ctl$max_bits <- as.integer(B$bits-1)
stopifnot(probe_geometry(six,ctl)$certificate$basis$status=="max_bits")
ctl$max_bits <- as.integer(B$bits)
stopifnot(probe_geometry(six,ctl)$gaussian)

# Direct auxiliary-system probes outside its deployment guard.
proposal <- function(x) {
    s <- N$.pms_sites(x)
    w <- s$primitive
    lev <- (1L+2L*N$.pms_empirical(s$x,w)$Q)/sum(w)
    N$.pms_basis(s$x,w,lev,defaults)
}
a <- proposal(rbind(c(0,0),c(0,0),c(1,0),c(0,1)))
b <- proposal(rbind(c(0,0),c(0,0),c(0,0),c(1,0),c(1,1),c(0,1)))
c1 <- proposal(cbind(0:6,(0:6)^2))
c2 <- proposal(outer(0:7,1:5,`^`))
stopifnot(a$status=="inconsistent",b$status=="negative",b$minimum=="-5",b$cost=="12",
          c1$minimum=="-3376/3603",c1$cost=="20531/3603",
          c2$minimum=="-312282997/659781775",c2$cost=="243140564384/1979345325")

# Independent finite check on all spanning size-5 and size-6 multisets
# at these six sites. Use each original multiplicity and a direct area
# test to evaluate all nonempty proper subsets, closed or otherwise.
sites <- rbind(c(0,0),c(1,0),c(2,0),c(0,1),c(1,1),c(1,2))
key <- function(i) paste(i,collapse=",")
tested <- 0L
for (n in 5:6) for (a in combn(n+5L,n,simplify=FALSE)) {
    data <- sites[a-seq_len(n)+1L,,drop=FALSE]
    S <- N$.pms_sites(data)
    X <- S$x
    counts <- S$counts
    G <- length(counts)
    rank2 <- function(I) {
        if (length(I)==1L) return(1L)
        u <- X[I,1L]-X[I[1L],1L]
        v <- X[I,2L]-X[I[1L],2L]
        if (all(u*v[2L]==v*u[2L])) 2L else 3L
    }
    if (rank2(seq_len(G))!=3L) next
    tested <- tested+1L
    sets <- lapply(seq_len(2^G-2L),function(i) which(as.logical(intToBits(i)[seq_len(G)])))
    ranks <- vapply(sets,rank2,integer(1L))
    mass <- vapply(sets,function(I) sum(counts[I]),integer(1L))
    ratios <- (3L-ranks)/q(n-mass)
    bound <- max(ratios)
    tight <- sets[ratios==bound]
    z <- probe_geometry(data)
    expected_split <- n*bound==3L && all(vapply(tight,function(I)
        rank2(I)+rank2(setdiff(seq_len(G),I))==3L,logical(1L)))
    stopifnot(z$complete,z$split==expected_split,2L*q(z$guard)==n*bound-2L,
              length(z$flats)==length(tight),
              setequal(vapply(z$flats,key,""),vapply(tight,key,"")),
              identical(z$dimensions+1L,vapply(z$flats,rank2,integer(1L))))
}
stopifnot(tested==535L)

# Public replay works from the input. Neither an altered proposal nor
# an omitted tie may be supplied as equivalent evidence.
out <- mleSetPN(six)
stopifnot(out$mle_set=="exact",out$maximizers[[1L]]$family=="Gaussian",
          out$escape=="strict",verifyMLESetPN(six,out))
bad <- out
bad$proof$geometry$certificate$basis$minimum <- "1"
stopifnot(!verifyMLESetPN(six,bad))
bad <- out
bad$flats <- bad$flats[-1]
bad$dimensions <- bad$dimensions[-1]
stopifnot(!verifyMLESetPN(six,bad))
