library(PrabhakaR)
local({
    old <- options(warn=2L,flint.prec=64L,digits=3L)
    on.exit(options(old))
    f <- get(".pn_existence",envir=asNamespace("PrabhakaR"))
    cyclic <- get(".pn_flat_cyclic",envir=asNamespace("PrabhakaR"))
    Q <- gmp::as.bigq

    # Full affine rank can depend on the last row and on a single
    # subnormal displacement. No floating tolerance is appropriate.
    x <- cbind(c(rep(0,258L),1,1),c(rep(0,258L),1,1))
    stopifnot(f(x)$affine_rank==1L,f(x,Q(1000))$status=="unbounded")
    x[260L,2L] <- 1+2^-52
    stopifnot(f(x)$status=="attained",f(x)$affine_rank==2L)
    y <- cbind(c(1,2,3),c(0,0,2^-1074))
    stopifnot(f(y)$affine_rank==2L,f(y[-3L,,drop=FALSE])$status=="unbounded",
              f(matrix(0,1L,64L))$affine_rank==0L)
    dup <- matrix(c(-0,1,0,2,3,1+2^-52))
    z <- f(dup,Q("1/4"))
    stopifnot(z$reason=="critical_equality",identical(z$witness$rows,c(1L,3L)),
              f(dup,Q("1/4")-Q(2)^-80L)$status=="unbounded",
              f(dup,Q("1/4")+Q(2)^-80L)$status=="attained")

    # Five points on a line in dimension two. The critical a is 1/3.
    x <- cbind(1:8,c(0,0,0,0,0,1,3,7))
    for (y in list(x,x[8:1,],cbind(x[,2]*2^900,x[,1]*2^-900))) {
        a <- Q("1/3")
        z <- f(y,a)
        stopifnot(!cyclic(y),z$reason=="critical_equality",z$complete,
                  z$witness$dimension==1L,z$witness$count==5L,
                  f(y,a-Q(2)^-80L)$status=="unbounded",
                  f(y,a+Q(2)^-80L)$status=="attained")
    }
    z <- f(x,Q("1/3"),max_flats=1L)
    stopifnot(z$reason=="flat_limit",!z$complete,z$status=="undetermined",
              z$examined==1L,z$witness$comparison=="=")
    # A point equality cannot hide a strict excess on a line.
    stopifnot(f(x,Q("1/7"))$status=="unbounded")
    # Six points in a plane and one off it. Expose a higher-order
    # dependence that persists after reversing and rotating the axes.
    t <- 1:7
    y <- cbind(t,t*t,as.integer(t==7L))
    for (x in list(y,y[7:1,3:1])) {
        z <- f(x,Q("3/2"))
        stopifnot(z$status=="unbounded",z$witness$dimension==2L,
                  z$witness$count==6L,z$examined>1L,
                  f(x,Q(2))$reason=="critical_equality",
                  f(x,Q(2)+Q(2)^-80L)$status=="attained")
    }

    # Vandermonde determinants survive modulo the prime. Rescaling
    # by that prime disables the shortcut but leaves the answer intact.
    t <- 1:12
    X <- cbind(t,t*t,t^3)
    Y <- X
    Y[,2] <- Y[,2]*65537
    stopifnot(cyclic(X),!cyclic(Y),f(X,Q("1/2"))$examined==0L,
              f(X,Q("1/2"))$status=="attained",f(Y,Q("1/2"))$status=="attained")
    # Exhaust all 4-point subsets of the 3x3 grid, with integer signed
    # areas providing an independent collinearity test.
    grid <- as.matrix(expand.grid(0:2,0:2))
    sets <- utils::combn(9L,4L)
    for (j in seq_len(ncol(sets))) {
        x <- grid[sets[,j],]
        triple <- any(vapply(1:4,function(i) {
            p <- x[-i,]
            a <- p[2,]-p[1,]
            b <- p[3,]-p[1,]
            a[1]*b[2]==a[2]*b[1]
        },logical(1L)))
        stopifnot(cyclic(x)==!triple,
                  f(x,Q("1/2"))$status==if (triple) "unbounded" else "attained")
    }
    set.seed(22830L)
    X <- matrix(sample(c(-1,1),4000L,replace=TRUE),100L)
    seed <- .Random.seed
    z <- f(X,Q("1/4"))
    stopifnot(z$reason=="work_limit",z$status=="undetermined",!z$complete,
              z$work_units<=1e7,z$examined<10000L,identical(seed,.Random.seed))
    cat("Exact ranks, flat witnesses, modular bounds and budget stops passed.\n")
})
