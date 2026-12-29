library(PrabhakaR)
local({
    old <- options(warn=2L,flint.prec=64L,digits=3L,OutDec=",")
    on.exit(options(old))
    set.seed(117)
    seed <- .Random.seed
    q <- gmp::as.bigq
    guard <- criticalGuardPN
    reject <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
    for (x in list(NULL,numeric(),matrix(numeric(),2,0),matrix(1,1,9),1:1001,
                   c(1,NaN),c(0,Inf),c(0,NA),c("010","011"),factor(1:2),
                   data.frame(i=1:2,z=factor(1:2)),cbind(x=1:3,x=1:3)))
        reject(guard(x))
    for (v in list(-1L,Inf,NA,TRUE,1.5,"1",matrix(0),c(1,2))) {
        reject(guard(1:3,max_work=v))
        reject(guard(1:3,max_flats=v))
    }
    reject(guard())
    reject(guard(1:2,10L))
    reject(guard(1:2,max_f=1L))
    reject(guard(1:2,max_flats=1000001L))
    reject(guard(1:2,max_work=1000000001))
    for (x in list(5,rep(1,9),cbind(1:4,2:5),diag(8))) {
        a <- guard(x)
        stopifnot(a$complete,a$status=="nonspanning",a$restricted=="unbounded",
                  a$affine_rank<a$d,a$affine_rank==a$witness$dimension,
                  identical(a$witness$rows,seq_len(a$n)),
                  all(is.na(c(a$guard,a$lower,a$upper))))
    }
    a <- guard(c(-0,1,0,0),max_work=0,max_flats=0)
    stopifnot(inherits(a,"PN_guard"),a$status=="computed",a$guard=="3/2",
              a$restricted=="unbounded",identical(a$witness$rows,c(1L,3L,4L)),
              a$complete,a$examined==0L,a$work_units==0)
    stopifnot(guard(1:2)$restricted=="critical",guard(1:1000)$guard=="1/1998",
              guard(c(0,0,10,11,12))$guard=="1/3",
              guard(cbind(1:3,c(0,0,2^-1074)))$guard=="1/2")
    X <- cbind(1:8,c(0,0,0,0,0,1,3,7))
    a <- guard(X)
    stopifnot(a$guard=="1/3",a$lower==a$guard,a$upper==a$guard,a$complete,
              a$restricted=="strict",a$witness$dimension==1L,
              identical(a$witness$rows,1:5),length(a$witness$basis)==2L,
              identical(guard(as.data.frame(X)),a),
              guard(cbind(X[8:1,2]*2^900,X[8:1,1]*2^-900))$guard==a$guard,
              guard(X,max_work=a$work_units,max_flats=a$examined)$complete)
    partial <- guard(X,max_flats=1L)
    empty <- guard(X,max_work=0L)
    last <- guard(X,max_work=a$work_units-1)
    stopifnot(empty$reason=="work_limit",empty$examined==0L,empty$lower=="1/7",
              partial$reason=="flat_limit",partial$examined==1L,partial$work_units==16,
              last$reason=="work_limit",last$work_units<=last$max_work,
              partial$lower=="1/3",identical(partial$witness$rows,1:5))
    for (b in list(empty,partial,last)) {
        stopifnot(b$status=="unresolved",!b$complete,is.na(b$guard),
                  q(b$lower)<=q(a$guard),q(b$upper)>=q(a$guard),
                  q(b$lower)<q(b$upper),b$restricted=="undetermined")
    }
    Y <- cbind(1:7,(1:7)^2,as.integer(1:7==7))
    z <- guard(Y,max_work=77L)
    stopifnot(z$guard=="2",z$witness$dimension==2L,z$witness$count==6L,
              z$work_units==77,z$examined==2L,!guard(Y,max_work=76L)$complete)
    for (z in list(a,partial,guard(1))) {
        text <- capture.output(ret <- withVisible(print(z)))
        stopifnot(identical(ret$value,z),!ret$visible,any(grepl(z$status,text,fixed=TRUE)))
    }

    # Independent planar check. Enumerate points and lines through pairs
    # of sites by integer signed area, counting repeated rows.
    P <- as.matrix(expand.grid(0:2,0:1))
    cases <- as.matrix(expand.grid(rep(list(0:2),nrow(P))))
    for (i in seq(2L,nrow(cases),by=7L)) {
        w <- cases[i,]
        sites <- which(w>0L)
        n <- sum(w)
        x <- P[rep(seq_along(w),w),,drop=FALSE]
        b <- guard(x)
        if (length(sites)==1L) {
            stopifnot(b$status=="nonspanning")
            next
        }
        line <- max(utils::combn(sites,2L,FUN=function(ij) {
            A <- sweep(P,2L,P[ij[1L],],"-")
            u <- A[ij[2L],]
            sum(w[A[,1L]*u[2L]==A[,2L]*u[1L]])
        }))
        if (line==n) stopifnot(b$status=="nonspanning")
        else {
            point <- q(max(w))/(n-max(w))
            other <- q(2L*line-n)/(2L*(n-line))
            expected <- if (point>=other) point else other
            stopifnot(b$status=="computed",b$guard==as.character(expected))
        }
    }
    stopifnot(identical(seed,.Random.seed))
    cat("Critical guard geometry, bounds, witnesses and inputs passed.\n")
})
