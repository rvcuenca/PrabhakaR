library(PrabhakaR)
tests <- list(point=c(0,0,0,1),constant=c(2,2),sym=c(0,0,0,-1,1),shell=c(0,0,-1,1),
   gs=c(0,0,1),site=c(0,0,10,11,12),equal=c(0,1),line=c(0,1,2),spaced=1:30,
   symm2=rbind(matrix(0,4,2),diag(2),-diag(2)),
   flat=cbind(1:8,c(0,0,0,0,0,1,3,7)),r3=cbind(1:7,(1:7)^2,as.integer((1:7)==7)),
   cd=rbind(cbind(1:11,matrix(0,11,6)),cbind(0,diag(6))),
   square=as.matrix(expand.grid(0:1,0:1)),i4=rbind(c(0,0),c(1,0),c(0,1),c(2,1)),
   xy=rbind(c(0,0),c(0,0),cbind(10+0:4,(0:4)^2)),arbsym=c(-4,-1,rep(0,4),1,4),
   ax=rep(0:1,c(584,275)),bx=rep(0:1,c(395,186)),tricky=c(0,0,0,1,2),
   simplex=rbind(c(0,0),diag(2)),splt=rbind(matrix(c(0,1),2,2,byrow=TRUE),cbind(1:4,0)))
local({
    set.seed(1037)
    seed <- .Random.seed
    check <- function(x,status,reason,...) {
        a <- attainmentPN(x,...)
        stopifnot(inherits(a,"PN_attainment"),a$status==status,a$reason==reason,
                  identical(a$geometry,criticalGuardPN(x,max_flats=a$geometry$max_flats,
                                                       max_work=a$geometry$max_work)),
                  identical(a$guard,a$geometry$guard),
                  identical(verifyAttainmentPN(x,unserialize(serialize(a,NULL))),
                            status!="unresolved"))
        out <- capture.output(ret <- withVisible(print(a)))
        stopifnot(identical(ret$value,a),!ret$visible,any(grepl(reason,out,fixed=TRUE)))
        invisible(a)
    }
    yes <- function(x,r,...) check(x,"attained",r,...)
    no <- function(x,r,...) check(x,"nonattained",r,...)
    unsure <- function(x,r,...) check(x,"unresolved",r,...)
    check(tests$constant,"unbounded","rank_deficient")
    no(tests$point,"frequent_site")
    # A critical line in dimension seven, without a critical point.
    z <- no(tests$cd,"critical_codimension")
    stopifnot(z$guard=="5",z$evidence$dimension==1L)
    no(tests$sym,"symmetric_threshold")
    no(tests$symm2,"symmetric_threshold")
    yes(tests$shell,"symmetric_shell")
    yes(tests$gs,"site_shell")
    # Adjacent fractions of order 1000, on opposite sides of the cut.
    yes(tests$ax,"site_shell")
    no(tests$bx,"site_threshold")
    yes(tests$simplex,"gaussian_radii")
    yes(tests$equal,"gaussian_radii")
    yes(tests$splt,"split_flats")
    yes(tests$square,"one_relation")
    yes(tests$line,"line_spacing")
    yes(tests$spaced,"line_spacing",max_windows=0L)
    yes(c(3,100,500,1,5,5,2),"line_derivative")
    yes(tests$site,"point_projection")
    yes(tests$xy,"point_projection")
    z <- yes(c(0,0,999,1000,1001,-50,4050),"student_escape")
    stopifnot(z$evidence$factor==256L)
    yes(tests$tricky,"gaussian_escape")
    z <- yes(tests$i4,"gaussian_escape",max_windows=12)
    stopifnot(z$windows==12L)
    unsure(tests$i4,"window_limit",max_windows=11L)
    unsure(rbind(c(0,0),c(0,0),c(-1,0),c(1,0),c(0,1),c(-2,-3),c(3,2)),
           "singular_window")
    # A line with five observations ties with a point of count two.
    Y <- rbind(c(0,0),c(0,0),cbind(1:3,0),c(4,1),c(5,3),c(6,7))
    u <- unsure(Y,"no_certificate")
    stopifnot(u$guard=="1/3",u$windows==0L)
    unsure(tests$arbsym,"no_certificate")
    unsure(tests$r3,"no_certificate")
    unsure(tests$flat,"flat_limit",max_flats=0L)
    unsure(tests$flat,"work_limit",max_work=0L)
    stopifnot(identical(seed,.Random.seed))

    x <- data.frame(a=c(0,0,0,1))
    z <- no(x,"frequent_site")
    stopifnot(!verifyAttainmentPN(x[4:1,,drop=FALSE],z),
              !verifyAttainmentPN(data.frame(b=x$a),z),
              !verifyAttainmentPN(x,NULL),!verifyAttainmentPN(x,unclass(z)))
    for (field in names(z)) {
        bad <- z
        bad[[field]] <- NULL
        stopifnot(!verifyAttainmentPN(x,bad))
    }
    bad <- z
    bad$status <- "attained"
    stopifnot(!verifyAttainmentPN(x,bad))
    bad <- z
    bad$geometry$witness$rows <- 2:4
    stopifnot(!verifyAttainmentPN(x,bad))
    bad <- z
    bad$max_windows <- -1L
    stopifnot(!verifyAttainmentPN(x,bad))
    reject <- function(x) stopifnot(inherits(try(force(x),silent=TRUE),"try-error"))
    reject(attainmentPN())
    reject(verifyAttainmentPN(x))
    reject(attainmentPN(c(0,NA)))
    reject(attainmentPN(x,0L))
    reject(attainmentPN(x,max_wind=0L))
    reject(verifyAttainmentPN(x,z,extra=TRUE))
    for (v in list(NA,Inf,1.5,-1L,TRUE,"1",c(1,2),matrix(1),1000001L))
        reject(attainmentPN(x,max_windows=v))
    cat("Attainment, nonattainment, refusal and replay tests passed.\n")
})
