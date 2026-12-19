library(PrabhakaR)
pPN1 <- utils::getFromNamespace("pPN1", "PrabhakaR")
qPN1 <- utils::getFromNamespace("qPN1", "PrabhakaR")
options(warn=2L)
set.seed(90719L)
stream <- .Random.seed
prec <- getOption("flint.prec")
m <- pn_model(list(mu=c(X=1,Y=-3), Omega=diag(c(1,4)),
                   family="student", shape=c(a="1/2")))

# A named contrast and offset preserve the active law.
q <- projectPN(m,c(X=2,Y=-1),b=c(score=-5),diagnostics=TRUE)
p <- q$model
stopifnot(q$exact, q$location_error2=="0", q$scatter_error2=="0",
          identical(p$variables,"score"), p$mu==0, p$Omega[1,1]==8,
          identical(p$shape,m$shape), identical(pn_model(p),p),
          identical(p$conversion$status,"projected"), pPN1(0,p)==.5,
          abs(qPN1(.75,p)-sqrt(8))<1e-12)
u <- projectPN(m,subset=c("Y","X"))
stopifnot(identical(u$variables,c("Y","X")), all(u$mu==c(-3,1)),
          all(u$Omega==diag(c(4,1))), identical(u$shape,m$shape))

# Exact 3-4-5 triangle and center on the mean-one precision scale.
x <- rbind(center=c(X=1,Y=-3),far=c(X=4,Y=5),other=c(X=-2,Y=-11))
y <- radiusPN(x,m)
sq <- radiusPN(as.data.frame(x),m,squared=TRUE,diagnostics=TRUE)
z <- radiusPN(x,m,log=TRUE)
stopifnot(identical(names(y),rownames(x)),all(y==c(0,5,5)),
          identical(sq$label,rownames(x)),identical(sq$index,1:3),
          all(sq$status=="certified"),all(sq$value==c(0,25,25)),
          z[1]==-Inf,all(abs(z[-1]-log(5))<1e-12))
ex <- radiusPN(c(X="1",Y="-7/3"),m,tol="1e-40",diagnostics=TRUE)
stopifnot(methods::is(ex$value,"mpfr"),ex$status=="certified",
          abs(as.numeric(ex$value)-1/3)<1e-15,ex$abs_error<=1e-40)
bad <- radiusPN(c(2,-1),m,tol="1e-40",precision="double",diagnostics=TRUE)
stopifnot(bad$status=="unresolved",is.na(bad$value),is.na(bad$abs_error))
for (expr in as.list(expression(
    projectPN(m), projectPN(m,c(1,1),subset=1), projectPN(m,c(Y=1,X=0)),
    projectPN(m,rbind(c(1,1),c(-2,-2))), projectPN(m,subset=c(1,1)),
    projectPN(m,subset="x"),projectPN(m,diag(2),b=0),
    projectPN(m,sub=1), radiusPN(c(Y=2,X=1),m), radiusPN(c(NA,0),m),
    radiusPN(c(1,Inf),m), radiusPN(c("1","1/0"),m), radiusPN(1,m),
    radiusPN(x,m,sq=TRUE), radiusPN(x,m,model=)
))) stopifnot(inherits(tryCatch(eval(expr),error=identity),"error"))
stopifnot(identical(.Random.seed,stream),identical(getOption("flint.prec"),prec))
cat("Projection and observed radius checks passed.\n")
