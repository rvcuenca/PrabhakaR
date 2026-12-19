library(PrabhakaR)
certifyPN <- utils::getFromNamespace("certifyPN", "PrabhakaR")
verifyPN <- utils::getFromNamespace("verifyPN", "PrabhakaR")
fails <- function(expr) inherits(try(force(expr),silent=TRUE),"try-error")
x <- c(-3,-2,-0.5,0,1,3,5)
sh <- c(a=3,c=.1)
s <- certifyPN(x,"student")
f <- certifyPN(x,"linked",shape=sh)
e <- certifyPN(x,"student",extended=TRUE)
for(z in list(s,f,e)) {
    stopifnot(z$global_value_certified,!z$global_optimality_certified,z$attainment=="attained",
              z$status=="value_certified",z$gap>=0,z$gap<=0.01,
              gmp::as.bigq(z$upper)-gmp::as.bigq(z$lower)<=gmp::as.bigq(z$gap),
              100L*gmp::as.bigq(z$gap)<=1L)
}
stopifnot(verifyPN(x,s,"student"),verifyPN(x,e,"student",extended=TRUE),
          verifyPN(x,f,"linked",shape=sh),
          !verifyPN(x,s,"student",extended=TRUE),!verifyPN(x,e,"student"),
          !verifyPN(x,f,"linked",shape=sh+c(0,1e-14)),!verifyPN(x,s,"unrestricted"),
          !verifyPN(rev(x),s,"student"),!verifyPN(x+1,s,"student"),
          !verifyPN(x,NULL,"student"),!verifyPN(x,s,"student",seconds=1e-12))
for (edit in c("lower","upper","gap","model","mesh","scope","data","field","global")) {
    z <- s
    if (edit=="lower") z$lower <- z$upper
    if (edit=="upper") z$upper <- z$lower
    if (edit=="gap") z$gap <- 0
    if (edit=="model") {
        z$model$Omega <- z$model$Omega*2
        z$model$check$Omega <- z$model$Omega
    }
    if (edit=="mesh") z$proof$mesh <- z$proof$mesh[-2L]
    if (edit=="scope") z$domain$a_range[1] <- 0
    if (edit=="data") z$proof$data[1] <- 0
    if (edit=="field") z$proof$existence <- NULL
    if (edit=="global") z$global_optimality_certified <- TRUE
    stopifnot(!verifyPN(x,z,"student"))
}
z <- e
z$proof$tail_lower <- z$upper
stopifnot(!verifyPN(x,z,"student",extended=TRUE))
z <- f
z$proof$weights[1,1] <- 0
stopifnot(!verifyPN(x,z,"linked",shape=sh))
z <- f
z$proof$weights <- NULL
stopifnot(!verifyPN(x,z,"linked",shape=sh))
o <- certifyPN(x,"student",max_steps=3L)
u <- certifyPN(x,"unrestricted")
t <- certifyPN(x,"student",seconds=1e-12)
stopifnot(o$status=="open_gap",!o$global_value_certified,!verifyPN(x,o,"student"),
          t$status=="timeout",!t$global_value_certified,
          u$status=="unbounded",!u$global_value_certified,is.null(u$model),
          certifyPN(cbind(left=x,right=x),"student")$status=="unbounded",
          certifyPN(c(1,1,1,1,2,3),"student")$status=="unbounded",
          certifyPN(c(1,1,1,2,3,4),"student")$status=="undetermined",
          fails(certifyPN(c(x,Inf),"student")),fails(certifyPN(NA_real_,"student")),
          fails(certifyPN(numeric(),"student")),fails(certifyPN(x,"stud")),
          fails(certifyPN(x,"student",shape=sh)),fails(certifyPN(x,"student",max_steps=2L)),
          fails(certifyPN(x,"linked",shape=c(a=2,c=.5))),
          fails(certifyPN(x,"ordinary",shape=c(a=1,delta=.1,alpha=1))),
          fails(certifyPN(x,"beta",shape=c(a=.5,delta=.2))),
          fails(certifyPN(x,"beta",shape=c(a=1,a=.2))),
          fails(certifyPN(x,"linked",shape=sh,extended=TRUE)),
          fails(certifyPN(x,"student",bits=99)),fails(certifyPN(x,"student",seconds=Inf)),
          fails(certifyPN(x,"student",ext=TRUE)),fails(certifyPN(x,"student",max_steps=3.5)))
y <- data.frame(obs=x)
stopifnot(verifyPN(y,certifyPN(y,"student"),"student"))
