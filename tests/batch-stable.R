library(PrabhakaR)
qPNrad <- utils::getFromNamespace("qPNrad", "PrabhakaR")
pPN1 <- utils::getFromNamespace("pPN1", "PrabhakaR")
qPN1 <- utils::getFromNamespace("qPN1", "PrabhakaR")
options(warn=2)
m <- pn_model(list(family="gaussian",mu=0,Omega=1))
check_error <- function(expr,code="INVALID_INPUT") {
    e <- tryCatch(force(expr),error=identity)
    stopifnot(inherits(e,"PN_error"),identical(e$status,code),is.character(e$reason),
              nzchar(e$reason))
}
check_error(prabhakar_cm(1,1,1))
check_error(prabhakar_cm(1,1,1,NA_real_))
funs <- list(function(x,...) momentPN(x,m,target="T",...), function(x,...) posteriorPN(x,m,...),
             function(x,...) radiusPN(x,m,...),function(x,...) dPNrad(x,m,...),
             function(x,...) pPNrad(x,m,...),function(x,...) pPN1(x,m,...),
             function(x,...) qPN1(x,m,...),function(x,...) qPNrad(x,m,...))
for (f in funs) {
    for (ctl in list(list(precision_start=63L),list(precision_step=0),
                 list(precision_max=127L),list(precision_start=1.5),
                 list(max_seconds=NA_real_),list(max_seconds=3601),list(unknown=2),
                 list(precision_max=2048,precision_max=2048))) check_error(f(.5,control=ctl))
    for (s in list("1e-4097",strrep("1",181),paste0("1/",strrep("1",181))))
        check_error(f(s),"RESOURCE_EXHAUSTED")
    for (s in list("1/0","0.5x",NA_real_,NaN)) check_error(f(s))
    vals <- f(c(paste0(strrep("0",180),".5"),"0004/0008","5e-1"), precision="mpfr",
              control=list(precision_start=192L),diagnostics=TRUE)
    stopifnot(methods::is(vals$value,"mpfr"),all(vals$value==vals$value[1]),
              all(vals$status=="certified"),all(vals$abs_error>=0))
}
cat("Common batch diagnostics, precision, exact text and control errors passed.\n")
