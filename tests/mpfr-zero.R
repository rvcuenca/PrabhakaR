library(PrabhakaR)
options(warn=2L)
m <- pn_model(list(mu=0, Omega=1, family="gaussian"))
ctl <- list(precision_start=192L)
# Same orders and precision as the initial failure in batch-stable.R.
ord <- c(paste0(strrep("0",180),".5"), "0004/0008", "5e-1")
for (lg in c(FALSE,TRUE)) {
    a <- momentPN(ord,m,target="T",log=lg,precision="mpfr",
                  diagnostics=TRUE,control=ctl)
    stopifnot(nrow(a)==3L, all(a$status=="certified"), all(a$exists),
              all(a$value==as.integer(!lg)), all(a$abs_error==0),
              all(Rmpfr::getPrec(a$value)==192L),
              all(Rmpfr::getPrec(a$abs_error)==192L))
    if (lg) stopifnot(identical(attr(a,"log_zero_indices"),1:3))
}
# Certify exact zeros alongside nonzero entries of both signs. Keep the
# divergent row out of rational conversion. For R^2 ~ chi-square(1),
# E[(R^2)^2] = 3 and E[R] = sqrt(2/pi).
v <- momentPN(c(0,2,0,.5,1,-2),m,target="R2",log=TRUE,precision="mpfr",
              diagnostics=TRUE,control=ctl)
zero <- c(1L,3L,5L)
nz <- c(2L,4L)
stopifnot(identical(attr(v,"log_zero_indices"),zero),
          all(v$status[1:5]=="certified"), all(v$value[zero]==0),
          all(v$abs_error[zero]==0), v$value[2]>1, v$value[4]<0,
          all(v$abs_error[nz]>0), all(v$abs_error[nz]<=1e-12),
          v$status[6]=="divergent", v$value[6]==Inf, is.na(v$abs_error[6]))
# Auto promotion must preserve exact rows in their original positions.
for (precision in c("auto","mpfr")) {
    r <- radiusPN(c("-3/2","0","1/3","0","1/8"),m,tol="1e-45",
                  diagnostics=TRUE,precision=precision)
    exact <- c(1L,2L,4L,5L)
    stopifnot(methods::is(r$value,"mpfr"),methods::is(r$abs_error,"mpfr"),
              all(r$status=="certified"),all(r$value[exact]==c(1.5,0,0,.125)),
              all(r$abs_error[exact]==0),r$value[3]>0,r$abs_error[3]>0,
              r$abs_error[3]<=1e-45,
              abs(Rmpfr::.mpfr2bigq(r$value[3])-gmp::as.bigq("1/3"))<=
                  Rmpfr::.mpfr2bigq(r$abs_error[3]))
}
cat("MPFR zero values, zero bounds, mixed signs and automatic promotion passed.\n")
