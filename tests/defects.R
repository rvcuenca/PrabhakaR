library(PrabhakaR)
estimatePN <- utils::getFromNamespace("estimatePN", "PrabhakaR")
options(warn=2)
set.seed(7)
X <- matrix(rnorm(200),100)
for (lab in list(c(a="U",b="V"),structure(c("U","V"),label="study"))) {
    colnames(X) <- lab
    for (family in c("auto","student","ordinary","linked","beta","gaussian")) {
        f <- estimatePN(X, family=family)
        stopifnot(f$replayable,identical(f$variables,c("U","V")),
                  identical(coef(f),f$model),
                  identical(coef(unserialize(serialize(f,NULL))),f$model),
                  summary(f)$statistical$status=="complete",
                  length(dPN(X[1:2,,drop=FALSE],coef(f)))==2L)
    }
}
cat("12 metadata-bearing fits replayed.\n")
set.seed(67)
f <- estimatePN(rt(80,6), family="student")
a <- coef(f)$shape[["a"]]
z <- summary(f,eta=2^-537*sqrt(.65/trigamma(a)))$statistical
stopifnot(z$status=="unresolved",is.na(z$kappa_eta),
          z$fourth_fractional_moment_exists, summary(f)$statistical$status=="complete")
cat("Subnormal summary withheld and normal case retained.\n")
for(a in list(1e-170,1e-200,1e200,2^-615,1e-300,2^-1074,"1e-500")) {
    m <- list(mu=0,Omega=1,family="student",shape=c(a=a))
    l <- dPN(c(0,1),m,log=TRUE,diagnostics=TRUE)
    z <- dPN(c(0,1),m,log=TRUE,method="row_nll", diagnostics=TRUE)
    Q <- gmp::as.bigq
    stopifnot(all(abs(Q(l$value)-Q(z$value))<=Q(l$abs_error)+Q(z$abs_error)),
              all(z$abs_error <= 1e-12))
}
m$shape <- c(a=strrep("9",181))
stopifnot(inherits(try(dPN(0,m,log=TRUE,method="row_nll"),silent=TRUE),"try-error"))
cat("Seven long internal shapes matched and public input cap enforced.\n")
m <- list(mu=0,Omega=1,family="gaussian")
z <- dPN(c(0,40,Inf),m,diagnostics=TRUE)
sub <- z[c(2,3,2),,drop=FALSE]
stopifnot(identical(attr(sub,"rounded_zero"),c(1L,3L)),
          identical(attr(z,"model"),attr(sub,"model")),
          is.null(attr(z[1,,drop=FALSE],"rounded_zero")))
for (pr in c("double","mpfr","auto")) {
    y <- prabhakar_cm(c(0,1),1,1,1,log=TRUE,precision=pr,diagnostics=TRUE)
    stopifnot(is.null(attr(y[2,,drop=FALSE],"log_zero_indices")),
              identical(attr(y[c(2,1,1),,drop=FALSE],"log_zero_indices"),2:3))
}
v <- dPN(0,within(m,mu<-3),diagnostics=TRUE)
plain <- function(y) stopifnot(identical(class(y),"data.frame"),
    is.null(attr(y,"model")),is.null(attr(y,"conversion")),is.null(attr(y,"rounded_zero")))
plain(rbind(z,v))
plain(z["value"])
y <- z
y[1,1] <- 9
plain(y)
y <- z
y$value <- 8
plain(y)
y <- z
y[["value"]] <- 7
plain(y)
cat("Batch metadata is reindexed on subsets and discarded on editing or binding.\n")
# Mixed-precision row-binding must preserve both values and bounds.
k <- function(x) prabhakar_cm(x,1,1,1,precision="auto",diagnostics=TRUE)
a <- k(c(51,52))
b <- k(c(1,2))
stopifnot(is.double(a$value),methods::is(b$value,"mpfr"))
for (mix in list(rbind(a,b),rbind(b,a),rbind(b,a,b),rbind(k(numeric()),a,b),
                 rbind(rbind(a,a),b),rbind(b,rbind(a,a)),
                 rbind(rbind(b,b),a),rbind(a,rbind(b,b)))) {
    stopifnot(identical(class(mix),c("prabhakar_evaluation","data.frame")),
              is.null(attr(mix,"model")),is.null(attr(mix,"conversion")),
              is.null(attr(mix,"rounded_zero")),is.null(attr(mix,"log_zero_indices")))
    stopifnot(methods::is(mix$value,"mpfr"),methods::is(mix$abs_error,"mpfr"))
    for (i in seq_len(nrow(mix))) {
        row <- mix$receipt[[i]]
        stopifnot(mix$value[i]==row$value,mix$abs_error[i]==row$bound)
    }
}
cat("Mixed precision preserved in both row-binding orders.\n")
