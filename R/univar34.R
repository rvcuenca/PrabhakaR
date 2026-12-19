# Sufficient Gaussian test, independent of the shape cover and seed.
# A miss returns FALSE and has no effect on any lower endpoint.
.c34_univar <- function(X,g) {
    n <- nrow(X)
    if(ncol(X)!=1L || n<3L || n>12L || g$status=="unbounded")return(FALSE)
    tryCatch(isTRUE(native_complete32(list(n=n,d=1L,family=0L,level=0L,
             bits=128L,univar34=as.numeric(X)))$certified),
             error=function(e) FALSE)
}
