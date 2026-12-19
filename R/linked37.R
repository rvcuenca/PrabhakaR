# A second cover of a linked shape rectangle. Each lower bound includes
# every relevant geometry. Pending heap cells can therefore share it.
.c37_region <- function(z,node,bits,splits,upper=NULL,eps=gmp::as.bigq("1/100")){
    q <- gmp::as.bigq
    cache <- new.env(parent=emptyenv())
    price <- function(cell){
        if(length(cache)>508L)cache <<- new.env(parent=emptyenv())
        v <- tryCatch(.c35_test(z,cell,bits,cache),error=function(e)NULL)
        if(is.null(v) || q(v$lb)>q(v$ub))return(NULL)
        if(!is.null(cell$lb))v$lb <- as.character(max(q(cell$lb),q(v$lb)))
        if(q(v$lb)>q(v$ub))return(NULL)
        cell$lb <- v$lb
        cell$axis <- v$axis
        list(cell=cell,price=v)
    }
    node$gd <- node$sd <- 0L
    a <- price(node)
    if(is.null(a))return(NULL)
    best <- a$price
    live <- list(a$cell)
    steps <- 0L
    repeat {
        b <- q(vapply(live,function(v)v$lb,""))
        lb <- min(b)
        u <- if(is.null(upper))q(best$ub) else min(upper,q(best$ub))
        if(u-lb<=eps || steps>=splits)break
        j <- which(b==lb)[1L]
        x <- live[[j]]
        i <- x$axis
        w <- q(x$h)-q(x$l)
        if(max(w)==0L)break
        if(w[i]==0L || x$sd%%8L==7L)i <- which(w==max(w))[1L]
        mid <- .c34_mid(x$l[i],x$h[i],TRUE)
        x$sd <- x$sd+1L
        y <- x
        x$h[i] <- y$l[i] <- mid
        left <- price(x)
        right <- price(y)
        if(is.null(left)||is.null(right))break
        for(v in list(left$price,right$price))if(q(v$ub)<q(best$ub))best <- v
        live[[j]] <- left$cell
        live[[length(live)+1L]] <- right$cell
        steps <- steps+1L
    }
    best$lb <- as.character(lb)
    best$subdivisions <- steps
    if(steps>0L)best$method <- "linked"
    best
}

# A promoted 9036 checkpoint can contain thousands of descendants of a
# poorly priced linked root. Reprice the full ancestor at most once.
.c37_ancestor <- function(z,eps){
    q <- gmp::as.bigq
    if(is.null(z[["pin"]]) || z$geometry$status!="strict" || nrow(z$data)>64L ||
       length(z$queue)+length(z$stack)<64L)return(NULL)
    root <- z$roots34[["linked"]]
    if(is.null(root))return(NULL)
    cells <- c(z$queue,z$stack)
    if(sum(vapply(cells,function(v)v$f==2L,logical(1)))<64L)return(NULL)
    node <- list(f=2L,l=root$l[1:2],h=root$h[1:2])
    bits <- as.integer(min(2048,max(160,104-.c34_log(eps))))
    .c37_region(z,node,bits,64L,q(z$upper),eps)
}
