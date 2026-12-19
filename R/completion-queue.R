# Engines 9033 through 9037 use the same heap order. Import a saved heap
# in place, including ties. Reinsert only after a lift changes a key.
# A checkpoint stores the ordered cells, never the working environment.
.completion_queue <- function(queue) {
    q <- gmp::as.bigq
    size <- length(queue)
    heap <- new.env(hash=TRUE,parent=emptyenv())
    for(i in seq_len(size))heap[[as.character(i)]] <- queue[[i]]
    queue <- NULL
    before <- function(a,b) {
        if(identical(a$lb,b$lb))return(a$depth<b$depth)
        q(a$lb)<q(b$lb)
    }
    pop <- function(){
        v <- heap[["1"]]
        end <- heap[[as.character(size)]]
        rm(list=as.character(size),envir=heap)
        size <<- size-1L
        if(size){
            k <- 1L
            while(k<=size%/%2L){
                j <- k+k
                if(j<size && before(heap[[as.character(j+1L)]],heap[[as.character(j)]]))
                    j <- j+1L
                if(!before(heap[[as.character(j)]],end))break
                heap[[as.character(k)]] <- heap[[as.character(j)]]
                k <- j
            }
            heap[[as.character(k)]] <- end
        }
        v
    }
    push <- function(node){
        if(size==.Machine$integer.max).bad("Queue size limit.","resource_limit")
        size <<- size+1L
        k <- size
        while(k>1L){
            j <- k%/%2L
            v <- heap[[as.character(j)]]
            if(!before(node,v))break
            heap[[as.character(k)]] <- v
            k <- j
        }
        heap[[as.character(k)]] <- node
    }
    rebuild <- function(nodes) {
        size <<- 0L
        for (node in nodes) push(node)
        invisible(NULL)
    }
    list(push=push, pop=pop, size=function()size, heap=heap, rebuild=rebuild,
         snapshot=function()lapply(seq_len(size),function(i)heap[[as.character(i)]]))
}

# Keep pricing separate from the version-specific choice of the next cell.
.completion_gaussian <- function(level,n,d,g) {
    if(is.na(level)||level>(.Machine$integer.max-160)/32)
        .bad("Gaussian precision limit.","resource_limit")
    native_complete32(list(n=n,d=d,detS=g$detS,R=g$R,family=0L,
                           bits=as.integer(160+32*level),level=0L))
}

# Use unbounded integer counters and compare rational endpoints before
# computing the digest. Earlier FIFO records have a different field set.
.completion_commit <- function(z,priced,bounded,radial,done,l,u,gl,eps) {
    for(k in c("priced","bounded","radial","events")){
        v <- switch(k,priced=priced,bounded=bounded,radial=radial,events=done)
        z[[k]] <- as.character(gmp::as.bigz(z[[k]])+v)
    }
    z$lower <- as.character(l)
    z$upper <- as.character(u)
    z$gaussian_lower <- as.character(gl)
    z$gap <- as.character(u-l)
    z$global_value_certified <- isTRUE(u-l<=eps)
    z$status <- if(z$global_value_certified)"value_certified" else "open_gap"
    z$checksum <- .tree_digest(z)
    z
}
