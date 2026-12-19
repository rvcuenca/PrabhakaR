library(PrabhakaR)
allocatePN <- utils::getFromNamespace("allocatePN", "PrabhakaR")
options(warn=2L, warnPartialMatchDollar=TRUE)

# The last funded scalar request must reach the upward shape trial.
# A repeated lower endpoint used to consume it for exact text shapes.
x <- -3:3
challenge <- function(a, strategy) {
    initial <- list(mu=20, Omega=1, family="student", shape=c(a=a))
    other <- list(mu=0, Omega=2, family="student", shape=c(a=a))
    allocatePN(x, initial, scope="bounded", bounds=list(a=c(.5,2)),
               starts=list(other=other), auto=0L, max_iter=1L, polish=0L,
               budget=5L, strategy=strategy)
}
Q <- gmp::as.bigq
for (s in c("adaptive","balanced","sequential","progress")) {
    z <- challenge(.5,s)
    f <- z$fits$other
    stopifnot(z$spent==5L, z$selected=="other", z$protection=="improved",
              f$status=="candidate", f$evaluations==3L, f$iterations==1L,
              identical(f$trace$move,c("start","EM","shape_a")),
              Q(f$trace$lower[2L])-Q(f$trace$upper[3L])>Q("1/2"))
    for (a in c("0.5","1/2","5e-1")) {
        u <- challenge(a,s)
        stopifnot(identical(u$work,z$work), identical(u$allocation,z$allocation),
                  identical(u$comparison,z$comparison), identical(u$selected,z$selected),
                  identical(u$fits$other$trace,f$trace))
    }
    # This point rounds to 1/2 but is strictly above it. Its downward
    # trial must still be charged, so no upward trial can now be funded.
    y <- challenge("0.500000000000000000000000000001",s)
    h <- y$fits$other
    stopifnot(y$spent==5L, h$reason=="budget_limit", h$evaluations==3L,
              identical(h$trace$move,c("start","EM")),
              Q(h$trace$lower[2L])-Q(f$trace$upper[3L])>Q("1/2"))
}

# Each active coordinate is polled once from each face. The two
# representations agree exactly, including every accepted enclosure.
shapes <- list(student=c(a=.5), linked=c(a=.5,c=.25),
               beta=c(a=.5,delta=1), ordinary=c(a=.5,alpha=.5,delta=1))
cases <- 0L
for (family in names(shapes)) {
    p <- list(mu=0, Omega=2, family=family, shape=shapes[[family]])
    for (key in names(p$shape)) {
        v <- p$shape[[key]]
        q <- p
        q$shape <- as.list(q$shape)
        q$shape[[key]] <- as.character(Q(v))
        for (interval in list(c(v,1.5*v),c(.5*v,v))) {
            box <- stats::setNames(list(interval),key)
            fit <- function(m) fitPN(x,m,scope="bounded",bounds=box,max_iter=1L)
            a <- fit(p)
            b <- fit(q)
            stopifnot(a$status=="candidate", b$status=="candidate",
                      a$evaluations==3L, b$evaluations==3L,
                      identical(a$trace,b$trace), identical(a$reason,b$reason))
            cases <- cases+1L
        }
    }
}
stopifnot(cases==16L)
cat("Passed 16 shape face pairs and four capped exact-input comparisons with near-face controls.\n")
