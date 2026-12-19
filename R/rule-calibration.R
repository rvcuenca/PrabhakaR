# Embedded rule E, based on PNrecover 0.2.0.9002.
.pn_summary <- function(g,d) {
    y <- g$y - g$working_log_scale - log(d/2)
    z <- colMeans(exp(outer(y,1i*c(.09,.25,.5,.82,1.3,2))))
    k <- length(y)
    a <- sort(y)
    c(Re(z),Im(z),mean(y),a[k],a[k-2L],a[k-floor(k*.06)],a[k-floor(k*.16)],a[ceiling(k*.5)])
}

# Fixed regression of canonical and unified loss on empirical Mellin summaries.
.pn_decision <- function(g, d, family) {
    n <- length(g$y)
    obs <- .pn_summary(g,d)
    indicator <- as.numeric(.pn_families == family)
    forward <- function(p) {
        z <- asinh((obs-p[[1]][d,])*sqrt(n)/p[[2]][d,])/2
        x <- c(z,(log(n)-5.3)/1.2,(log(d)-1.1)/.8,indicator)
        for (j in c(3L,5L,7L)) {
            x <- drop(x %*% p[[j]])+p[[j+1L]]
            if (j<7L) x <- x*plogis(x)
        }
        x
    }
    draws <- vapply(.pn_calibration, forward, numeric(11L))
    z <- rowMeans(draws)
    if (!all(is.finite(z))) stop("Nonfinite calibration output.")
    if (any(abs(z[1:3])>12) || abs(z[4L])>7) return(NULL)
    score <- exp(z[7:11]-max(z[7:11]))
    score <- setNames(score/sum(score), .pn_families)
    diagnostic <- list(rule="calibrated", shape_scores=if(family=="auto")score else NULL,
                       gaussian_contrast=if(family=="auto")z[6L] else NULL,
                       score_spread=if(family=="auto")diff(range(draws[6L,])) else NULL)
    a <- exp(z[1L])
    b <- exp(z[2L])
    w <- plogis(z[3L])
    if (family=="auto") family <- if (z[6L] < -.10) "gaussian" else "ordinary"
    xi <- switch(family,gaussian=numeric(),student=c(a=a),linked=c(a=a,c=w/a),
                 beta=c(a=a,delta=a*exp(-z[3L])),
                 ordinary=c(a=a,b=b,alpha=w*b/max(a,b)))
    s <- g$working_log_scale + z[if(family=="gaussian")5L else 4L]
    list(family=family,xi=xi,abc=.pn_as_abc(family,xi),s=s,diagnostic=diagnostic)
}
