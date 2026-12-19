library(PrabhakaR)
local({
    old <- options(warn=2L,flint.prec=257L)
    on.exit(options(old))
    # At a=3, eta=1 reduce both endpoints to rational polynomials.
    # The intensity decreases in v on (0,1/2). Bracket it without logs,
    # special functions, or a floating-point solve.
    Q <- gmp::as.bigq
    D <- 1-2^-53
    bracket <- function(linked) {
        lo <- Q(0L)
        hi <- Q(1L)/2L
        for (i in seq_len(148L)) {
            v <- (lo+hi)/2L
            p <- (1L-2L*v)*(if (linked) (1L+v)^2L else 1L-v)
            if (p>Q(D)) lo <- v else hi <- v
        }
        3L-6L*c(hi,lo)^(if (linked) 2L else 1L)
    }
    L <- bracket(TRUE)
    B <- bracket(FALSE)
    stopifnot(L[1L]>B[2L])
    for (k in c(3,3-2^-51)) {
        z <- regionPN(6,1,k,D)
        s <- z$conditioning$scaled
        bounds <- list(L,B,L-Q(k),Q(k)-B[2:1],L-B[2:1])
        stopifnot(z$classification=="exterior",z$conditioning$collapsed,
                  z$conditioning$width>0,identical(dim(s),c(5L,3L)),
                  z$margins[if (k==3) "linked" else "beta"]<0,
                  regionPN(6,1,k,D,display=TRUE)$classification=="unresolved")
        for (j in 1:5) {
            unit <- Q(2L)^as.integer(s[j,"exponent"])
            center <- Q(s[j,"value"])*unit
            radius <- Q(s[j,"abs_error"])*unit
            stopifnot(center-radius<bounds[[j]][1L],center+radius>bounds[[j]][2L],
                      radius>0L, radius<abs(center)/Q(10L)^14L)
        }
    }
    # Exact face and one binary64 step to either side.
    for (linked in c(TRUE,FALSE)) {
        k <- if (linked) 21/8 else 3/2
        d <- if (linked) 25/32 else 3/8
        inward <- if (linked) -2^-51 else 2^-52
        stopifnot(regionPN(6,1,k,d)$classification=="boundary",
                  regionPN(6,1,k+inward,d)$classification=="interior",
                  regionPN(6,1,k-inward,d)$classification=="exterior")
    }
    # A positive beta profile can round to zero. Test strict membership
    # at the two smallest nonnegative representable coordinates.
    for (k in c(0,2^-1074)) {
        z <- regionPN(6,1e-12,k,1e-310)
        s <- z$conditioning$scaled
        stopifnot(z$profiles["beta"]==0,s["beta","exponent"]< -1075,
                  s["beta","value"]>s["beta","abs_error"],
                  (s["margin_beta","value"]>0)==(k>0),
                  z$classification==if (k>0) "interior" else "exterior")
    }
    m <- pn_model(list(mu=0,Omega=1,family="beta",shape=c(a="3",delta="1e-310")))
    z <- regionPN(model=m,eta=1e-12)
    s <- z$conditioning$scaled
    stopifnot(z$classification=="boundary",z$boundary=="beta",
              z$kappa_eta==0,s["beta","value"]>s["beta","abs_error"],
              s["margin_beta","value"]==0,s["margin_beta","abs_error"]==0,
              regionPN(z$nu,z$eta,z$kappa_eta,z$D_eta)$classification=="exterior")
    # Beyond the binary64 range, scaled intervals must separate all signs.
    for (d in c(1-2^-53,1-2^-50,1-2^-45,1e-300,1e-318,2^-1074)) {
        z <- regionPN(20000,10000*(.5-2^-45),0,d)
        s <- z$conditioning$scaled
        stopifnot(z$classification=="exterior",
                  identical(z$conditioning$profile_overflow,c(linked=TRUE,beta=TRUE)),
                  all(is.na(z$profiles)),all(is.na(z$margins)),
                  is.na(z$conditioning$width),is.na(z$conditioning$guard),
                  all(s[,"exponent"]>1024),all(abs(s[,"value"])>s[,"abs_error"]),
                  all(sign(s[,"value"])==c(1,1,1,-1,1)))
    }
    z <- regionPN(2200,1100*(.5-2^-45),.Machine$double.xmax,1e-300)
    stopifnot(z$classification=="interior",is.na(z$profiles["linked"]),
              is.finite(z$profiles["beta"]),all(z$conditioning$scaled[,"value"]>0),
              regionPN(2200,1100*(.5-2^-45),.Machine$double.xmax,1e-300,
                       display=TRUE)$classification=="unresolved")
    for (arg in list(1L,NA,c(TRUE,FALSE),"yes",matrix(TRUE))) {
        err <- tryCatch(regionPN(6,1,2,.5,display=arg),error=identity)
        stopifnot(inherits(err,"PN_error"))
    }
    stopifnot(identical(getOption("flint.prec"),257L))
    cat("Scaled profiles, exact margins, adjacent coordinates, underflow and overflow passed.\n")
})
