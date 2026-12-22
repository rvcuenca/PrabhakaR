# Run from a writable directory: Rscript /path/compare.R /path/reference output-dir
# Independent reference executable from reference.cpp; see BENCHMARK.md.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L, file.exists(args[1L]))
dir.create(args[2L], recursive=TRUE, showWarnings=FALSE)
out <- normalizePath(args[2L])
stopifnot(packageVersion("PrabhakaR")=="0.2.1",
          packageVersion("MittagLeffleR")=="0.4.1")
suppressPackageStartupMessages(library(Rmpfr))
suppressPackageStartupMessages(library(gmp))
options(digits=17, warn=1)
set.seed(271828)
shapes <- data.frame(
  shape=c("exp","exp_general","beta","beta_uniform","erfcx","cancel_half",
          "ordinary","cancel_threequarters","cancel_gamma2","near_cancel",
          "near_alpha1","small_alpha_cancel","small_alpha_ordinary",
          "small_gamma","large_gamma","large_beta"),
  a=c(1,1,1,1,.5,.5,.75,.75,.75,.75,1-2^-10,.25,.25,.875,.75,.875),
  b=c(1,2.5,1.5,2,1,.5,1.5,.75,1.5,1.5+2^-20,1,.25,1,1,6+2^-10,16),
  g=c(1,2.5,.5,1,1,1,1.5,1,2,2,1,1,2,2^-10,8,.5))
grid <- do.call(rbind,lapply(seq_len(nrow(shapes)),function(i){
  s <- shapes[i,]
  xs <- c(0,2^-40,1/8,1,4)
  if(s$a>=.5) xs <- c(xs,8,16)
  if(s$a>=.75) xs <- c(xs,32,64)
  if(s$a==1 || s$shape %in% c("erfcx","cancel_half"))
    xs <- sort(unique(c(xs,32,64,256,1024,1e6)))
  cbind(s,x=xs)
}))
rownames(grid) <- NULL
grid$id <- sprintf("c%03d",seq_len(nrow(grid)))
stopifnot(all(grid$a>0 & grid$a<=1 & grid$b>=grid$a*grid$g & grid$g>0),
          !anyDuplicated(grid[c("a","b","g","x")]))
write.csv(grid,file.path(out,"grid.csv"),row.names=FALSE)
# 17 significant digits with round-trip binary64 fidelity, including near seams.
refin <- file.path(out,"reference-input.txt")
writeLines(with(grid,sprintf("%s %.17g %.17g %.17g %.17g",id,a,b,g,x)),refin)
refout <- file.path(out,"reference.csv")
stopifnot(system2(normalizePath(args[1L]),stdin=refin,stdout=refout)==0L)
ref <- read.csv(refout,colClasses="character")
stopifnot(identical(ref$id,grid$id))
# Exact dyadic reference endpoints. Compare using exact rational arithmetic,
# not an approximate floating midpoint. Approximate error magnitudes for display.
dyadic <- function(m,e) {
  q <- gmp::as.bigq(m)
  p <- gmp::as.bigz(2)^abs(as.integer(e))
  if(as.integer(e)>=0) q*p else q/p
}
bounds <- function(i,log=FALSE) {
  p <- if(log) "log" else ""
  list(lo=dyadic(ref[[paste0(p,"lo_m")]][i],ref[[paste0(p,"lo_e")]][i]),
       hi=dyadic(ref[[paste0(p,"hi_m")]][i],ref[[paste0(p,"hi_e")]][i]))
}
qmax <- function(a,b) if(a>b) a else b
qmin <- function(a,b) if(a<b) a else b
# Measure bounds with exact rationals; numeric displays of very small
# upper errors can underflow. Log10 error retains scale.
cutoff <- as.bigq(1,10^12)
relcut <- as.bigq(1,10^8)
exactq <- function(value) {
  if(!inherits(value,"mpfr")) return(as.bigq(value))
  # Exact binary significand at the item's stored precision.
  s <- format(value,base=2,scientific=TRUE,digits=getPrec(value))
  parts <- strsplit(s,"e",fixed=TRUE)[[1]]
  neg <- startsWith(parts[1],"-")
  significand <- sub("^-","",parts[1])
  dot <- regexpr(".",significand,fixed=TRUE)[1]
  digits <- gsub(".","",significand,fixed=TRUE)
  m <- as.bigz(paste0("0b",digits))
  if(neg) m <- -m
  ans <- dyadic(as.character(m),as.integer(parts[2])-(nchar(significand)-dot))
  stopifnot(mpfr(ans,getPrec(value))==value)
  ans
}
score <- function(value,bnd,linear) {
  v <- exactq(value)
  err <- qmax(abs(v-bnd$lo),abs(v-bnd$hi))
  elow <- if(v>=bnd$lo && v<=bnd$hi) as.bigq(0) else
    qmin(abs(v-bnd$lo),abs(v-bnd$hi))
  relative <- if(linear) err/bnd$lo else NULL
  log10err <- if(err==0) -Inf else as.numeric(log10(mpfr(err,128)))
  list(abs_upper=as.numeric(err),abs_lower=as.numeric(elow),
       log10_abs_upper=log10err,
       rel_upper=if(linear) as.numeric(relative) else NA_real_,
       log10_rel_upper=if(linear && relative>0) as.numeric(log10(mpfr(relative,128))) else
         if(linear) -Inf else NA_real_,
       abs_pass=err<=cutoff,
       matched=if(linear) (err<=cutoff && relative<=relcut) else NA)
}
guard <- function(f) {
  warnings <- character()
  start <- Sys.time()
  setTimeLimit(cpu=10,elapsed=10,transient=TRUE)
  on.exit(setTimeLimit(cpu=Inf,elapsed=Inf,transient=FALSE))
  z <- tryCatch(withCallingHandlers(f(),warning=function(w) {
    warnings <<- c(warnings,conditionMessage(w)); invokeRestart("muffleWarning")
  }), error=function(e) e)
  elapsed <- as.numeric(difftime(Sys.time(),start,units="secs"))
  list(result=z, elapsed=elapsed, warnings=paste(warnings,collapse=" | "))
}
fcall <- function(s,method,diagnostics=FALSE) {
  if(method=="mlf" || method=="mlf_log") {
    v <- MittagLeffleR::mlf(-s$x,s$a,s$b,s$g)
    if(method=="mlf_log") {
      if(any(!is.finite(v)|v<=0)) stop("nonpositive or nonfinite linear result")
      log(v)
    } else v
  } else PrabhakaR::prabhakar_cm(s$x,s$a,s$b,s$g,
               log=method=="pn_log", diagnostics=diagnostics)
}
methods <- c("pn","mlf","pn_log","mlf_log")
rows <- vector("list",nrow(grid)*length(methods))
j <- 0L
for(i in seq_len(nrow(grid))) {
  s <- grid[i,]
  for(method in sample(methods)) {
    j <- j+1L
    ispn <- startsWith(method,"pn")
    linear <- !endsWith(method,"log")
    bnd <- bounds(i,!linear)
    z <- guard(function() fcall(s,method,ispn))
    val <- err <- NA_real_; status <- "ok"; msg <- ""
    coverage <- "not_applicable"; bound_tol <- NA
    sc <- list(abs_upper=NA_real_,abs_lower=NA_real_,log10_abs_upper=NA_real_,
               rel_upper=NA_real_,log10_rel_upper=NA_real_,abs_pass=NA,matched=NA)
    if(inherits(z$result,"error")) {
      status <- "error"; msg <- conditionMessage(z$result)
    } else {
      val <- if(ispn) z$result$value else z$result
      if(ispn) err <- z$result$abs_error
      if(length(val)!=1 || !is.numeric(val) || !is.finite(val)) {
        status <- "nonfinite"
      } else {
        sc <- score(val,bnd,linear)
        if(linear && val<0) status <- "negative"
        if(linear && val==0) status <- "zero_positive_target"
        if(ispn) {
          if(length(err)!=1 || !is.finite(err) || err<0) coverage <- "invalid_bound"
          else {
            v <- as.bigq(val); e <- as.bigq(err)
            coverage <- if(v-e<=bnd$lo && v+e>=bnd$hi) "encloses_reference" else
              if(v+e<bnd$lo || v-e>bnd$hi) "disjoint" else "overlap_inconclusive"
            bound_tol <- e<=cutoff
          }
        }
      }
    }
    rows[[j]] <- data.frame(s,method,status,value=as.numeric(val),reported_bound=as.numeric(err),
       value_hex=sprintf('%a',as.numeric(val)),bound_hex=sprintf('%a',as.numeric(err)),
       coverage,bound_tol,as.data.frame(sc),elapsed_seconds=z$elapsed,
       warnings=z$warnings,message=msg,row.names=NULL,check.names=FALSE)
  }
  if(i%%10==0) cat("Evaluated",i,"of",nrow(grid),"cases\n")
}
results <- do.call(rbind,rows)
results <- results[order(results$id,match(results$method,methods)),]
write.csv(results,file.path(out,"accuracy.csv"),row.names=FALSE)
# Timing: paired common *linear* accuracy tier. Both returned positive values
# and upper errors <=1e-12 absolute and <=1e-8 relative. Verify values from
# the timed ordinary (non-diagnostic) interfaces independently before timing.
# Cold startup is not measured; each interface is warmed once. Three
# alternating randomized replicate blocks, at least 0.03 s each where feasible.
pair <- with(results,intersect(id[method=="pn" & status=="ok" & matched %in% TRUE],
                              id[method=="mlf" & status=="ok" & matched %in% TRUE]))
timing <- function(f) {
  for(n in c(1L,4L,16L,64L,256L,1024L)) {
    start <- Sys.time()
    for(k in seq_len(n)) last <- f()
    dt <- as.numeric(difftime(Sys.time(),start,units="secs"))
    if(dt>=.03 || n==1024L) break
  }
  list(seconds=dt/n,repetitions=n,last=last)
}
timed <- list(); k <- 0L
for(i in sample(seq_len(nrow(grid)))) {
  s <- grid[i,]; if(!s$id %in% pair) next
  bnd <- bounds(i)
  for(replicate in 1:3) {
    for(method in sample(c("pn","mlf"))) {
      f <- function() fcall(s,method,FALSE)
      z <- guard(f)
      pass <- is.numeric(z$result) && length(z$result)==1 && is.finite(z$result) &&
              z$result>0 && score(z$result,bnd,TRUE)$matched
      if(pass) {
        t <- guard(function() timing(f))
        ok <- !inherits(t$result,"error") && is.finite(t$result$seconds) &&
              t$result$seconds>0 && is.numeric(t$result$last) &&
              length(t$result$last)==1 && is.finite(t$result$last) &&
              t$result$last>0 && score(t$result$last,bnd,TRUE)$matched
        # Ensure final untimed calls still meet the predeclared accuracy tier.
        w <- guard(f)
        ok <- ok && is.numeric(w$result) && length(w$result)==1 && is.finite(w$result) &&
          w$result>0 && score(w$result,bnd,TRUE)$matched
      } else {t <- list(result=NULL); ok <- FALSE}
      k <- k+1L
      timed[[k]] <- data.frame(id=s$id,shape=s$shape,method,replicate,
        seconds=if(ok) t$result$seconds else NA_real_,
        repetitions=if(ok) t$result$repetitions else NA_integer_,
        status=if(ok) "ok" else "timing_or_accuracy_failure",
        reason=if(ok) "" else if(!pass) "pre-timing value failed tier" else
          if(inherits(t$result,"error")) conditionMessage(t$result) else
          "timed or post-timing value failed tier, or clock resolution")
    }
  }
}
if(length(timed)) write.csv(do.call(rbind,timed),file.path(out,"scalar-timing.csv"),row.names=FALSE)
# Fixed-shape vectors: a vector consists of all predeclared x for that shape.
# A vector is timed only if every element of BOTH methods meets the shared tier.
vt <- list(); k <- 0L
for(sh in sample(shapes$shape)) {
  ii <- which(grid$shape==sh); s <- grid[ii,]
  if(!all(s$id %in% pair)) next
  fs <- list(pn=function() PrabhakaR::prabhakar_cm(s$x,s$a[1],s$b[1],s$g[1]),
        mlf=function() MittagLeffleR::mlf(-s$x,s$a[1],s$b[1],s$g[1]))
  valid <- function(v) is.numeric(v) && length(v)==length(ii) &&
    all(is.finite(v) & v>0) && all(vapply(seq_along(ii),function(h)
      score(v[h],bounds(ii[h]),TRUE)$matched,logical(1)))
  for(replicate in 1:3) for(method in sample(names(fs))) {
    f <- fs[[method]]; z <- guard(f)
    pass <- valid(z$result)
    if(pass) {
      t <- guard(function() timing(f)); w <- guard(f)
      ok <- !inherits(t$result,"error") && is.finite(t$result$seconds) &&
            t$result$seconds>0 && valid(t$result$last) && valid(w$result)
    } else {t<-list(result=NULL);ok<-FALSE}
    k <- k+1L
    vt[[k]] <- data.frame(shape=sh,n=length(ii),method,replicate,
      seconds=if(ok) t$result$seconds else NA_real_,
      repetitions=if(ok) t$result$repetitions else NA_integer_,
      status=if(ok) "ok" else "timing_or_accuracy_failure",
      reason=if(ok) "" else if(!pass) "pre-timing value failed tier" else
        if(inherits(t$result,"error")) conditionMessage(t$result) else
        "timed or post-timing value failed tier, or clock resolution")
  }
}
if(length(vt)) write.csv(do.call(rbind,vt),file.path(out,"vector-timing.csv"),row.names=FALSE)
# Targeted MPFR checks, not timed against the binary64-only mlf interface.
# Include the same reference points, but test a 1e-30 absolute tolerance.
mp <- list()
ids <- with(grid,id[(shape=="ordinary" & x==1/8) |
                       (shape=="near_cancel" & x==4) |
                       (shape=="small_alpha_ordinary" & x==1) |
                       (shape=="beta" & x==64) |
                       (shape=="erfcx" & x==1024) |
                       (shape=="exp_general" & x==8)])
for(i in match(ids,grid$id)) for(logscale in c(FALSE,TRUE)) {
  s <- grid[i,]; bnd <- bounds(i,logscale)
  z <- guard(function() PrabhakaR::prabhakar_cm(s$x,s$a,s$b,s$g,log=logscale,
              precision="mpfr",tol="1e-30",diagnostics=TRUE))
  ok <- !inherits(z$result,"error")
  coverage <- "unavailable"; vtext <- etext <- NA_character_; within <- NA
  if(ok) {
    v <- exactq(z$result$value); e <- exactq(z$result$abs_error)
    vtext <- as.character(v); etext <- as.character(e)
    coverage <- if(v-e<=bnd$lo && v+e>=bnd$hi) "encloses_reference" else
      if(v+e<bnd$lo || v-e>bnd$hi) "disjoint" else "overlap_inconclusive"
    within <- e>=0 && e<=as.bigq("1/1000000000000000000000000000000")
  }
  mp[[length(mp)+1L]] <- data.frame(id=s$id,shape=s$shape,log=logscale,
    status=if(ok) "ok" else "error",coverage,bound_tol=within,
    value_q=vtext,bound_q=etext,elapsed_seconds=z$elapsed,
    warnings=z$warnings,message=if(ok) "" else conditionMessage(z$result))
}
write.csv(do.call(rbind,mp),file.path(out,"mpfr.csv"),row.names=FALSE)
writeLines(c(capture.output(sessionInfo()),
    paste("Benchmark date:",Sys.Date()),paste("System:",paste(Sys.info()[c("sysname","release","machine")],collapse=" ")),
    paste("CPU:",if(file.exists("/proc/cpuinfo")) grep("model name", readLines("/proc/cpuinfo",warn=FALSE),value=TRUE)[1] else Sys.info()[["machine"]])),
    file.path(out,"environment.txt"))
cat("Completed",nrow(grid),"cases with",length(pair),"matching scalar pairs\n")
