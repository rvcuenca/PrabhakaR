# Deterministic summary of compare.R outputs. Base R; no optional packages.
args <- commandArgs(TRUE)
stopifnot(length(args)==1L)
path <- args[1L]
g <- read.csv(file.path(path,"grid.csv"))
a <- read.csv(file.path(path,"accuracy.csv"))
mp <- read.csv(file.path(path,"mpfr.csv"))
stopifnot(!anyDuplicated(g$id), nrow(a)==4*nrow(g),
  !anyDuplicated(a[c("id","method")]), setequal(a$id,g$id),
  all(table(a$method)==nrow(g)))
cat("Case count:",nrow(g),"\n")
for(m in unique(a$method)){
  z <- a[a$method==m,]
  cat("\n",m,"\n",sep="")
  print(table(z$status)); print(table(z$coverage))
  cat("Absolute threshold met:",sum(z$abs_pass %in% TRUE),"of",nrow(z),"\n")
  cat("Positive-target linear accuracy tier:",sum(z$status=="ok" & z$matched %in% TRUE),"\n")
  cat("Median/max observed absolute upper errors among finite results:",
      median(z$abs_upper,na.rm=TRUE),max(z$abs_upper,na.rm=TRUE),"\n")
}
cat("\nMPFR checks\n"); print(with(mp,table(status,coverage,bound_tol,useNA="ifany")))
for(kind in c("scalar","vector")){
  t <- read.csv(file.path(path,paste0(kind,"-timing.csv")))
  key <- if(kind=="scalar") "id" else "shape"
  stopifnot(!anyDuplicated(t[c(key,"method","replicate")]))
  splits <- split(t,t[[key]])
  valid <- vapply(splits,function(z) nrow(z)==6 && all(z$status=="ok") &&
    all(is.finite(z$seconds) & z$seconds>0) &&
    all(table(z$method)==3) && setequal(z$method,c("pn","mlf")),logical(1))
  med <- t(vapply(splits[valid],function(z) c(
    pn=median(z$seconds[z$method=="pn"]),
    mlf=median(z$seconds[z$method=="mlf"])),numeric(2)))
  ratio <- med[,"mlf"]/med[,"pn"]
  cat("\n",kind,": attempted ",length(splits),", complete pairs ",
      sum(valid),", faster PN ",sum(ratio>1),", faster ML ",sum(ratio<1),
      ", tie ",sum(ratio==1),"\n",sep="")
  cat("Sum of paired medians ratio (ML/PN):",sum(med[,"mlf"])/sum(med[,"pn"]),"\n")
  cat("Median paired ratio and range:",median(ratio),range(ratio),"\n")
  cat("Excluded incomplete timing pairs:",paste(names(splits)[!valid],collapse=", "),"\n")
}
