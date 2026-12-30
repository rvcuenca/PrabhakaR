library(PrabhakaR)
public <- c("prabhakar_cm", "pn_model", "momentPN", "regionPN", "dPN", "rPN",
            "projectPN", "radiusPN", "dPNrad", "pPNrad", "posteriorPN", "nllPN",
            "fitPN", "fitJointPN", "criticalGuardPN", "verifyCompletePN",
            "attainmentPN", "verifyAttainmentPN","mleSetPN","verifyMLESetPN")
internal <- c("estimatePN", "rPNrad", "qPNrad", "pPN1", "qPN1", "searchPN",
              "allocatePN", "certifyPN", "verifyPN", "certifyBoxPN", "verifyBoxPN",
              "certifyJointPN", "verifyJointPN", "regionsJointPN", "refineJointPN",
              "verifyTreePN", "accelerateJointPN", "interiorJointPN", "tightenGeometryPN",
              "completeJointPN", "pointCompletePN", "boundGeometryPN", "verifyGeometryPN")
ns <- asNamespace("PrabhakaR")
attached <- as.environment("package:PrabhakaR")
exports <- getNamespaceExports(ns)
stopifnot(length(exports)==20L, setequal(exports, public),
          length(unique(c(public, internal)))==43L,
          setequal(ls(attached, all.names=TRUE), public))
for (id in public) {
    fn <- getExportedValue("PrabhakaR", id)
    stopifnot(is.function(fn), identical(fn, get(id, envir=attached, inherits=FALSE)),
              identical(fn, get(id, envir=ns, inherits=FALSE)))
}
for (id in internal)
    stopifnot(is.function(get(id, envir=ns, inherits=FALSE)),
              !exists(id, envir=attached, inherits=FALSE),
              inherits(try(getExportedValue("PrabhakaR", id), silent=TRUE), "try-error"))

# Preserve the full S3 registration contract, including the historical pilot.
registered <- getNamespaceInfo(ns, "S3methods")
expected <- c(paste0(c("print","[","rbind","$<-","[<-","[[<-","names<-","dimnames<-",
                      "row.names<-","as.data.frame"), ".prabhakar_evaluation"),
              "print.PN_fit","summary.PN_fit","coef.PN_fit","print.PN_summary",
              "print.PN_model","summary.PN_model","print.PN_joint_fit","summary.PN_joint_fit",
              "print.PN_guard","print.PN_attainment","print.PN_mle_set")
stopifnot(nrow(registered)==21L, setequal(registered[,3L], expected))
for (i in seq_len(nrow(registered)))
    stopifnot(identical(getS3method(registered[i,1L], registered[i,2L]),
                        ns[[registered[i,3L]]]))

# This workflow must resolve every public name from the attached package.
workflow <- system.file("workflow.R", package="PrabhakaR", mustWork=TRUE)
calls <- all.names(parse(workflow), functions=TRUE, unique=TRUE)
stopifnot(all(public %in% calls),
          !any(c(internal, ":::", "getFromNamespace", "asNamespace") %in% calls))
source(workflow, local=TRUE)
stopifnot(draw$score_status=="complete", fit$replay, inspection$replay,
          fit$rounded$status=="point_evaluated", identical(record, fit$rounded$model))
# Check analytic Gaussian and Student scores and the effect of lost resolution.
for (family in c("gaussian","student")) {
    m <- list(mu=0,Omega=1,family=family)
    if (family=="student") m$shape <- c(a=3)
    x <- c(-20,-5,0,.25,10)
    target <- if (family=="gaussian") dnorm(x,log=TRUE) else dt(x,6,log=TRUE)
    for (method in c("density","row_nll"))
        stopifnot(max(abs(dPN(x,m,log=TRUE,method=method)-target))<2e-12)
    no_draw <- .Random.seed
    plain <- rPN(16L,m)
    after <- .Random.seed
    assign(".Random.seed",no_draw,envir=globalenv())
    z <- rPN(16L,m,return_log_density=TRUE,tol="1e-90")
    stopifnot(z$score_status=="unavailable",identical(z$x,plain),
              identical(.Random.seed,after),is.null(z$log_density))
}
x <- list(mu=0,Omega=1,family="ordinary",shape=list(a=1,alpha="1/2",delta="1/4"))
stopifnot(identical(attr(dPN(0,x,diagnostics=TRUE),"model")$shape,x$shape))
