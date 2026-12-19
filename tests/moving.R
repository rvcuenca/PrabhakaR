library(PrabhakaR)
certifyBoxPN <- utils::getFromNamespace("certifyBoxPN", "PrabhakaR")
verifyBoxPN <- utils::getFromNamespace("verifyBoxPN", "PrabhakaR")
certifyJointPN <- utils::getFromNamespace("certifyJointPN", "PrabhakaR")
verifyJointPN <- utils::getFromNamespace("verifyJointPN", "PrabhakaR")
x <- c(-5,-2,-1,0,1,2,5)
l <- c(a=.5,delta=.03125)
h <- c(a=.500001,delta=.031251)
z <- certifyBoxPN(x,"beta",l,h)
stopifnot(z$global_value_certified,!z$global_optimality_certified,
          z$proof$anchors==7,verifyBoxPN(x,z,"beta",l,h),
          !verifyBoxPN(x,z,"beta",l,l),!verifyBoxPN(x+1,z,"beta",l,h))
for (field in c("weights","interpolation_cost","rho","vertex_lower","anchors")) {
    forged <- z
    forged$proof[[field]][1L] <- 20
    stopifnot(!verifyBoxPN(x,forged,"beta",l,h))
}
bad <- function(e) inherits(try(e,silent=TRUE),"try-error")
stopifnot(bad(certifyBoxPN(x,"beta",l,h,sec=3)),
          bad(certifyBoxPN(x,"beta",l,h,bits=127)),
          bad(certifyBoxPN(x,"beta",l,h,seconds=Inf)),
          bad(certifyBoxPN(x,"ordinary",l,h)),
          bad(certifyBoxPN(x,"beta",h,l)),
          bad(certifyBoxPN(x,"beta",c(a=.5,a=.5),h)),
          bad(certifyBoxPN(x,"beta",l,c(a=1,delta=Inf))),
          bad(certifyBoxPN(x,"linked",c(a=.5,c=1/128),c(a=.75,c=1/4))),
          bad(certifyBoxPN(x,"linked",c(a=1,c=.25),c(a=2,c=.5))),
          bad(certifyJointPN(x,"pro")),bad(certifyJointPN(x,bit=256L)),
          certifyJointPN(x,"linked",max_steps=4L)$status=="open_gap",
          certifyJointPN(x,seconds=1e-12)$status=="timeout",
          bad(certifyJointPN(cbind(x,x))),certifyJointPN(unname(cbind(x,x)))$status=="unbounded")

# The small tree must retain an actual full cover and a finite floor.
j <- certifyJointPN(x,max_steps=42L)
stopifnot(j$status %in% c("open_gap","value_certified"),
          length(j$proof$ordinary)==15L, j$proof$ordinary["leaves"]>=1L,
          j$proof$ordinary["attempts"]<=42L,identical(j$control$gap_cap,3),
          j$proof$family_lower["ordinary"]>=min(j$proof$cover[,"ordinary"]),
          j$lower==min(j$proof$family_lower),j$lower<=j$upper)
if(!j$global_value_certified) stopifnot(!verifyJointPN(x,j))

for (g in list(0,Inf,NA,-1,3+2^-49,c(1,2),matrix(1),"3"))
    stopifnot(bad(certifyJointPN(x,gap_cap=g)))
stopifnot(bad(certifyJointPN(x,"beta",gap_cap=2)))
q <- certifyJointPN(x,max_steps=42L,gap_cap=0.01)
stopifnot(identical(q$control$gap_cap,.01),!q$global_value_certified || q$gap<=.01)
