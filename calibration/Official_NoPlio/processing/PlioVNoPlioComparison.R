setwd("~/work/LeeEtal-PSUICE-3D/calibration/Official_NoPlio/output/")
source("../run/mcmc_source_Tr.R")
load("mhParameters_1.RData")
par(mfrow=c(3,4),mar=c(2,2,2,2))
apply(parMat,2,function(x)plot(density(x)))


load("contribution_2.RData")
Plio<-FinalcontributionMat
load("contribution_1.RData")
summary(FinalcontributionMat)
par(mfrow=c(2,3),mar=c(2,2,2,2))
for(i in 1:5){
  d1<-density(FinalcontributionMat[,4+i])
  d2<-density(Plio[,5+i])
  plot(density(FinalcontributionMat[,4+i]),
       ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x))
  lines(density(Plio[,5+i]),col="red")
}
