# Importance Sampling for No Pliocene
# Does not work because we are missing runs where we (1) miss pliocene (2) hit everything else
rm(list=ls())
source("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/run/mcmc_source_Tr.R")
load("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/mhParameters_2.RData")
load("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/contribution_2.RData")

weight<-function(x){
  dtnorm(x,mean=windows[1,1]+abs(windows[2,1]-windows[1,1])/2,
         sd=30,lower=windows[1,1],upper=windows[2,1],log=TRUE)
}

PlioVal<-FinalcontributionMat[,1]

weights<-1/weight(PlioVal)
weights<-exp(weights-max(weights))
weights<-weights/sum(weights)

plot(density(weights))
abline(v=1/ens)
ens<-length(parMat[,1])
reSampleInd<-sample(x=1:ens,size = ens,
                    replace = TRUE,prob = weights)
newFinalcontributionMat<-FinalcontributionMat[reSampleInd,]

projNames<-c("Plio","LIG","LGM","Modern Volume","Modern Area","2100","2200","2300","2400","2500")
par(mfrow=c(3,3))
for(k in 2:10){
  d1<-density(newFinalcontributionMat[,k])
  d2<-density(FinalcontributionMat[,k])
  plot(d1,col="black",lwd=2,main=projNames[k])
  lines(d2,col="red",lwd=2)
  }
