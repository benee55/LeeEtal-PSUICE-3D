rm(list=ls())
load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast_NoPlio/output/contribution_2.RData")
foo<-FinalcontributionMat

load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/contribution_2.RData")
baz<-FinalcontributionMat

par(mfrow=c(2,3),mar=c(2,2,2,2))
for( i in 6:10){
  d1<-density(foo[,i])
  d2<-density(baz[,i])
  plot(d1,xlim=range(d1$x,d2$x),ylim=range(d1$y,d2$y),col="red")
  lines(d2,col="black")
}


rm(list=ls())
source("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/run/mcmc_source_Tr.R")
load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast_NoPlio/output/mhParameters_2.RData")
colnames(parMat)<-parNames
foo<-t(apply(parMat,1,transformLogBase,log=TRUE))
load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/mhParameters_2.RData")
colnames(parMat)<-parNames
baz<-t(apply(parMat,1,transformLogBase,log=TRUE))

par(mfrow=c(3,4),mar=c(2,2,2,2))
for( i in 1:11){
  d1<-density(foo[,i])
  d2<-density(baz[,i])
  plot(d1,xlim=range(d1$x,d2$x),ylim=range(d1$y,d2$y),col="red",main=parNames[i])
  lines(d2,col="black")
}


