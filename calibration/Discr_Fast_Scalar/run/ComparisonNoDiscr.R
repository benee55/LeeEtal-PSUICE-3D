
rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/")
source("~/work/LeeEtal-PSUICE-3D/calibration/Discr_Fast_Scalar/run/mcmc_source_Tr.R")
load("mhParameters_2.RData")
parMatlist<-list()
colnames(parMat)<-parNames
parMatlist[[1]]<-t(apply(parMat,1,transformLogBase,log=TRUE))
load("contribution_2.RData")
contList<-list()
contList[[1]]<-FinalcontributionMat
load("../../Discr_Fast_Scalar/output/mhParameters_2.RData")
colnames(parMat)<-comboNames
parMatlist[[2]]<-t(apply(parMat,1,transformLogBase,log=TRUE))
load("../../Discr_Fast_Scalar/output/contribution_2.RData")
contList[[2]]<-FinalcontributionMat

par(mfrow=c(3,4),mar=c(2,2,2,2))
for(k in 1:10){
  d1<-density(contList[[1]][,k],na.rm = TRUE)
  d2<-density(contList[[2]][,k],na.rm = TRUE)
  plot(d1,ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x))
  lines(d2,col="red")
}

par(mfrow=c(3,4),mar=c(2,2,2,2))
for(k in 1:11){
  d1<-density(parMatlist[[1]][,k],na.rm = TRUE)
  d2<-density(parMatlist[[2]][,k],na.rm = TRUE)
  plot(d1,ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),main=parNames[k])
  lines(d2,col="red")
}

load("../../Discr_Fast_Scalar/output/rsParameters_1.RData")
priorDiscr<-parMat
par(mfrow=c(3,2),mar=c(2,2,2,2))
for(k in 12:16){
  d1<-density(priorDiscr[,k],na.rm = TRUE)
  d2<-density(parMatlist[[2]][,k],na.rm = TRUE)
  plot(d1,ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),main=parNames[k])
  lines(d2,col="red")
}

