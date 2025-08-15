# Pairs Plot vs. Prior Contour

rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/figures/")
source("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/run/mcmc_source_Tr.R")
library(fields);library(classInt);library(MASS)
load("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/mhParameters_2.RData")
colnames(parMat)<-parNames
parMat<-t(apply(parMat,1,transformLogBase,log=TRUE))




pdf(file="Figure2PosteriorPairs.pdf", height=12, width=15)
par(mfrow=c(11,11),mar=c(1,1,1,1))
for(i in 1:11){
  for(k in 1:11){
    if(i==k){
      plot.new()
      legend("center",legend = parNames[i],
             box.col="white",cex=1.1,text.font=2)
    }else{
      if(i>k){
        plot.new()
      }else{
        d1<-kde2d(x=parMat[,i], y=parMat[,k])
        image(d1,col=heat.colors(12))        
      }
      
    }
  }
}


dev.off()

