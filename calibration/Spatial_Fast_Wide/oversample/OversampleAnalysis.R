rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast_Wide/oversample/")
source("../run/mcmc_source_Tr.R")
load("oversample_analysis.RData")

foo<-which(lpost!=-Inf)
length(foo)
passPar<-parMat[foo,]
passTiming<-timing[foo]
passResultsList<-list()
for(i in 1:length(foo)){
  passResultsList[[i]]<-resultsList[[foo[i]]]  
}

trPar<-t(apply(passPar,1,transformLogBase,log=TRUE))
par(mfrow=c(3,4),mar=c(2,2,2,2))
apply(trPar,2,function(x)plot(density(x)))

trRes<-t(sapply(passResultsList,outputToResults))
par(mfrow=c(3,4),mar=c(2,2,2,2))
apply(trRes,2,function(x)plot(density(x)))
