rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Official/output/")
source("http://personal.psu.edu/muh10/MCMCtut/batchmeans.R")
essMat<-list()
for(i in 1:6){
  essMat[[i]]<-matrix(NA,nrow=1007,ncol=2)
  for(j in 1:2){
    print(c(i,j))
    for(h in 1:1007){
      load(paste("MCMC_",i,"_",j,"_",h,".RData",sep=""))
      essMat[[i]][h,j]<-median(apply(amcmc.out[[1]],2,ess))
      # essMat[[i]][h,j]<-ess(amcmc.out[[1]])
    }
  }
}


save(essMat,file="../../compMCMC/ESSList.RData")

ESPerIter<-(6.022473/45)#Iterations per ES
# 0.000148703 ESS per Second
ESPerIter/(15*60)
IterPerES<-(45/6.022473)#Iterations per ES
needIter<-1533.17*IterPerES# Iterations to get to 1533 ESS
(needIter*15)/60/24
#119 Days
1533.17/(6.5*2*60*60)
# 0.03 ESS per Second



rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/")
source("http://personal.psu.edu/muh10/MCMCtut/batchmeans.R")
essMat<-list()
for(i in 1:2){
  essMat[[i]]<-matrix(NA,nrow=2015,ncol=1)
  for(j in 1){
    print(c(i,j))
    for(h in 1:2015){
      load(paste("MCMC_",i,"_",j,"_",h,".RData",sep=""))
      essMat[[i]][h,j]<-median(apply(amcmc.out[[1]],2,ess))
      # essMat[[i]][h,j]<-ess(amcmc.out[[1]])
    }
  }
}

IterPerES<-(14/5.0)#Iterations per ES
needIter<-1533.17*IterPerES# Iterations to get to 1533 ESS
(needIter*15)/60/24



save(essMat,file="../../compMCMC/Official_ESSList.RData")
