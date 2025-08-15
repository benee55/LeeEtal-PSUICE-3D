cycle<-as.numeric(commandArgs(trailingOnly=TRUE))
####################################################################################################
setwd("~/work/LeeEtal-PSUICE-3D/R")
source('psuice3d.R')
source("~/work/LeeEtal-PSUICE-3D/calibration/compMCMC/mcmcSource_ESS.R")


if(cycle==1){
  load("~/work/LeeEtal-PSUICE-3D/calibration/compMCMC/mhParameters_2.RData")
  load("~/work/LeeEtal-PSUICE-3D/calibration/compMCMC/CovMat.RData")
  par.init<-parMat[1,]
  initResults<-list(initResultsList[[1]][1],initResultsList[[2]][[1]])
}else{
  load(paste("~/work/LeeEtal-PSUICE-3D/calibration/compMCMC/mcmcRun",cycle-1,".RData",sep=""))
  par.init<-mcmcRun[[1]][nrow(mcmcRun[[1]]),]
  initResults<-list(mcmcRun[[4]][length(mcmcRun[[4]])],mcmcRun[[5]][[length(mcmcRun[[5]])]])
}
iter=20
set.seed(cycle*iter*10)
mcmcRun<-mcmcESS(iter=iter,
                    init=par.init,
                    propCov=CovMat,
                    runDir="/glade/scratch/bslee/runESS",
                    initResults=initResults,
                    TrueBoundMat=TrueBoundMat)
    
  
save(mcmcRun,CovMat,
       file=paste("~/work/LeeEtal-PSUICE-3D/calibration/compMCMC/mcmcRun",cycle,".RData",sep=""))