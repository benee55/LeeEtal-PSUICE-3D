############################################################
############################################################
############################################################
############################################################
############################################################
# Generate Covariance Matrix from Test Run
rm(list=ls())

setwd("../FirstRunOutput//")
source("../run/mcmc_source.R")
load("totalParticles_1.RData")
# load("mhParameters_1.RData")
masterParMat<-TotalParMat
# masterParMat<-parMat
for(i in 2:6){
  print(i)
  # load(paste("mhParameters_",i,".RData",sep=""))
  load(paste("totalParticles_",i,".RData",sep=""))
  masterParMat<-rbind(masterParMat,TotalParMat)
  # masterParMat<-rbind(masterParMat,parMat)
}
# Add new runs
load("TruncatedTestMasterTotalParticles.RData")
masterParMat<-rbind(masterParMat,masterTotalParticles)

##############################################################################
uniqueID<-!duplicated(masterParMat[,1]);sum(uniqueID)/nrow(masterParMat)
masterParMat<-masterParMat[uniqueID,]
CovMat<-cov(masterParMat)*((2.38^2)/ncol(masterParMat))
save(CovMat,file="BeginCovMat_NoTr.RData")

# 
# checkBounds<-function(x,TrueBoundMat){
#   x>TrueBoundMat[1,] & x<TrueBoundMat[3,] 
# }
# 
# 
# # load("totalParticles_4.RData")
# # CovMat<-cov(TotalParMat)*((2.38^2)/ncol(TotalParMat))
# # load("rsParameters_1.RData")
# # CovMat<-cov(parMat)*((2.38^2)/ncol(parMat))
# # load("~/Box Sync/LeeEtal-PSUICE-3D/calibration/MPITest/discr_output/InitialRun/rsParameters_1.RData")
# # CovMat<-cov(parMat)*((2.38^2)/ncol(parMat))
# 
# simCovMat<-CovMat
# targetParMat<-masterParMat
# load("rsParameters_1.RData")
# targetParMat<-parMat
# # targetParMat<-masterParMat
# perturbedMat<-list()
# system.time(for(j in 1:nrow(targetParMat)){
#   perturbedMat[[j]]<-rtmvnorm(n=50,mean=targetParMat[j,],sigma=simCovMat,lower = TrueBoundMat[1,],upper = TrueBoundMat[3,])
# })
# 
# results<-lapply(perturbedMat,function(x){
#   dat<-t(apply(x,1,checkBounds,TrueBoundMat))
#   sum(apply(dat,1,function(x)all(x==TRUE)))/nrow(x)  
#   })
# # 1-((apply(results,2,sum)))/nrow(results)
# mean(unlist(results))
# quantile((unlist(results))*50*13/60,probs=c(0.05,0.5,0.95))
# 
# 
