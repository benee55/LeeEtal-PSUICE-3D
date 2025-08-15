# Generate Covariance Matrix from Test Run
setwd("../output")
source("../run/mcmc_source_Tr.R")
load("~/work/LeeEtal-PSUICE-3D/calibration/Official/output/masterTotalParticles.RData")
dim(masterTotalParticles)
#Unique
uniqueID<-!duplicated(masterTotalParticles[,1]);sum(uniqueID)/nrow(masterTotalParticles)
masterParMat<-masterTotalParticles[uniqueID,]
# Tranform Log Scale
colnames(masterParMat)<-parNames
masterParMat<-t(apply(masterParMat,1,transformLogBase,log=TRUE))
CovMat<-cov(masterParMat)*((2.38^2)/ncol(masterParMat));dim(CovMat)
#Save
save(CovMat,file="BeginCovMat_Tr.RData")

summary(masterParMat)
