rm(list=ls())
source("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/run/mcmc_source_Tr.R")
load("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/masterTotalParticles.RData")
TotalParMat<-rbind(masterTotalParticles)
uniqueID<-!duplicated(TotalParMat[,1])
TotalParMat<-TotalParMat[uniqueID,]
parNames<-
colnames(TotalParMat)<-parNames
#####################################################################################################################
# Transform to generate covariance matrix
TotalParMat[,logPars[which(logPars!="ENHANCESHELF")]]<-log(TotalParMat[,logPars[which(logPars!="ENHANCESHELF")]],10)
TotalParMat[,logPars[which(logPars=="ENHANCESHELF")]]<- log((TotalParMat[,logPars[which(logPars=="ENHANCESHELF")]]/0.3),10)
#####################################################################################################################
CovMat<-cov(TotalParMat)*((2.38^2)/ncol(TotalParMat))*1 # Optimal proposal from Rosenthal et al. (2008)

save(CovMat,file="~/work/LeeEtal-PSUICE-3D/calibration/compMCMC/CovMat.RData")