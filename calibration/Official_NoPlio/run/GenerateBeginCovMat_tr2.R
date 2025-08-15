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



# Tranform Log Scale
colnames(masterParMat)<-parNames
masterParMat[,logPars[which(logPars!="ENHANCESHELF")]]<-log(masterParMat[,logPars[which(logPars!="ENHANCESHELF")]],10)
masterParMat[,logPars[which(logPars=="ENHANCESHELF")]]<- log((masterParMat[,logPars[which(logPars=="ENHANCESHELF")]]/0.3),10)

summary(masterParMat)
par(mfrow=c(3,4))
for(i in 1:11){
plot(density(masterParMat[,i]),main=parNames[i])  
}

boundMat[3,]-boundMat[1,]

propSmall<-c("OCFACMULT",  "OCFACMULTASE",     "CALVNICK",     "CRHSHELF",    "ENHANCESHEET",  "ENHANCESHELF",       "crhfac" )
propLarge<-c("TAUASTH",      "CALVLIQ",    "CLIFFVMAX", "FACEMELTRATE")

CovMatSmall<-cov(masterParMat[,propSmall])*((2.38^2)/ncol(masterParMat[,propSmall]));dim(CovMatSmall)
diag(CovMatSmall)
CovMatLarge<-cov(masterParMat[,propLarge])*((2.38^2)/ncol(masterParMat[,propLarge]));dim(CovMatLarge)
diag(CovMatLarge)

CovMat<-cov(masterParMat)*((2.38^2)/ncol(masterParMat));dim(CovMat)

save(CovMat,file="BeginCovMat_Tr.RData")
# 
# 
# checkBounds<-function(x,boundMat){
#   x>boundMat[1,] & x<boundMat[3,] 
# }
# 
# 
# #################
# 
# targetParMat<-masterParMat
# # load("rsParameters_1.RData")
# # targetParMat<-parMat
# # colnames(targetParMat)<-parNames
# # targetParMat[,logPars[which(logPars!="ENHANCESHELF")]]<-log(targetParMat[,logPars[which(logPars!="ENHANCESHELF")]],10)
# # targetParMat[,logPars[which(logPars=="ENHANCESHELF")]]<- log((targetParMat[,logPars[which(logPars=="ENHANCESHELF")]]/0.3),10)
# # targetParMat<-masterParMat
# perturbedMat<-list()
# enSize<-50
# scale=1
# system.time(for(j in 1:nrow(targetParMat)){
#   perturbedMat[[j]]<-matrix(NA,nrow=enSize,ncol=ncol(targetParMat),dimnames = list(1:enSize,parNames))
#   perturbedMat[[j]]<-rmvnorm(n=enSize,mean=targetParMat[j,],sigma=scale*CovMat)
#   # perturbedMat[[j]][,propSmall]<-rmvnorm(n=enSize,mean=targetParMat[j,propSmall],sigma=scale*CovMatSmall)
#   # perturbedMat[[j]][,propLarge]<-rmvnorm(n=enSize,mean=targetParMat[j,propLarge],sigma=scale*CovMatLarge)
# })
# 
# results<-lapply(perturbedMat,function(x){
#   dat<-t(apply(x,1,checkBounds,TrueBoundMat))
#   sum(apply(dat,1,function(x)all(x==TRUE)))/nrow(x)  
# })
# # 1-((apply(results,2,sum)))/nrow(results)
# mean(unlist(results))
# quantile((unlist(results))*50*13/60,probs=c(0.05,0.5,0.95))
# 
# 
# # Untransformed 8% succes(2x) vs. % 18%(all at once)
# # Transformed 23% success (2x) vs. 43% (all at once)
# 
# # Transformed
# dat<-t(apply(perturbedMat[[1000]],1,checkBounds,TrueBoundMat))
# apply(dat,2,mean)
# 
# 
# sum(apply(t(apply(perturbedMat[[50]],1,checkBounds,boundMat)),1,sum)==11)
# 17