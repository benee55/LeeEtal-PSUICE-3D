rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/posterior_output")
resultsFiles<-list.files()

postVect<-vector("numeric")
parMat<-matrix(NA,nrow=length(resultsFiles),ncol=12)
jobNumVect<-vector("numeric")
for(i in 1:length(resultsFiles)){
  load(resultsFiles[i])
  postVect[i]<-lpost.lhs
  jobNumVect[i]<-as.numeric(strsplit(resultsFiles[i],split = "_|[.]")[[1]][3])
  parMat[i,]<-parameters.lhs[jobNumVect[i],]
  
}

bestPar<-parMat[which.max(postVect),]
save(postVect,jobNumVect,parMat,bestPar,file="~/work/LeeEtal-PSUICE-3D/calibration/MPITest/run_posterior/lpostVal.RData")