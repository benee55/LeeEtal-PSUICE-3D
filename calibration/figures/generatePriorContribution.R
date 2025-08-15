# Function to calculate weights + resample

rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/")
source("../run/mcmc_source_Tr.R")



combineIS<-function(cycle,ens){
  fileDirLoad<-list.files(pattern = paste("PF_",cycle,sep=""))
  
  orderNum<-sapply(fileDirLoad,function(x) as.numeric(strsplit(x,split="_|[/.]")[[1]][3])) # Need to order it by numerical JobNum
  fileDirLoad<-fileDirLoad[order(orderNum)]
  
  ens<-length(fileDirLoad)
  weightVect<-vector("numeric")
  resultsList<-list()
  # Load Files
  for(i in 1:length(fileDirLoad)){
    load(fileDirLoad[i])
    resultsList[[i]]<-llhd_t[[2]]
    if(i==1){
      k<-length(jobPar)
      parWeightMat<-matrix(NA,nrow=ens,ncol=k)
      parWeightMat[1,]<-jobPar
      contributionMat<-matrix(NA,nrow=ens,ncol=12)
      if(length(llhd_t[[2]])==1){
        contributionMat[i,]<-NA
      }else{
        contributionMat[i,]<-c(llhd_t[[2]][[2]][1:3,3], #Plio,LIG and LGM SLE
                               llhd_t[[2]][[2]][4,], # Modern - Vol, Area, SLE
                               llhd_t[[2]][[2]][5:10,3]) #2100-2500 SLE
      }
      
      
      
    }else{
      parWeightMat[i,]<-jobPar
      if(length(llhd_t[[2]])==1){
        contributionMat[i,]<-NA
      }else{
        contributionMat[i,]<-c(llhd_t[[2]][[2]][1:3,3],
                               llhd_t[[2]][[2]][4,],
                               llhd_t[[2]][[2]][5:10,3])
        
      }
      
      
    }
    
    weightVect[i]<-llhd_t[[1]]
  }
  

  SLRMat<-contributionMat
  
  save(SLRMat,
       file=paste("~/work/LeeEtal-PSUICE-3D/calibration/figures/priorSLE_",cycle,".RData",sep=""))
}

combineIS(cycle=1,ens=2015)