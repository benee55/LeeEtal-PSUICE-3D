setwd("../output/")

combine_MC<-function(cycle,kMCMC){
  
  fileDirLoad<-list.files(pattern =  paste("MCMC_",cycle,"_1_",sep=""))
  ens<-length(fileDirLoad)
  orderNum<-sapply(fileDirLoad,function(x) as.numeric(strsplit(x,split="_|[/.]")[[1]][4])) # need to order it by numerical JobNum
  fileDirLoad<-fileDirLoad[order(orderNum)]
  
  weightVect<-vector("numeric")
  resultsList<-list()
  
  # Load Files
  for(i in 1:length(fileDirLoad)){
    load(fileDirLoad[i])
    if(length(amcmc.out[[5]][[kMCMC]])==2){
      amcmc.out[[5]][[kMCMC]]<-list(rep(NA,3),amcmc.out[[5]][[kMCMC]][[1]],amcmc.out[[5]][[kMCMC]][[2]])
    }
    if(i==1){
      contributionMat<-matrix(NA,nrow=ens,ncol=12)
      FinalcontributionMat<-matrix(NA,nrow=ens,ncol=10)
      contributionMat[1,]<-c(amcmc.out[[5]][[kMCMC]][[2]][1:3,3],
                             amcmc.out[[5]][[kMCMC]][[2]][4,],
                             amcmc.out[[5]][[kMCMC]][[2]][5:10,3]
      )
     }else{
      contributionMat[i,]<-c(amcmc.out[[5]][[kMCMC]][[2]][1:3,3],
                             amcmc.out[[5]][[kMCMC]][[2]][4,],
                             amcmc.out[[5]][[kMCMC]][[2]][5:10,3]
      )
    }

  }
  #Transformed COntribution Mat
  sle<-57.554
  FinalcontributionMat[,1]<-sle-contributionMat[,1] # Pliocene
  FinalcontributionMat[,2]<-sle-contributionMat[,2] # LIG
  FinalcontributionMat[,3]<-contributionMat[,6]-contributionMat[,3] # LGM Future
  FinalcontributionMat[,4]<-contributionMat[,4]/1e+15 #Modern Volume
  FinalcontributionMat[,5]<-contributionMat[,5]/1e+12 # Modern Grounded Area
  FinalcontributionMat[,6]<-contributionMat[,6]-contributionMat[,8] #SLR 2100
  FinalcontributionMat[,7]<-contributionMat[,6]-contributionMat[,9] #SLR 2200
  FinalcontributionMat[,8]<-contributionMat[,6]-contributionMat[,10] #SLR 2300
  FinalcontributionMat[,9]<-contributionMat[,6]-contributionMat[,11] #SLR 2400
  FinalcontributionMat[,10]<-contributionMat[,6]-contributionMat[,12] #SLR 2500
  
  return(list(contributionMat,FinalcontributionMat))
}

comboList<-list()
for(j in 1:15){
  comboList[[j]]<-combine_MC(cycle=1,kMCMC = j)
}

save(comboList,file="~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/combo1.RData")