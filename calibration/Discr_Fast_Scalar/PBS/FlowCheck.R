rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Discr_Fast_Scalar/output/")
trueVect<-matrix(NA,nrow=2,ncol=2015)
diffVect<-matrix(NA,nrow=2,ncol=2015)
for(cycle in 1:2){
print(cycle)  
  load(paste("rsParameters_",cycle,".RData",sep=""))
  rsParMat<-parMat
for(k in 1:nrow(parMat)){
  print(k)
  foo<-rsParMat[k,]
  finalstage=1
  for(stage in 1:finalstage){
    load(paste("MCMC_",cycle,"_",stage,"_",k,".RData",sep=""))
    foo<-rbind(foo,amcmc.out[[1]])
  }
  load(paste("mhParameters_",cycle,".RData",sep=""))
  foo<-rbind(foo,parMat[k,])
  if(finalstage==3){
    rownames(foo)<-c("RS","1A","1B","2A","2B","3A","3B","MH")
    
    trueVect[cycle,k]<-all(c(all(round(foo["RS",],10)==round(foo["1A",],10)) ,
                             all(round(foo["1B",],10)==round(foo["2A",],10)),
                             all(round(foo["2B",],10)==round(foo["3A",],10)),
                             all(round(foo["3B",],10)==round(foo["MH",],10))))
    
  }else if(finalstage==1){
    
    rownames(foo)<-c("RS","1A","1B","1C","MH")
    trueVect[cycle,k]<-all(c(all(round(foo["RS",],10)==round(foo["1A",],10)) ,
                             all(round(foo["1C",],10)==round(foo["MH",],10))))
    
    # rownames(foo)<-c("RS","1A","1B","1C","1D","1E","MH")
    # trueVect[cycle,k]<-all(c(all(round(foo["RS",],10)==round(foo["1A",],10)) ,
    #                          all(round(foo["1E",],10)==round(foo["MH",],10))))
    
  }
  else{
    rownames(foo)<-c("RS","1A","1B","2A","2B","3A","3B","4A","4B","5A","5B","MH")
    
    trueVect[cycle,k]<-all(c(all(round(foo["RS",],10)==round(foo["1A",],10)) ,
                             all(round(foo["1B",],10)==round(foo["2A",],10)),
                             all(round(foo["2B",],10)==round(foo["3A",],10)),
                             all(round(foo["3B",],10)==round(foo["4A",],10)),
                             all(round(foo["4B",],10)==round(foo["5A",],10)),
                             all(round(foo["5B",],10)==round(foo["MH",],10))))
    
  }
  
  diffVect[cycle,k]<-round(foo["RS",1],10)==round(foo["MH",1],10)
  }
}



save(trueVect,diffVect,file="flowcheck.RData")
# keepInd<-which(apply(diffVect,2,function(x)any(x==FALSE)))
# which(trueVect[1,]==FALSE)
# which(trueVect[2,]==FALSE)

# load("contribution_2.RData")
# dev.off()
# plot(density(FinalcontributionMat[,10]))
# 
# trueVect
# load("masterTotalParticles.RData")
# dim(masterTotalParticles)
# TotalParMat<-masterTotalParticles
# uniqueID<-!duplicated(TotalParMat[,1])
# TotalParMat<-TotalParMat[uniqueID,]
# colnames(TotalParMat)<-parNames
# TotalParMat<-t(apply(TotalParMat,1,transformLogBase,log=TRUE))
# CovMat<-cov(TotalParMat)*((2.38^2)/ncol(TotalParMat)) 
# save(CovMat,file="BeginCovMat_Tr.RData")
# laod("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast_Wide/output/Begin")