rm(list=ls())


CheckEntireData<-function(parInd){ # Do for each parameter
  ens<-length(list.files(pattern="MCMC_1_")) # Number of particles
  totCycles<-length(list.files(pattern="total")) # Number of cycles
  sampID<-1:ens # particle index
  mcmcCycles<-vector("numeric")
  for(j in 1:totCycles){
    # Number of additional cycles
    mcmcCycles[j]<-length(list.files(pattern=paste("MCMC_",j,"_",sep="")))/ens
    
  }
  
  MasterList<-list()
  for(kk in 1:length(mcmcCycles)){
    
    # Load Initial Parameters for Each Cycle
    if(kk==1){
      load("mhParameters_0.RData")
    }else{
      load(paste("mhParameters_",kk-1,".RData",sep=""))
    }
    InitialPar<-parMat[sampID,parInd]
    # Load Parameters from the Importance Sampling Step
    vectPF1<-vector("numeric")
    for(i in 1:length(sampID)){
      h<-sampID[i]
      load(paste("PF_",kk,"_",h,".RData",sep=""))
      vectPF1[i]<-(jobPar[parInd])
    }
    #Match Resampled Particle to Original Sample
    load(paste("rsParameters_",kk,".RData",sep=""))
    # Initial , individual PF, parweights, resampled
    MasterVect<-cbind(InitialPar,vectPF1,parWeightMat[sampID,parInd],parMat[sampID,parInd])
    #Match 
    vectMCMC1<-matrix(NA,nrow=length(sampID),ncol=mcmcCycles[kk]*2)
    
    for(i in 1:length(sampID)){
      for(j in 1:mcmcCycles[kk]){
        h<-sampID[i]
        load(paste("MCMC_",kk,"_",j,"_",h,".RData",sep=""))
        if(j==1){
          IntVect<-amcmc.out[[1]][c(1,nrow(amcmc.out[[1]])),parInd]
        }else{
          IntVect<-c(IntVect,amcmc.out[[1]][c(1,nrow(amcmc.out[[1]])),parInd])
        }
      }
      vectMCMC1[i,]<-IntVect
    }
    
    MasterVect<-cbind(MasterVect,vectMCMC1)
    colnames(MasterVect)<-c("Initial","PF","RS-Pre","RS-Post","MCMC1-First","MCMC1-Last")  
    
    MasterList[[kk]]<-MasterVect
  }
  return(MasterList)
}

MasterFile<-list()
for(u in 1:11){
  MasterFile[[u]]<-CheckEntireData(u)
}

save(MasterFile,file="checkData.RData")

checkDat<-function(x){
  foo<-cbind(x[[1]],x[[2]])
}



finalCheck<-function(y){
bar<-checkDat(y)
sameFunct<-function(x){all(round(x[1],10)==round(x,10))}
return(all(all(apply(bar[,c(1,4,5)],1,sameFunct)),
all(apply(bar[,c(2,3)],1,sameFunct)),
all(apply(bar[,c(6:9)],1,sameFunct)),
all(apply(bar[,c(10:11)],1,sameFunct)))
)
}

load("checkData.RData")
sapply(MasterFile,finalCheck)
