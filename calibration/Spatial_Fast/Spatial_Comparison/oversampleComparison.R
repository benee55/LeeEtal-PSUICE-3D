setwd("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/")
source("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/run/mcmc_source_Tr.R")
logLlhd<-function(results){
  sle<-57.554
  if(any(results[[1]]==-1)){
      llhd<--Inf
      sp_pts<-rep(NA,length(iceInd))
    }else{
      sp_pts<-results[[3]][iceInd]
      if(any(sp_pts==1)){ #Spatial Mismatch
        llhd<--Inf
      }else{
        
        output<-c(sle-results[[2]]["plio", "sle"],
                  sle-results[[2]]["lig",  "sle"],
                  
                  results[[2]]["mod", "sle"]
                  - results[[2]]["lgm", "sle"],
                  
                  results[[2]]["mod", "total"]/1e+15,
                  results[[2]]["mod", "grounded"]/1e+12)
        
        # Model Output
        llhd<-sum(dtnorm(output[1],mean=windows[1,1]+abs(windows[2,1]-windows[1,1])/2,
                                sd=30,lower=windows[1,1],upper=windows[2,1],log=TRUE),
                         dtnorm(output[2],mean=windows[1,2]+abs(windows[2,2]-windows[1,2])/2,
                                sd=10,lower=windows[1,2],upper=windows[2,2],log=TRUE),
                         dtnorm(output[3],mean=windows[1,3]+abs(windows[2,3]-windows[1,3])/2,
                                sd=20,lower=windows[1,3],upper=windows[2,3],log=TRUE),
                         dtnorm(output[4],mean=windows[1,4]+abs(windows[2,4]-windows[1,4])/2,
                                sd=abs((windows[2,4]-windows[1,4])/4),
                                lower=windows[1,4],upper=windows[2,4],log=TRUE), # assume window contains 95%% so STD is window/4
                         dtnorm(output[5],mean=windows[1,5]+abs(windows[2,5]-windows[1,5])/2,
                                sd=abs((windows[2,5]-windows[1,5])/4),
                                lower=windows[1,5],upper=windows[2,5],log=TRUE))
        
      }
    }
  return(list(llhd,results,sp_pts))
}

fileDirLoad<-list.files(pattern = "PF_1_")
orderNum<-sapply(fileDirLoad,function(x) as.numeric(strsplit(x,split="_|[/.]")[[1]][3])) # Need to order it by numerical JobNum
fileDirLoad<-fileDirLoad[order(orderNum)]

saveCombo<-list()
lpost<-vector("numeric")
spoints<-matrix(NA,nrow=length(fileDirLoad),ncol=length(iceInd))
parMat<-matrix(NA,nrow=length(fileDirLoad),ncol=length(parNames))
for(i in 1:length(fileDirLoad)){
  if(i%%200==0){print(i)}
  load(fileDirLoad[i])
  foo<-logLlhd(llhd_t[[2]])
  lpost[i]<-foo[[1]]
  spoints[i,]<-foo[[3]]
  saveCombo[[i]]<-foo[[2]]
  parMat[i,]<-jobPar
  # Update PF_1_ file
  llhd_t[[1]]<-lpost[i]
  save(jobPar,llhd_t,file=fileDirLoad[i])  
  }
  save(parMat,lpost,spoints,saveCombo,file="foo.RData")                       

rm(list=ls())       
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/")
source("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/run/mcmc_source_Tr.R")
load("foo.RData")
keepInd<-which(lpost>-Inf)
length(keepInd)
colnames(parMat)<-parNames
newparMat<-t(apply(parMat[keepInd,],1,transformLogBase,log=TRUE))

baz<-apply(spoints,1,sum)
baz[keepInd]

load("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/mhParameters_2.RData")
colnames(parMat)<-parNames
oldparMat<-t(apply(parMat,1,transformLogBase,log=TRUE))

par(mfrow=c(3,4),mar=c(2,2,2,2))
for(i in 1:ncol(newparMat)){
  d1<-density(newparMat[,i])
  d2<-density(oldparMat[,i])
  plot(d1,ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),col="red",main=parNames[i])
  lines(d2,col="blue")
}
newSaveCombo<-saveCombo[keepInd]
newFinalContributionMat<-t(sapply(newSaveCombo,outputToResults))

load("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/contribution_2.RData")
oldFinalContributionMar<-FinalcontributionMat
par(mfrow=c(3,4),mar=c(2,2,2,2))
for(i in 1:ncol(newFinalContributionMat)){
  d1<-density(newFinalContributionMat[,i])
  d2<-density(oldFinalContributionMar[,i])
  plot(d1,ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),col="red")
  lines(d2,col="blue")
}

########################################################################
XMat<-expand.grid(seq(0,1,length.out = 70),
                  seq(0,1,length.out = 70))
iceInd<-c(2886, 2605, 2397, 2255, 1978, 2404, 1920, 3459,  817, 1532)


dev.off()
par(mfrow=c(5,5),mar=c(2,2,2,2))
tt<-sample(keepInd,25)
for(i in tt){
  image(saveCombo[[i]][[3]])
  points(x=XMat[iceInd,1],
         y=XMat[iceInd,2],pch=15)
  
}

saveCombo[[1]][[3]]
