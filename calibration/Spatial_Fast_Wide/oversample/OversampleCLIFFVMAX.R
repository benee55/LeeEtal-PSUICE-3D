rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_Wide/output/")
source("../run/mcmc_source_Tr.R")
load("mhParameters_2.RData")
load("contribution_2.RData")
colnames(parMat)<-parNames
parMat<-t(apply(parMat,1,transformLogBase,log=TRUE))


# Map
load("../pollardSpatial/mhParameters2Full.RData")
iceInd<-c(2886, 2605, 2397, 2255, 1978, 2404, 1920, 3459,  817, 1532)
spatIce<-vector("numeric")
for(k in 1:2015){
  if(length(resultsLHS[[k]])!=1){
    spatIce[k]<-sum(resultsLHS[[k]][[3]][iceInd]==1)
  }else{
    spatIce[k]<-NA
  }
  
}

keepInd<-which(spatIce==0&parMat[,"CLIFFVMAX"]<3.1)
rmInd<-which(spatIce==0&parMat[,"CLIFFVMAX"]>=3.1)
length(keepInd);length(rmInd)
par(mfrow=c(3,4),mar=c(2,2,2,2))
for(i in 1:11){
  d1<-density(parMat[keepInd,i] )
  d2<-density(parMat[rmInd,i])
  plot(d1,ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),main=parNames[i])
  lines(d2,col="red")
}



par(mfrow=c(3,4),mar=c(2,2,2,2))
for(i in 1:10){
  d1<-density(FinalcontributionMat[keepInd,i] )
  d2<-density(FinalcontributionMat[rmInd,i])
  plot(d1,ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x))
  lines(d2,col="red")
}

# Map

XMat<-expand.grid(seq(0,1,length.out = 70),
                  seq(0,1,length.out = 70))

sampKeep<-sample(keepInd,25)
sampRm<-sample(rmInd,25)
par(mfrow=c(5,5),mar=c(2,2,2,2))
for(j in sampKeep){
  image(resultsLHS[[j]][[3]])  
  points(x=XMat[iceInd,1],
         y=XMat[iceInd,2],pch=15)
}

par(mfrow=c(5,5),mar=c(2,2,2,2))
for(j in sampRm){
  image(resultsLHS[[j]][[3]])  
  points(x=XMat[iceInd,1],
         y=XMat[iceInd,2],pch=15)
}

##########################################

par(mfrow=c(3,4),mar=c(2,2,2,2))
for(i in 1:11){
  d1<-density(parMat[,i] )
  d2<-density(parMat[,i])
  plot(d1,ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),main=parNames[i])
  lines(d2,col="red")
}

par(mfrow=c(3,4),mar=c(2,2,2,2))
for(i in 1:10){
  d1<-density(FinalcontributionMat[,i] )
  d2<-density(FinalcontributionMat[,i])
  plot(d1,ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x))
  lines(d2,col="red")
}

