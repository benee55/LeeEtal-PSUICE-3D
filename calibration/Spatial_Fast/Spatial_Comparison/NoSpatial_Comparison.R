rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/is_compare/")
load("mhParameters2_Full.RData")
XMat<-expand.grid(seq(0,1,length.out = 70),
                  seq(0,1,length.out = 70))
#iceInd<-c(2536,2675,2747,2047) Old 
iceInd<-c(2886, 2605, 2397, 2255, 1978, 2404, 1920, 3459,  817, 1532)

spPoints<-matrix(NA,nrow=length(resultsLHS),ncol=length(iceInd))
for(k in 1:length(resultsLHS)){
  if(length(resultsLHS[[k]])==1){
    spPoints[k,]<-NA 
  }else{
    spPoints[k,]<-resultsLHS[[k]][[3]][iceInd]  
  }
  
}

foo<-apply(spPoints,1,sum)
bar<-which(foo%in%c(0))
bar<-sample(bar,nrow(spPoints),replace=TRUE)
sampInd<-sample(bar,25)

dev.off()
par(mfrow=c(5,5),mar=c(2,2,2,2))
for(tt in sampInd){
  image(resultsLHS[[tt]][[3]])
  points(x=XMat[iceInd,1],
         y=XMat[iceInd,2],pch=15)
  
}


source("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/run/mcmc_source_Tr.R")
load("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/mhParameters_2.RData")
load("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/contribution_2.RData")
colnames(parMat)<-parNames
parMat<-t(apply(parMat,1,transformLogBase,log=TRUE))

newParMat<-parMat[bar,]
newFinalContributionMat<-FinalcontributionMat[bar,]

par(mfrow=c(3,4),mar=c(2,2,2,2))
for(i in 1:ncol(newParMat)){
  d1<-density(newParMat[,i])
  d2<-density(parMat[,i])
  plot(d1,ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),col="red",main=parNames[i])
  lines(d2,col="blue")
}


par(mfrow=c(3,4),mar=c(2,2,2,2))
for(i in 1:ncol(newFinalContributionMat)){
  d1<-density(newFinalContributionMat[,i])
  d2<-density(FinalcontributionMat[,i])
  plot(d1,ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),col="red")
  lines(d2,col="blue")
}




############FInd Thwaites Glacier
keepresultsLHS<-resultsLHS[bar]
foo<-t(sapply(keepresultsLHS,function(x){x[[3]]}))
mapList<-list()
mapList[[1]]<-foo

similarVect<-list()
similarVect[[1]]<-which(apply(mapList[[1]],2,function(x){all(x[1]==x)})==TRUE)

par(mfrow=c(1,1),mar=c(2,2,2,2))
for(i in 1:1){
  zeroVect<-rep(0,length(mapList[[1]][1,]))
  zeroVect[similarVect[[i]]]<-1
  testMat<-matrix(zeroVect,nrow=nrow(resultsLHS[[1]][[3]]),ncol=nrow(resultsLHS[[1]][[3]]))
  image(testMat)
  points(x=XMat[iceInd,1],
         y=XMat[iceInd,2],pch=15)
}

rm(list=ls())
load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/pollardResults.RData")

XMat<-expand.grid(seq(0,1,length.out = 70),
                  seq(0,1,length.out = 70))
iceInd<-c(2536, 2604 ,2606, 2675, 2676, 2677, 2746 ,2747)[c(1,4,8)]
image(llhdPollard[[4]])
points(x=XMat[iceInd,1],
       y=XMat[iceInd,2],pch=15)
points(x=XMat[2047,1],
       y=XMat[2047,2],pch=15,col="blue")


library(graphics)
locator(10)


image(llhdPollard[[4]])
points(x=XMat[iceInd,1],
       y=XMat[iceInd,2],pch=15)

XMat<-expand.grid(seq(0,1,length.out = 70),
                  seq(0,1,length.out = 70))
seqVect<-seq(0,1,length.out = 70)

locator(3)
pollardPoints<-cbind(
  c(0.2180935, 0.2006019, 0.2319919, 0.2032236, 0.2482068,
    0.3343207, 0.4182030, 0.4054457, 0.6605269, 0.8865850),
  c(0.5892299, 0.5313115, 0.4957138, 0.4644667, 0.4021978,
    0.4957138, 0.3941038, 0.7061249, 0.1645113, 0.3047853)
)


distFunc<-function(x){
  which.min(
    apply(XMat,1,function(z){
      sqrt(sum((z-x)^2))
    })
    
  )
}

iceInd<-apply(pollardPoints,1,distFunc)
image(llhdPollard[[4]])
points(x=XMat[iceInd,1],
       y=XMat[iceInd,2],pch=3,cex=0.75,col="blue")




