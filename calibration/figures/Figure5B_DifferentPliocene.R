rm(list=ls())
source("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/run/mcmc_source_Tr.R")
load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/contribution_2.RData")
foo<-FinalcontributionMat
load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/mhParameters_2.RData")
colnames(parMat)<-parNames
bar<-t(apply(parMat,1,transformLogBase,log=TRUE))
lV<-c(5:25)
lengthVect<-sapply(lV,function(x) length(which(FinalcontributionMat[,1]<x)))
plot(x=lV,y=lengthVect,typ="l")

lowInd<-which(FinalcontributionMat[,1]<10)
medInd<-which(FinalcontributionMat[,1]>10)
# highInd<-which(FinalcontributionMat[,1]>5)
pdf(file="~/work/LeeEtal-PSUICE-3D/calibration/figures/Figure5B_DifferentPliocene.pdf")
par(mfrow=c(3,4),mar=c(2,2,2,2))
yearLab<-c("Pliocene","LIG","LGM","Mod Vol", "Mod Area",2100,2200,2300,2400,2500)
for( i in 0:10){
  if(i==0){
  plot(x=1,y=1,typ="n")  
    legend("topright",legend=c("Pliocene 5m-25m",
                               "Pliocene 5m-10m",
                               "Pliocene 10m-25m"),
           col=c("black","blue","red"),
           lty=c(1,1,1),
           lwd=c(2,2,2))
  }else{
    d0<-density(FinalcontributionMat[,i])
    d1<-density(FinalcontributionMat[lowInd,i])
    d2<-density(FinalcontributionMat[medInd,i])
    # d3<-density(FinalcontributionMat[highInd,i])
    plot(d0,xlim=range(d0$x,d1$x,d2$x),ylim=range(d0$y,d1$y,d2$y),col="black",
         main=yearLab[i],lwd=2)
    lines(d1,col="blue",lwd=2)
    lines(d2,col="red",lwd=2)  
  }
  
}

par(mfrow=c(3,4),mar=c(2,2,2,2))
yearLab<-parNames
for( i in 0:11){
  if(i==0){
    plot(x=1,y=1,typ="n")  
    legend("topright",legend=c("Pliocene 5m-25m",
                               "Pliocene 5m-10m",
                               "Pliocene 10m-25m"),
           col=c("black","blue","red"),
           lty=c(1,1,1),
           lwd=c(2,2,2))
  }else{
    d0<-density(bar[,i])
    d1<-density(bar[lowInd,i])
    d2<-density(bar[medInd,i])
    # d3<-density(FinalcontributionMat[highInd,i])
    plot(d0,xlim=range(d0$x,d1$x,d2$x),ylim=range(d0$y,d1$y,d2$y),col="black",
         main=yearLab[i],lwd=2)
    lines(d1,col="blue",lwd=2)
    lines(d2,col="red",lwd=2)  
  }
  
}

dev.off()

mean(FinalcontributionMat[medInd,6])-mean(FinalcontributionMat[lowInd,6])#2100
mean(FinalcontributionMat[medInd,7])-mean(FinalcontributionMat[lowInd,7])#2200
mean(FinalcontributionMat[medInd,8])-mean(FinalcontributionMat[lowInd,8])#2300
mean(FinalcontributionMat[medInd,9])-mean(FinalcontributionMat[lowInd,9])#2400
mean(FinalcontributionMat[medInd,10])-mean(FinalcontributionMat[lowInd,10])#2500


## Using Ming-Hui Chen's paper in Journal of Computational and Graphical Stats.
hpd <- function(samp,p=0.05){
  ## to find an approximate (1-p)*100% HPD interval from a
  ## given posterior sample vector samp
  
  r <- length(samp)
  samp <- sort(samp)
  rang <- matrix(0,nrow=trunc(p*r),ncol=3)
  dimnames(rang) <- list(NULL,c("low","high","range"))
  for (i in 1:trunc(p*r)) {
    rang[i,1] <- samp[i]
    rang[i,2] <- samp[i+(1-p)*r]
    rang[i,3] <- rang[i,2]-rang[i,1]
  }
  hpd <- rang[order(rang[,3])[1],]
  return(hpd)
}

hpd(FinalcontributionMat[,8])#2300
hpd(FinalcontributionMat[medInd,8])
hpd(FinalcontributionMat[lowInd,8])
