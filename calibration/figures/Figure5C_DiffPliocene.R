rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/")
source("../run/mcmc_source_Tr.R")


load("mhParameters_2.RData")
load("contribution_2.RData")
colnames(parMat)<-parNames
lowInd<-which(FinalcontributionMat[,1]<10)
highInd<-which(FinalcontributionMat[,1]>10)
LowParMat<-t(apply(parMat[lowInd,],1,transformLogBase,log=TRUE))
HighParMat<-t(apply(parMat[highInd,],1,transformLogBase,log=TRUE))
parMat<-t(apply(parMat,1,transformLogBase,log=TRUE))
LowFinalcontributionMat<-FinalcontributionMat[lowInd,]
HighFinalcontributionMat<-FinalcontributionMat[highInd,]

pdf(file="../../figures/Figure5CPliocene_Par.pdf",height=8.5,width = 11)
par(mfrow=c(3,4),mar=c(2,2,2,2))
plot.new()
legend("topright",legend=c("5m - 25m","5m - 10m","10m - 25m"),
       lty=c(1,1,1),col=c("black","red","blue"),cex=2)

for(i in 1:11){
  d1<-density(parMat[,i])
  d2<-density(LowParMat[,i])
  d3<-density(HighParMat[,i])
  plot(d1,col="black",ylim=range(d1$y,d2$y,d3$y),xlim=range(d1$x,d2$x,d3$x),
       main=parNames[i],lwd=2,cex.main=2,lty=1)
  lines(d2,col="red",lwd=2,lty=1)
  lines(d3,col="blue",lwd=2,lty=1)
}
dev.off()


pdf(file="../../figures/Figure5CPliocene_Projections.pdf",height=8.5,width = 11)


par(mfrow=c(2,3),mar=c(2,2,2,2))
plot.new()
legend("topright",legend=c("5m - 25m","5m - 10m","10m - 25m"),
       lty=c(1,1,1),col=c("black","red","blue"),cex=2)
for(k in 6:10){
  d1<-density(FinalcontributionMat[,k])
  d2<-density(LowFinalcontributionMat[,k])
  d3<-density(HighFinalcontributionMat[,k])
  plot(d1,ylim=range(d1$y,d2$y,d3$y),
       xlim=range(d1$x,d2$x,d3$x),main=1600+k*100,col="black",lwd=2,cex.main=2,lty=1)
lines(d2,col="red",lwd=2,lty=1)
lines(d3,col="blue",lwd=2,lty=1)
}



dev.off()

########################################################################################
#Survival Function
pdf(file="../../figures/Figure5CPliocene_Survival.pdf",height=8.5,width = 11)
par(mfrow=c(2,3),mar=c(4,5,4,1))
orderFig<-c(6,8,10)

for(k in orderFig){
  d1<-density(FinalcontributionMat[,k])
  d2<-density(LowFinalcontributionMat[,k])
  d3<-density(HighFinalcontributionMat[,k])
  if(k==5){
    xlim=range(d1$x,d2$x,d3$x,14.5)
  }else{
    xlim=range(d1$x,d2$x,d3$x)
  }
  plot(d1,ylim=range(d1$y,d2$y,d3$y),typ="l",
       xlim=xlim,
       main=paste("Year",1500+k*100),col="black",lwd=2,cex.main=2,lty=1,
       ylab="Density", 
       xlab="AIS Contribution to SLR (m)",cex.lab=1.75)
  lines(d2,col="red",lwd=2,lty=1)
  lines(d3,col="blue",lwd=2,lty=1)
  if(k==6){
    legend("topright",legend=c("5m-25m","5m-10m","10m-25m"),
           lty=c(1,1,1),col=c("black","red","blue"),cex=1.8,seg.len = 1,lwd=c(2,2,2))
  }
}


eSurvival<-function(x){
  x<-x[round(seq(1,length(x),length.out = length(x)*0.1))]
  x<-sort(x)
  y<-1-(1:length(x))/length(x)
  return(list(x=x,y=y))
}

for(k in orderFig){
  d1<-eSurvival(FinalcontributionMat[,k])
  d2<-eSurvival(LowFinalcontributionMat[,k])
  d3<-eSurvival(HighFinalcontributionMat[,k])
  
  plot(d1,ylim=range(d1$y,d2$y,d3$y),
       xlim=range(d1$x,d2$x,d3$x),main=paste("Year",1500+k*100),
       col="black",lwd=2,cex.main=2,typ="l",
       ylab="Survival Probability", 
       xlab="AIS Contribution to SLR (m)",cex.lab=1.75)
  lines(d2,col="red",lwd=2,lty=1)
  lines(d3,col="blue",lwd=2,lty=1)
  
}



dev.off()




##################################################################################################################################
##################################################################################################################################
hpd <- function(samp,p=0.05){
  ## to find an approximate (1-p)*100% HPD interval from a
  ## given posterior sample vector samp
  
  r <- length(samp)
  samp <- sort(samp)
  rang <- matrix(0,nrow=trunc(p*r),ncol=3)
  dimnames(rang) <- list(NULL,c("low","high","mean"))
  for (i in 1:trunc(p*r)) {
    rang[i,1] <- samp[i]
    rang[i,2] <- samp[i+(1-p)*r]
    rang[i,3] <- mean(samp)
  }
  hpd <- rang[order(rang[,3])[1],]
  return(hpd)
}

apply(FinalcontributionMat,2,hpd)
apply(LowFinalcontributionMat,2,hpd)
apply(HighFinalcontributionMat,2,hpd)

