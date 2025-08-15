rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast_Wide/output/")
source("../run/mcmc_source_Split.R")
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
# Parameters
parMatList<-list()
contributionList<-list()
# Wide Priors
load("mhParameters_2.RData")
colnames(parMat)<-parNames
parMatList[[1]]<-t(apply(parMat,1,transformLogBase,log=TRUE))
load("contribution_2.RData")
colnames(FinalcontributionMat)<-c("plio","lig","lgm","mod-vol","mod-area",
                                  "2100","2200","2300","2400","2500")
contributionList[[1]]<-FinalcontributionMat
apply(contributionList[[1]],2,function(x){c(mean(x),hpd(x))})

# Regular Priors
load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/mhParameters_2.RData")
colnames(parMat)<-parNames
parMatList[[2]]<-t(apply(parMat,1,transformLogBase,log=TRUE))
load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/contribution_2.RData")
colnames(FinalcontributionMat)<-c("plio","lig","lgm","mod-vol","mod-area",
                                  "2100","2200","2300","2400","2500")
contributionList[[2]]<-FinalcontributionMat
apply(contributionList[[2]],2,function(x){c(mean(x),hpd(x))})

# Figure 
pdf(file="../../figures/Figure6APriorSensitivity_Par.pdf",height=8.5,width = 11)
par(mfrow=c(3,4),mar=c(2,2,2,2))
plot.new()
legend("topleft",legend=c("Narrow Priors","Wide Priors"),
       lty=c(1,2),col=c("black","red"),cex=1.9)

for(i in 1:11){
  d1<-density(parMatList[[2]][,i])
  d2<-density(parMatList[[1]][,i])
  plot(d1,col="black",ylim=range(d1$y,d2$y),
       xlim=range(d1$x,d2$x),
       main=parNames[i],lwd=2,cex.main=2)
  lines(d2,col="red",lwd=2,lty=2)
}

dev.off()

pdf(file="../../figures/Figure6APriorSensitivity_Projections.pdf",height=8.5,width = 11)
par(mfrow=c(2,3),mar=c(2,2,2,2))
plot.new()
legend("topright",legend=c("Narrow Priors","Wide Priors"),
       lty=c(1,2),col=c("black","red"),cex=2)
for(k in 6:10){
  d1<-density(contributionList[[2]][,k],na.rm = TRUE)
  d2<-density(contributionList[[1]][,k],na.rm = TRUE)
  plot(d1,ylim=range(d1$y,d2$y),
       xlim=range(d1$x,d2$x),main=1500+k*100,lwd=2,cex.main=2,
       col="black")
  lines(d2,col="red",lwd=2,lty=2)
}

dev.off()

pdf(file="../../figures/Figure6APriorSensitivity_ObsRecords.pdf",height=8.5,width = 11)
par(mfrow=c(2,3),mar=c(4,5,4,1))
contNames<-c("Pliocene","LIG",
             "LGM","Mod-Vol","Mod-Area")
plot.new()
legend("topright",legend=c("Narrow Priors","Wide Priors"),
       lty=c(1,2),col=c("black","red"),cex=2)
for(k in 1:5){
  d1<-density(contributionList[[2]][,k],na.rm = TRUE)
  d2<-density(contributionList[[1]][,k],na.rm = TRUE)
  plot(d1,ylim=range(d1$y,d2$y),
       xlim=range(d1$x,d2$x),main=contNames[k],lwd=2,cex.main=2,
       col="black",
       ylab="Density", 
       xlab="AIS Contribution to SLR (m)",cex.lab=1.75)
  lines(d2,col="red",lwd=2,lty=2)
}
dev.off()
######################################################################################
# Survival Function 
pdf(file="../../figures/Figure6APriorSensitivity_Survival.pdf",height=8.5,width = 11)
par(mfrow=c(2,3),mar=c(4,5,4,1))

orderFig<-c(6,8,10)
for(k in orderFig){
  d1<-density(contributionList[[2]][,k],na.rm = TRUE)
  d2<-density(contributionList[[1]][,k],na.rm = TRUE)
  plot(d1,ylim=range(d1$y,d2$y),
       xlim=range(d1$x,d2$x),
       main=paste("Year",1500+k*100),col="black",lwd=2,cex.main=2,lty=1,
       ylab="Density", 
       xlab="AIS Contribution to SLR (m)",cex.lab=1.75)
  lines(d2,col="red",lwd=2,lty=2)
  if(k==6){
    legend("topright",legend=c("Narrow Priors","Wide Priors"),
           lty=c(1,2),col=c("black","red"),cex=1.8,seg.len = 1,lwd=c(2,2,2))
    
  }
}

eSurvival<-function(x){
  x<-x[round(seq(1,length(x),length.out = length(x)*0.1))]
  x<-sort(x)
  y<-1-(1:length(x))/length(x)
  return(list(x=x,y=y))
}

for(k in orderFig){
  d1<-eSurvival(contributionList[[2]][,k])
  d2<-eSurvival(contributionList[[1]][,k])
  plot(x=d1$x,y=d1$y,ylim=range(d1$y,d2$y),
       xlim=range(d1$x,d2$x),main=paste("Year",1500+k*100),
       col="black",lwd=2,cex.main=2,typ="l",
       ylab="Survival Probability", 
       xlab="AIS Contribution to SLR (m)",cex.lab=1.75)
  lines(x=d2$x,y=d2$y,col="red",lwd=2,lty=2)
}
dev.off()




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

regHPD<-apply(contributionList[[2]],2,hpd)
wideHPD<-apply(contributionList[[1]],2,hpd)

dispHPD<-function(x){paste(round(x[3],1),
                           " (",round(x[1],1),", ",
                           round(x[2],1),")",sep="")}

comboTable<-rbind(apply(regHPD[,6:10],2,dispHPD),
      apply(wideHPD[,6:10],2,dispHPD))
rownames(comboTable)<-c("Narrow","Wide")
library("xtable")

print(xtable(comboTable,digits = 2))
