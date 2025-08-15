
rm(list=ls())
burnin=50000
source("../../Official/run/mcmc_source.R")
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Emulation/ElevenPar/")
load("projections_LHS_11.RData")
load("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/mhParameters_2.RData")
load("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/contribution_2.RData")

parMatList<-list()
parMatList[[1]]<-amcmc.out[[1]][-(1:burnin),]
colnames(parMat)<-parNames
parMatList[[3]]<-t(apply(parMat,1,transformLogBase,log=TRUE))
FinalContributionList<-list()
FinalContributionList[[1]]<-ProjMat[,6:10]
FinalContributionList[[3]]<-FinalcontributionMat[,6:10]

load("../PollardThreePar/projections_LHS_Three_Factorial_Edwards.RData")
parMatList[[2]]<-amcmc.out[[1]][-(1:burnin),]
FinalContributionList[[2]]<-ProjMat[,6:10]

pdf(file="../../figures/Figure4ParticleEmulation_Pollard_Projection.pdf",height = 8.5,width=11.5)
par(mfrow=c(2,3),mar=c(2,2,2,2))
plot.new()
legend("topright",legend=c("Particle-based",
                           "Emulation-3",
                           "Emulation-11"),col=c("black","blue","red"),
       cex=1.75,lty=c(1,2,3))
for(i in 1:5){
  d1<-density(FinalContributionList[[1]][,i])
  d2<-density(FinalContributionList[[2]][,i])
  d3<-density(FinalContributionList[[3]][,i])
plot(d1,col="red",ylim=range(d1$y,d2$y,d3$y),xlim=range(d1$x,d2$x,d3$x),
     main=2000+i*100,lwd=2,cex.main=2,lty=3)
  lines(d2,col="blue",lwd=2,lty=2)
  lines(d3,col="black",lwd=2,lty=1)
}

dev.off()

pdf(file="../../figures/Figure4ParticleEmulation_Pollard_Par.pdf",height = 8.5,width=11.5)
par(mfrow=c(3,4),mar=c(2,2,2,2))
plot.new()
legend("topright",legend=c("Particle-based",
                           "Emulation (3 Par)",
                           "Emulation (11 Par)"),col=c("black","blue","red"),
       cex=1.75,lty=c(1,2,3))
emul3<-c(1,6,7)
rest8<-c(2,3,4,5,8,9,10,11)
orderPLot<-c(emul3,rest8)
for(i in orderPLot){
  d1<-density(parMatList[[1]][,i])
  d3<-density(parMatList[[3]][,i])
  d2<-transformLogBase(parPollard,log = TRUE)
  if(i %in% rest8){
    plot(d1,col="red",ylim=range(d1$y,d3$y),xlim=range(d1$x,d2[i],d3$x),
         main=parNames[i],lwd=2,cex.main=2,lty=3)
    abline(v=d2[i],col="blue",lwd=2,lty=2)

  }else{
    k<-which(emul3==i)
    d2<-density(parMatList[[2]][,k])
  
    plot(d1,col="red",ylim=range(d1$y,d2$y,d3$y),xlim=range(d1$x,d2$x,d3$x),
         main=parNames[i],lwd=2,cex.main=2,lty=3)
    polygon(x=c(-10e10,-10e10,10e10,10e10),
            y=c(0,200,200,0), col = "gray")
    lines(d1,col="red",lwd=2,lty=3)
    lines(d2,col="blue",lwd=2,lty=2)
    lines(d3,col="black",lwd=2,lty=1)
    

  }
  lines(d3,col="black",lwd=2,lty=1)
  
  
}
dev.off()




####################################################################################
#Survival Function
pdf(file="../../figures/Figure4ParticleEmulation_Pollard_Survival.pdf",height = 8.5,width=11.5)
par(mfrow=c(2,3),mar=c(4,5,4,1))
orderFig<-c(1,3,5)


for(i in orderFig){
  d1<-density(FinalContributionList[[1]][,i])
  d2<-density(FinalContributionList[[2]][,i])
  d3<-density(FinalContributionList[[3]][,i])
  plot(d1,col="red",ylim=range(d1$y,d2$y,d3$y),xlim=range(d1$x,d2$x,d3$x),ylab="Density", 
       xlab="AIS Contribution to SLR (m)",cex.lab=1.75,
       main=paste("Year",2000+i*100),lwd=2,cex.main=2,lty=3)
  lines(d2,col="blue",lwd=2,lty=2)
  lines(d3,col="black",lwd=2,lty=1)
  if(i==1){
    legend("topleft",legend=c("Particle-based",
                               "Emulation (3 Par)",
                               "Emulation (11 Par)"),col=c("black","blue","red"),
           cex=1.5,lty=c(1,2,3),seg.len = 1,lwd=c(2,2,2))
  }
}

eSurvival<-function(x){
  x<-x[round(seq(1,length(x),length.out = length(x)*0.1))]
  x<-sort(x)
  y<-1-(1:length(x))/length(x)
  return(list(x=x,y=y))
}
for(i in orderFig){
  d1<-eSurvival(FinalContributionList[[1]][,i])
  d2<-eSurvival(FinalContributionList[[2]][,i])
  d3<-eSurvival(FinalContributionList[[3]][,i])
  plot(x=d1$x,y=d1$y,col="red",ylim=range(d1$y,d2$y,d3$y),xlim=range(d1$x,d2$x,d3$x),
       main=paste("Year",2000+i*100),lwd=2,cex.main=2,lty=3,typ="l",ylab="Survival Probability", 
       xlab="AIS Contribution to SLR (m)",cex.lab=1.75)
  lines(x=d2$x,y=d2$y,col="blue",lwd=2,lty=2)
  lines(x=d3$x,y=d3$y,col="black",lwd=2,lty=1)
}


dev.off()
