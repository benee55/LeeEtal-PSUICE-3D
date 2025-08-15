
rm(list=ls())
burnin=10000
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
FinalContributionList[[1]]<-ProjMat[-(1:burnin),]
FinalContributionList[[3]]<-FinalcontributionMat[,6:10]

load("../ThreePar/projections_LHS_Three.RData")
parMatList[[2]]<-amcmc.out[[1]][-(1:burnin),]
FinalContributionList[[2]]<-ProjMat[-(1:burnin),6:10]

pdf(file="../../figures/Figure4ParticleEmulation.pdf",height = 8.5,width=11.5)
par(mfrow=c(2,3),mar=c(2,2,2,2))
plot.new()
legend("topright",legend=c("Particle-based",
                           "Emulation-3",
                           "Emulation-11"),col=c("black","blue","red"),
       cex=2,lty=c(1,2,3))
for(i in 1:5){
  d1<-density(FinalContributionList[[1]][,i])
  d2<-density(FinalContributionList[[2]][,i])
  d3<-density(FinalContributionList[[3]][,i])
plot(d1,col="red",ylim=range(d1$y,d2$y,d3$y),xlim=range(d1$x,d2$x,d3$x),
     main=2000+i*100,lwd=2,cex.main=2,lty=3)
  lines(d2,col="blue",lwd=2,lty=2)
  lines(d3,col="black",lwd=2,lty=1)
  }

par(mfrow=c(3,4),mar=c(2,2,2,2))
plot.new()
legend("topright",legend=c("Particle-based",
                           "Emulation-3",
                           "Emulation-11"),col=c("black","blue","red"),
       cex=2,lty=c(1,2,3))
emul3<-c(4,9,11)
for(i in 1:11){
  d1<-density(parMatList[[1]][,i])
  d3<-density(parMatList[[3]][,i])
  d2<-transformLogBase(parPollard,log = TRUE)
  if(i %in% c(1,2,3,5,6,7,8,10)){
    plot(d1,col="red",ylim=range(d1$y,d3$y),xlim=range(d1$x,d2[i],d3$x),
         main=parNames[i],lwd=2,cex.main=2,lty=3)
    abline(v=d2[i],col="blue",lwd=2,lty=2)

  }else{
    k<-which(emul3==i)
    d2<-density(parMatList[[2]][,k])
  
    plot(d1,col="red",ylim=range(d1$y,d2$y,d3$y),xlim=range(d1$x,d2$x,d3$x),
         main=parNames[i],lwd=2,cex.main=2,lty=3)
    polygon(x=c(boundMat[1,i]-10,boundMat[1,i]-10,
                boundMat[3,i]+10,boundMat[3,i]+10),
            y=c(0,2,2,0), col = "gray")
    lines(d1,col="red",lwd=2,lty=3)
    lines(d2,col="blue",lwd=2,lty=2)
    

  }
  lines(d3,col="black",lwd=2,lty=1)
  
  
}
dev.off()
