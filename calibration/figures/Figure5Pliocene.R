rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast_NoPlio/output/")
source("../run/mcmc_source_Tr.R")


load("../../Spatial_Fast/output/mhParameters_2.RData")
PlioParMat<-parMat
load("mhParameters_2.RData")
colnames(PlioParMat)<-parNames;colnames(parMat)<-parNames
PlioParMat<-t(apply(PlioParMat,1,transformLogBase,log=TRUE))
parMat<-t(apply(parMat,1,transformLogBase,log=TRUE))

pdf(file="../../figures/Figure5Pliocene_Par.pdf",height=8.5,width = 11)
par(mfrow=c(3,4),mar=c(2,2,2,2))
plot.new()
legend("topright",legend=c("With Pliocene","Without Pliocene"),
       lty=c(1,2),col=c("black","red"),cex=2)

for(i in 1:11){
  d1<-density(PlioParMat[,i])
  d2<-density(parMat[,i])
  plot(d1,col="black",ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),
       main=parNames[i],lwd=2,cex.main=2,lty=1)
  lines(d2,col="red",lwd=2,lty=2)
}
dev.off()


pdf(file="../../figures/Figure5Pliocene_Projections.pdf",height=8.5,width = 11)
load("../../Spatial_Fast/output/contribution_2.RData")
finalPost<-FinalcontributionMat
load("contribution_2.RData")


par(mfrow=c(2,3),mar=c(2,2,2,2))
plot.new()
legend("topright",legend=c("With Pliocene","Without Pliocene"),
       lty=c(1,2),col=c("black","red"),cex=2)
for(k in 5:9){
  d1<-density(finalPost[,k])
  d2<-density(FinalcontributionMat[,k])
  # d3<-density(rsPost[,k],na.rm = TRUE)
  plot(d1,ylim=range(d1$y,d2$y),
       xlim=range(d1$x,d2$x),main=1600+k*100,col="black",lwd=2,cex.main=2,lty=1)
lines(d2,col="red",lwd=2,lty=2)
}



dev.off()

########################################################################################
#Survival Function
pdf(file="../../figures/Figure5Pliocene_Survival.pdf",height=8.5,width = 11)
par(mfrow=c(2,4),mar=c(2,2,2,2))
orderFig<-c(5,7,9)
plot.new()
legend("topright",legend=c("With Pliocene","Without Pliocene"),
       lty=c(1,2),col=c("black","red"),cex=2)
for(k in orderFig){
  d1<-density(finalPost[,k])
  d2<-density(FinalcontributionMat[,k])
  # d3<-density(rsPost[,k],na.rm = TRUE)
  plot(d1,ylim=range(d1$y,d2$y),
       xlim=range(d1$x,d2$x),main=1600+k*100,col="black",lwd=2,cex.main=2,lty=1)
  lines(d2,col="red",lwd=2,lty=2)
}


eSurvival<-function(x){
  x<-x[round(seq(1,length(x),length.out = length(x)*0.1))]
  x<-sort(x)
  y<-1-(1:length(x))/length(x)
  return(list(x=x,y=y))
}
plot.new()
for(k in orderFig){
  d1<-eSurvival(finalPost[,k])
  d2<-eSurvival(FinalcontributionMat[,k])
  plot(x=d1$x,y=d1$y,col="black",ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),
       main=1600+k*100,lwd=2,cex.main=2,lty=1,typ="l")
  lines(x=d2$x,y=d2$y,col="red",lwd=2,lty=2)
}



dev.off()