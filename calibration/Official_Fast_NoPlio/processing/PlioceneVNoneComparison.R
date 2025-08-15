rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_NoPlio/output/")
source("../run/mcmc_source_Tr.R")


load("../../Official_Fast/output/mhParameters_2.RData")
PlioParMat<-parMat
load("mhParameters_2.RData")
colnames(PlioParMat)<-parNames;colnames(parMat)<-parNames
PlioParMat<-t(apply(PlioParMat,1,transformLogBase,log=TRUE))
parMat<-t(apply(parMat,1,transformLogBase,log=TRUE))

pdf(file="../processing/NoPLioceneComparison.pdf",height=8.5,width = 11)
par(mfrow=c(3,4),mar=c(2,2,2,2))
for(i in 1:11){
  d1<-density(PlioParMat[,i])
  d2<-density(parMat[,i])
  plot(d1,col="red",lwd=2,ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),
       main=parNames[i])
  lines(d2,col="black",lwd=2)
  if(i==1){
    legend("topright",legend=c("No Pliocene","With Pliocene"),
           lty=c(1,1),col=c("black","red"))
  }
}


load("../../Official_Fast/output/contribution_2.RData")
finalPost<-FinalcontributionMat
load("contribution_2.RData")


par(mfrow=c(2,3),mar=c(2,2,2,2))
for(k in 5:9){
  d1<-density(FinalcontributionMat[,k])
  d2<-density(finalPost[,k+1])
  # d3<-density(rsPost[,k],na.rm = TRUE)
  plot(d1,ylim=range(d1$y,d2$y),
       xlim=range(d1$x,d2$x),main=1600+k*100)
lines(d2,col="red")
# lines(density(rsPost[,k],na.rm = TRUE),col="blue")
if(k==5){
  legend("topright",legend=c("No Pliocene","With Pliocene"),lty=c(1,1),col=c("black","red"))
}
}



dev.off()

