rm(list=ls())
source("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/run/mcmc_source_Tr.R")
load("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/contribution_2.RData")
foo<-FinalcontributionMat
load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/contribution_2.RData")
bar<-FinalcontributionMat

pdf(file="~/work/LeeEtal-PSUICE-3D/calibration/figures/FigureAppendix_SpatialDiff.pdf")
par(mfrow=c(3,4),mar=c(2,2,2,2))
yearLab<-c("Pliocene","LIG","LGM","Mod Vol", "Mod Area",2100,2200,2300,2400,2500)
for( i in 0:10){
  if(i==0){
    plot(x=1,y=1,typ="n")  
    legend("topright",legend=c("No Constraints",
                               "Spatial Constraints"),
           col=c("blue","red"),
           lty=c(1,1),
           lwd=c(2,2))
  }else{
    d0<-density(foo[,i])
    d1<-density(bar[,i])
    plot(d0,xlim=range(d0$x,d1$x),ylim=range(d0$y,d1$y),col="blue",
         main=yearLab[i],lwd=2)
    lines(d1,col="red",lwd=2)
  }
  
}

load("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/mhParameters_2.RData")
colnames(parMat)<-parNames
foo<-t(apply(parMat,1,transformLogBase,log=TRUE))
load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/mhParameters_2.RData")
colnames(parMat)<-parNames
bar<-t(apply(parMat,1,transformLogBase,log=TRUE))

par(mfrow=c(3,4),mar=c(2,2,2,2))
yearLab<-parNames
for( i in 0:11){
  if(i==0){
    plot(x=1,y=1,typ="n")  
    legend("topright",legend=c("No Constraints",
                               "Spatial Constraints"),
           col=c("blue","red"),
           lty=c(1,1),
           lwd=c(2,2))
  }else{
    d0<-density(foo[,i])
    d1<-density(bar[,i])

    plot(d0,xlim=range(d0$x,d1$x),ylim=range(d0$y,d1$y),col="blue",
         main=yearLab[i],lwd=2)
    lines(d1,col="red",lwd=2)
    
  }
  
}

dev.off()

