load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast_Wide/output/contribution_2.RData")
load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast_Wide/output/mhParameters_2.RData")
source("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast_Wide/run/mcmc_source_Split.R")
colnames(parMat)<-parNames
foo<-t(apply(parMat,1,transformLogBase,log=TRUE))
######################################################################################
pdf(file="~/work/LeeEtal-PSUICE-3D/calibration/figures/Appendix_WidePriorCliffVMAX_Par.pdf")
lowCF<-which(foo[,"CLIFFVMAX"]<3.3)

par(mfrow=c(3,4),mar=c(2,2,2,2))
for(i in 0:11){
  if(i==0){
    plot.new()
    legend("topleft",legend=c("CLIFFVMAX < 12000","CLIFFVMAX > 12000"),
           col=c("black","red"),
           lty=c(1,1), cex=0.75)
  }else{
    d1<-density(foo[lowCF,i] )
    d2<-density(foo[-lowCF,i])
    plot(d1,ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),main=parNames[i])
    lines(d2,col="red")
  }
}

dev.off()

pdf(file="~/work/LeeEtal-PSUICE-3D/calibration/figures/Appendix_WidePriorCliffVMAX_Proj.pdf")
obsNames<-c("Pliocene","LIG","LGM","Mod Vol",
            "Mod Area","2100","2200","2300",
            "2400","2500")
par(mfrow=c(2,3),mar=c(2,2,2,2))
for(i in 6:10){
  if(i==0){
    plot.new()
    legend("topleft",legend=c("CLIFFVMAX < 12000","CLIFFVMAX > 12000"),
           col=c("black","red"),
           lty=c(1,1), cex=0.75)
  }else{
    d1<-density(FinalcontributionMat[lowCF,i] ,na.rm = TRUE)
    d2<-density(FinalcontributionMat[-lowCF,i],na.rm = TRUE)
    plot(d1,ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),
         main=obsNames[i])
    lines(d2,col="red")
  }
}
dev.off()

pdf(file="~/work/LeeEtal-PSUICE-3D/calibration/figures/Appendix_WidePriorCliffVMAX_Obs.pdf",
    height=8.5,width = 11)
par(mfrow=c(2,3),mar=c(4,5,4,1))
for(i in 0:5){
  if(i==0){
    plot.new()
    legend("topright",legend=c("CLIFFVMAX < 12000","CLIFFVMAX > 12000"),
           col=c("black","red"),
           lty=c(1,1), cex=1.8)
    
  }else{
    d1<-density(FinalcontributionMat[lowCF,i] ,na.rm = TRUE)
    d2<-density(FinalcontributionMat[-lowCF,i],na.rm = TRUE)
    plot(d1,ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),
         lwd=2,cex.main=2,
         main=obsNames[i],
         col="black",
         ylab="Density", 
         xlab="AIS Contribution to SLR (m)",cex.lab=1.75)
    lines(d2,col="red")
  }
}
dev.off()


pdf(file="~/work/LeeEtal-PSUICE-3D/calibration/figures/Appendix_WidePriorCliffVMAX_Survival.pdf",
    height=8.5,width = 11)
par(mfrow=c(2,3),mar=c(4,5,4,1))
orderFig<-c(6,8,10)

for(k in orderFig){
  d1<-density(FinalcontributionMat[lowCF,k] ,na.rm = TRUE)
  d2<-density(FinalcontributionMat[-lowCF,k],na.rm = TRUE)
  
  plot(d1,ylim=range(d1$y,d2$y),typ="l",
       xlim=range(d1$x,d2$x),
       main=paste("Year",1500+k*100),col="black",lwd=2,cex.main=2,lty=1,
       ylab="Density", 
       xlab="AIS Contribution to SLR (m)",cex.lab=1.75)
  lines(d2,col="red",lwd=2,lty=1)
  if(k==6){
    legend("topright",legend=c("CLIFFVMAX < 12000","CLIFFVMAX > 12000"),
           lty=c(1,1),col=c("black","red"),cex=1.8,seg.len = 1,lwd=c(2,2))
  }
}


eSurvival<-function(x){
  x<-x[round(seq(1,length(x),length.out = length(x)*0.1))]
  x<-sort(x)
  y<-1-(1:length(x))/length(x)
  return(list(x=x,y=y))
}

for(k in orderFig){
  d1<-eSurvival(FinalcontributionMat[lowCF,k])
  d2<-eSurvival(FinalcontributionMat[-lowCF,k])
  
  
  plot(d1,ylim=range(d1$y,d2$y),
       xlim=range(d1$x,d2$x),main=paste("Year",1500+k*100),
       col="black",lwd=2,cex.main=2,typ="l",
       ylab="Survival Probability", 
       xlab="AIS Contribution to SLR (m)",cex.lab=1.75)
  lines(d2,col="red",lwd=2,lty=1)
  
}



dev.off()



pdf(file="~/work/LeeEtal-PSUICE-3D/calibration/figures/Appendix_WidePriorCliffVMAX_Map.pdf")
XMat<-expand.grid(seq(0,1,length.out = 70),
                  seq(0,1,length.out = 70))

par(mfrow=c(5,5),mar=c(2,2,2,2))
plot.new()
legend("topleft",legend="CLIFFVMAX < 12000", cex=0.75)
keepInd<-sample(lowCF,24)
for(k in keepInd){
  print(k)
  image(initResultsList[[2]][[k]][[3]])
  points(x=XMat[iceInd,1],
         y=XMat[iceInd,2],pch=15)
}

rmInd<-sample((1:2015)[!((1:2015)%in%keepInd)],24)
par(mfrow=c(5,5),mar=c(2,2,2,2))
plot.new()
legend("topleft",legend="CLIFFVMAX > 3.1", cex=0.75)
for(k in rmInd){
  image(initResultsList[[2]][[k]][[3]])
  points(x=XMat[iceInd,1],
         y=XMat[iceInd,2],pch=15)
}


dev.off()