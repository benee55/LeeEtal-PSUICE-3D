rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/")
source("../run/mcmc_source_Tr.R")

load("mhParameters_2.RData")
PostParMat<-parMat
load("mhParameters_0.RData")
colnames(PostParMat)<-parNames;colnames(parMat)<-parNames
PostParMat<-t(apply(PostParMat,1,transformLogBase,log=TRUE))
parMat<-t(apply(parMat,1,transformLogBase,log=TRUE))


par(mfrow=c(3,4),mar=c(2,2,2,2))
plot.new()
legend("topright",legend=c("Posterior: Calibration","Prior: No Calibration"),
       lty=c(1,2),col=c("black","red"),cex=2)

for(i in 1:11){
  d1<-density(PostParMat[,i])
  foo<-boundMat[3,i]-boundMat[1,i]
  priorX<-seq(boundMat[1,i]-0.1*foo,boundMat[3,i]+0.1*foo,length.out = 100)
  priorY<-dunif(x = priorX,min = boundMat[1,i],max=boundMat[3,i])
  plot(d1,col="black",ylim=range(d1$y,priorY),xlim=range(d1$x,priorX),
       main=parNames[i],lwd=2,cex.main=2)
  lines(x=priorX,y=priorY,col="red",lwd=2,lty=2)
}

load("contribution_2.RData")
finalPost<-FinalcontributionMat
load("../../figures/priorSLE_1.RData")
colnames(SLRMat)<-c("plio","lig","lgm","mod-vol","mod-area","mod",
                    "obs","2100","2200","2300","2400","2500")
priorContribution<-function(x){
 sle<-57.554
  output<-c(sle-x["plio"],
            sle-x["lig"],
            x["mod"]- x["lgm"],
            x["mod-vol"]/1e+15,
            x["mod-area"]/1e+12,
            x["mod"]- x["2100"],
            x["mod"]- x["2200"],
            x["mod"]- x["2300"],
            x["mod"]- x["2400"],
            x["mod"]- x["2500"])
  
  return(output)
}

priorVals<-t(apply(SLRMat,1,priorContribution))

pdf(file="../../figures/Figure3PosteriorPrior.pdf",height=8.5,width = 11)
par(mfrow=c(2,3),mar=c(2,2,2,2))
plot.new()
legend("topright",legend=c("Posterior: Calibration","Prior: No Calibration"),
       lty=c(1,2),col=c("black","red"),cex=2)
for(k in 6:10){
  d1<-density(FinalcontributionMat[,k],na.rm = TRUE)
  d2<-density(priorVals[,k],na.rm = TRUE)
  plot(d1,ylim=range(d1$y,d2$y),
       xlim=range(d1$x,d2$x),main=1500+k*100,lwd=2,cex.main=2,
       col="black")
  lines(d2,col="red",lwd=2,lty=2)
}



dev.off()



#############################################################################################
# Survival Function 
pdf(file="../../figures/Figure3PosteriorPrior_Survival.pdf",height=8.5,width = 11)
par(mfrow=c(2,4),mar=c(2,2,2,2))
orderFig<-c(6,8,10)
plot.new()
legend("topright",legend=c("Posterior: Calibration","Prior: No Calibration"),
       lty=c(1,2),col=c("black","red"),cex=1.55)
for(k in orderFig){
  d1<-density(FinalcontributionMat[,k],na.rm = TRUE)
  d2<-density(priorVals[,k],na.rm = TRUE)
  plot(d1,ylim=range(d1$y,d2$y),
       xlim=range(d1$x,d2$x),main=1500+k*100,lwd=2,cex.main=2,
       col="black")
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
  d1<-eSurvival(FinalcontributionMat[,k])
  d2<-eSurvival(priorVals[,k])
  plot(x=d1$x,y=d1$y,col="black",ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),
       main=1500+k*100,lwd=2,cex.main=2,lty=1,typ="l")
  lines(x=d2$x,y=d2$y,col="red",lwd=2,lty=2)
}



dev.off()
