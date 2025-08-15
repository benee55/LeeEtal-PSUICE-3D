rm(list = ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/")
source("../run/mcmc_source_Tr.R")


ens=2015
meanvar<-0.5379547;sdvar<-0.1259628 #Values from the test runs
dat1<-rnorm(ens,mean=meanvar,sd=sdvar)
empirBattaBS<-vector("numeric")
breaks<-200
for(j in 1:1000){
  dat2<-rnorm(ens,mean=meanvar,sd=sdvar)
  empirBattaBS[j]<-battaDistance(dat.current=dat1,dat.previous=dat2,breaks=breaks)
  bdMCRange<-quantile(empirBattaBS,probs = c(0.025,0.5,0.975),na.rm = TRUE)
}
save(bdMCRange,file="Empirical_BD.RData")

load("combo1.RData")
foo<-vector("numeric")
t<-1:15
tp<-rep(15,length(t))
for(k in 1:length(t)){
  foo[k]<-battaDistance(dat.current=comboList[[t[k]]][[2]][,6],
                     dat.previous=comboList[[tp[k]]][[2]][,6],breaks=breaks)  
}

dev.off()
plot.ts(foo,lwd=2,ylim=range(foo,0));abline(h=bdMCRange,col="red",lwd=2)
bdMCRange

load("../../Official_Fast/output/contribution_1.RData")
par(mfrow=c(2,3),mar=c(2,2,2,2))
for(i in 1:5){
  d1<-density(FinalcontributionMat[,5+i])
  d2<-density(comboList[[15]][[2]][,5+i])
  plot(d1,ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),main=2000+i*100)
  lines(d2,col="red")
}
