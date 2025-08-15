# Code for DOE meeting
rm(list=ls())
setwd("~/Box Sync/LeeEtal-PSUICE-3D/calibration/Official/output/")
load("contribution_3.RData")
postContribution<-FinalcontributionMat[,6:7]
load("rsParameters_1.RData")
sle<-57.554
FinalcontributionMat<-matrix(NA,nrow=71,ncol=10)
FinalcontributionMat[,1]<-sle-contributionMat[,1] # Pliocene
FinalcontributionMat[,2]<-sle-contributionMat[,2] # LIG
FinalcontributionMat[,3]<-contributionMat[,6]-contributionMat[,3] # LGM Future
FinalcontributionMat[,4]<-contributionMat[,4]/1e+15 #Modern Volume
FinalcontributionMat[,5]<-contributionMat[,5]/1e+12 # Modern Grounded Area
FinalcontributionMat[,6]<-contributionMat[,6]-contributionMat[,8] #SLR 2100
FinalcontributionMat[,7]<-contributionMat[,6]-contributionMat[,9] #SLR 2200
FinalcontributionMat[,8]<-contributionMat[,6]-contributionMat[,10] #SLR 2300
FinalcontributionMat[,9]<-contributionMat[,6]-contributionMat[,11] #SLR 2400
FinalcontributionMat[,10]<-contributionMat[,6]-contributionMat[,12] #SLR 2500
priorContribution<-FinalcontributionMat[,6:7]
load("pollardResults.RData")
pollardContribution<-rep(resultsPollard[[2]][4,3],2)-resultsPollard[[2]][6:7,3]

masterContribution<-rbind(pollardContribution,priorContribution,postContribution)
dim(masterContribution)

n<-nrow(postContribution)
colVect<-c("black","blue")
mainVect<-c("AIS contribution to \n Sea Level Change in 2100","AIS contribution to \n Sea Level Change in 2200")
# pdf(file="DOE_Figures.pdf",height=6, width=11)
par(mfrow=c(1,2),mar=c(5, 5, 4, 2) + 0.1)
for(i in 1:2){
  d1<-density(priorContribution[,i],na.rm=TRUE)
  d2<-density(postContribution[,i],na.rm=TRUE)
  plot(d1,xlim=range(d1$x,d2$x),ylim=range(d1$y,d2$y),col=colVect[1],main=mainVect[i],lwd=2,
       xlab="Meters",ylab="Probability Density",cex.lab=1.5,cex.main=2)
  lines(d2,col=colVect[2],lwd=2)
  abline(v=pollardContribution[i],col="red",lwd=2)
  # legend("topleft",legend=c("Pre-Calibration","Post-Calibration","Expert Settings"),lwd=rep(2,3),col=c("black","blue","red"),
  #        cex=1.22,x.intersp = 0.2)
}
# dev.off()
