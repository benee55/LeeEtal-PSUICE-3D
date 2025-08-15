# Plot Progression of the Cycles
rm(list=ls())
load("~/work/ImportanceSampling/BayarriResults_n2000_i10.RData")
load("~/work/ImportanceSampling/MCMCResults.RData")
pdf(file=paste("~/work/LeeEtal-PSUICE-3D/calibration/figures/ToyIncorporation.pdf"),height=8.5,width=11)

par(mfrow=c(2,2),mar=c(4,4,4,4))
for(kk in 1:length(tempSeq)){
  #PLot - Cycles and ESS
  plot(x=tempSeq[[kk]],y=ESS[[kk]],typ="l",ylim=range(ens/2,ESS[[kk]]),
       main=paste("Cycle ",kk,sep=""),ylab="ESS",xlab="Incorporation Increment",
       cex.lab=1.3,cex.main=1.5);
  abline(v=c(0.1,1-cumulTemp[kk]),col="blue",lwd=2);
  abline(h=ens/2,col="red",lwd=2)
  points(x=useTemp[kk],y=useESS[kk],pch=16,cex=2,col="orange")
if(kk==1){
  legend(x=0.4,y=1000, legend=c("ESS threshold (N/2)","Optimal Incorporation\nIncrement"),
         lty=c(1,NA),pch=c(NA,16),col=c("red","orange"),cex=1.5,bty="n")
}
}
dev.off()

pdf(file=paste("~/work/LeeEtal-PSUICE-3D/calibration/figures/Toydensity.pdf"),height=8.5,width=11)
par(mfrow=c(4,4),mar=c(4,4,4,4))
for(kk in 1:length(tempSeq)){
for(i in 1:4){
  d1<-density(amcmc.out[[1]][,i])
  d2<-density(newPar[[kk]][,i])
  plot(d1,col="red",ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),main=paste("Cycle ",kk, "\n", parNames[i],sep=""),
       xlab="Value",ylab="Density",lwd=2)
  lines(d2,col="blue",lwd=2)
  
  if(kk==1 & i==1){
    legend("topright", legend=c("Particle-based","MCMC \n(gold standard)"),
           lty=c(1,1),col=c("blue","red"),bty="n")
}
 
  }
}

dev.off()

par(mfrow=c(4,5),mar=c(2,2,2,2))
for(kk in 1:length(tempSeq)){
  #PLot - Cycles and ESS
  plot(x=tempSeq[[kk]],y=ESS[[kk]],typ="l",ylim=range(ens/2,ESS[[kk]]),
       main="ESS vs. Gamma",ylab="ESS",xlab="Power of Likelihood");
  abline(v=c(0.1,1-cumulTemp[kk]),col="blue",lwd=2);
  abline(h=ens/2,col="red",lwd=2)
  points(x=useTemp[kk],y=useESS[kk],pch=16,cex=2,col="orange")
  #PLot - Densities 
  for(i in 1:4){
    d1<-density(amcmc.out[[1]][,i])
    d2<-density(newPar[[kk]][,i])
    plot(d1,col="blue",ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),main=parNames[i])
    lines(d2,col="black")
  }
}
##################################################################################################################


########################################################################
#SUmmary of Densities
par(mfrow=c(2,2),mar=c(2,2,2,2))
cycle=4
colVect<-rep(1:(cycle-1),each=pfIter)
for(j in 1:4){
  plot(x=1:ncol(summaryMat[[j]]),y=summaryMat[[j]][1,],
       typ="n",ylim=range(summaryMat[[j]][1:3,]),
       main=parNames[j])  
  lines(x=1:ncol(summaryMat[[j]]),y=summaryMat[[j]][1,],lty=1,col=colVect)
  lines(x=1:ncol(summaryMat[[j]]),y=summaryMat[[j]][2,],lty=2,col=colVect)
  lines(x=1:ncol(summaryMat[[j]]),y=summaryMat[[j]][3,],lty=2,col=colVect)
  abline(h=hpd(amcmc.out[[1]][,j])[1:2],col="red",lwd=1)
}


par(mfrow=c(1,1))
plot(x=1:length(battEnd),y=battEnd,main="BD-Mu",
     ylim=range(bdRange[1:3],battEnd),lwd=2,typ="n")
for(i in 1:(cycle)){
  plotSeq<-((i-1)*pfIter)+(1:pfIter)
  lines(x=plotSeq,y=battEnd[plotSeq],col=i)
  abline(v=plotSeq[pfIter],col=i,lwd=2)
}
abline(h=bdRange[3],lwd=2,lty=2)


# 
# par(mfrow=c(2,2),mar=c(2,2,2,2))
# for(j in 1:4){
#   d1<-density(resultsMat[[j]][,40])
#   d2<-density(resultsMat[[j]][,38])
#   d3<-density(resultsMat[[j]][,36])
#   d4<-density(resultsMat[[j]][,34])
#   d5<-density(amcmc.out[[1]][,j])
#   plot(d1,col="black",ylim=range(d1$y,d2$y,d3$y,d4$y,d5$y),
#        xlim=range(d1$x,d2$x,d3$x,d4$x,d5$x),
#        main=parNames[j])
#   lines(d2,col="red")
#   lines(d3,col="blue")
#   lines(d4,col="brown")
#   lines(d5,col="green",lwd=2)
# }

dev.off()
# Run 5 iterations & check BD at each time
PFresults<-apply(testDat[[1]][[hk]],2,function(x)c(mean(x),hpd(x)))
PFresults