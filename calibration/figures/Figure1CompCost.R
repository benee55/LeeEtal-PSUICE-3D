rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/figures/")
multiplierParticle<-2*15 # cycles * mutations
multiplierNaive<-10*100
start<-10/60/60
end<-15*20/60+1
X<-seq(start,end,length.out = 1000)
particleY<-multiplierParticle*X
iter<-100000
MCMCY<-X*iter
naivePF<-X*multiplierNaive

dev.off()
pdf(file="Figure1CompCost.pdf", height=8.5, width=11)
par(mar=c(4.5,6.1,2,2))
plot(x=X,y=particleY,typ="l",ylim=range(MCMCY+1e+8,particleY),
     xlim=range(-1.2,X),
     xlab="Computer Model Run Time (hours)",ylab="",lwd=2,
     log=c("y"),yaxt='n', xaxt="n",cex.lab=1.5,cex.axis = 1.5)

axis(1, at=0:6, labels=0:6,tick = TRUE)

timeSeq<-c(1,24,168,30*24,365*24,365*24*10,365*24*50)
timeLab<-c("1 hour", "1 day", "1 week", "1 month", "1 year",
           "10 years", "50 years")
text(y=timeSeq, x=par("usr")[1] - 0.45, labels = timeLab,
     srt = 0, xpd = TRUE,cex=1.3)
text(y=MCMCY[length(MCMCY)]+1e+8, x=par("usr")[1] - 0.47, labels= "Calibration \n Walltime",
     srt = 0, xpd = TRUE,cex=1.5)

text(y=MCMCY[length(MCMCY)]+1e+7,x=-0.68,
     labels = "This Study: \n PSU3D-ICE \n 80km Resolution \n MCMC: ~2.9 years \n Std: ~10.4 days \n Adapt: ~7.5 hours",
     col="black",cex=1.3)
text(y=MCMCY[length(MCMCY)]+1e+7,x=1+0.9,
     labels = " \n PSU3D-ICE \n 40km Resolution \n MCMC: ~11.4 years \n Std: ~41 days \n Adapt: ~30 hours",
     col="blue",cex=1.3)
text(y=MCMCY[length(MCMCY)]+1e+7,x=4+0.9,
     labels = "\n PSU3D-ICE \n 20km Resolution \n MCMC: ~45.6 years \n Std: ~5.5 months \n Adapt: ~5 days",
     col="red",cex=1.3)

axis(2, at=timeSeq, labels=NA,tick = TRUE)
lines(x=X,y=naivePF,lty=2,lwd=2)
lines(x=X,y=MCMCY,lty=3,lwd=2)

abline(v=15/60,lwd=3)
abline(v=15*4/60,lwd=3,col="blue")
abline(v=15*16/60,lwd=3,col="red")
legend("bottomright",  legend=c("MCMC","Standard Particle","Adaptive Particle"),
       lty=c(3,2,1),cex=1.4,lwd=c(2,2,2))
dev.off()
