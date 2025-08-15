# Figures for Klaus
# Figure 1 
rm(list=ls())
library(RColorBrewer)
burnin=50000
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
FinalContributionList[[1]]<-ProjMat
FinalContributionList[[3]]<-FinalcontributionMat

load("../PollardThreePar/projections_LHS_Three_Factorial_Edwards.RData")
parMatList[[2]]<-amcmc.out[[1]][-(1:burnin),]
FinalContributionList[[2]]<-ProjMat
colnames(FinalcontributionMat)<-c("Pliocene","Last Interglacial Age","Last Glacial Maximum",
                                  "Modern Volume", "Modern Grounded Area","Year 2100",
                                  "Year 2200", "Year 2300", "Year 2400", "Year 2500")
labs<-c("Pliocene","Last Interglacial Age","Last Glacial Max",
        "Modern Volume", "Modern Grounded Area","Year 2100",
        "Year 2200", "Year 2300", "Year 2400", "Year 2500")

darkPal<-brewer.pal(n = 3, name = "Dark2")
lower.window<-c(5,3.5,-15,24.4,10.8)
upper.window<-c(25,7.5,-5,29.4,13.8)# Pollard said set upper Pliocene bound to be 25m
windows<-matrix(c(lower.window,upper.window),nrow=2,ncol=5,byrow = TRUE)

midMod<-windows[1,4]+(windows[2,4]-windows[1,4])/2
FinalContributionList[[1]][,4]<-FinalContributionList[[1]][,4]-midMod
FinalContributionList[[2]][,4]<-FinalContributionList[[2]][,4]-midMod
FinalContributionList[[3]][,4]<-FinalContributionList[[3]][,4]-midMod
windows[,4]<-windows[,4]-midMod

pdf(file="~/work/LeeEtal-PSUICE-3D/calibration/figures/KlausNature/Figure1.pdf",
    height=11,width=8.5)
par(mfrow=c(7,1), mar=c(2.5,0,0,0))
for(kk in c(2,1)){
  for(i in c(10,8,6,4,3,2,1)){
    if( i %in% c(1,2,3,4)){
      d1<-density(FinalContributionList[[3]][,i], from=windows[1,i]-0.15, to = windows[2,i]+0.15)
      d2<-density(FinalContributionList[[kk]][,i], from=windows[1,i]-0.15, to = windows[2,i]+0.15)
    }else{
      d1<-density(FinalContributionList[[3]][,i])
      d2<-density(FinalContributionList[[kk]][,i])    
    }
    
    
    plot(d1, col=darkPal[3], ylim=range(d1$y,d2$y), 
         lwd=3, main = "",axes=FALSE,xlim=c(-27,27)
         # xlim=c(min(windows,
         #            FinalContributionList[[kk]][,c(1,2,3,4,6)],
         #            FinalContributionList[[3]][,c(1,2,3,4,6)])-5,
         #        max(windows,
         #            FinalContributionList[[kk]][,c(1,2,3,4,6)],
         #            FinalContributionList[[3]][,c(1,2,3,4,6)])+5)
    )
    legend(x=-32, y= max(range(d1$y,d2$y)),legend=labs[i],bty = "n", cex=2.75)  
    lines(d2, col=darkPal[2],lwd=3)
    rug(FinalContributionList[[3]][,i],ticksize = 0.03,
        lwd = 1,col=darkPal[3])
    rug(FinalContributionList[[kk]][,i],ticksize = 0.03,
        lwd = 1,col=darkPal[2])
    
    if(i==10){
      legendLab<-c("Emulation-Calibration","3 Parameter")
      usLab<-c( "Particle-based","11 Parameter")
      legend("bottomleft",legend=c(legendLab[kk], usLab[kk]),
             lty=c(1,1), col=c(darkPal[2],darkPal[3]),bty = "n", cex=2,
             lwd=c(2,2)
      )
      
      
    }
    
    
    tickPoints<-seq(-25,35,by=5)
    text(x=tickPoints, y=par("usr")[3]-abs(3*par("usr")[3]), 
         labels = tickPoints,
         srt = 0, xpd = TRUE,cex=1.3)
    axis(1, at=tickPoints, labels=NA,tick = TRUE)
    
    if(i %in% c(1,2,3,4)){
      abline(v=windows[,i],lty=2,col="black",lwd=2)  
      
    }
    
    
    
  }
  
}
dev.off()

