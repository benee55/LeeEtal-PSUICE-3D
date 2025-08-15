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
labs<-c("Pliocene","Last Interglacial","Last Glacial \n Maximum",
        "Modern \n Volume", "Modern Grounded \n Area","Year 2100",
        "Year 2200", "Year 2300", "Year 2400", "Year 2500", "Modern ")

darkPal<-brewer.pal(n = 3, name = "Dark2")
lower.window<-c(5,3.5,-15,24.4,10.8)
upper.window<-c(25,7.5,-5,29.4,13.8)# Pollard said set upper Pliocene bound to be 25m
windows<-matrix(c(lower.window,upper.window),nrow=2,ncol=5,byrow = TRUE)


t_col <- function(rgb.val, percent = 50, name = NULL) {
  ## Make new color using input color as base and alpha set by transparency
  t.col <- rgb(rgb.val[1], rgb.val[2], rgb.val[3],
               max = 255,
               alpha = (100-percent)*255/100,
               names = name)
  ## Save the color
  invisible(t.col)
}

colA<-t_col(rgb.val=c(55, 126, 184), percent=40)
colAFont<-t_col(rgb.val=c(55, 126, 184), percent=0)
colB<-t_col(rgb.val=c(228, 26, 28), percent=50)
colBFont<-t_col(rgb.val=c(228, 26, 28), percent=0)
colC<-t_col(rgb.val=c(77, 175, 74), percent=70)

# Tail Area Risk
tail11<-apply(FinalContributionList[[1]],2,quantile,probs=0.99)[1:10]
tail3<-apply(FinalContributionList[[2]],2,quantile,probs=0.99)[1:10]
tailParticle<-apply(FinalContributionList[[3]],2,quantile,probs=0.99)[1:10]

foo<-tail3[c(6,8,10)]
tailSummary<-c(rep(NA,5),
               sum(FinalContributionList[[3]][,6]>foo[1])/length(FinalContributionList[[3]][,6]),
               NA,
               sum(FinalContributionList[[3]][,8]>foo[2])/length(FinalContributionList[[3]][,8]),
               NA,
               sum(FinalContributionList[[3]][,10]>foo[3])/length(FinalContributionList[[3]][,10]))


for(hk in 1:2){
  if(hk==1){
    pdf(file="~/work/LeeEtal-PSUICE-3D/calibration/figures/KlausNature/Figure1_Restrict.pdf",
        height=11,width=8.5)    
  }else{
    jpeg(file="~/work/LeeEtal-PSUICE-3D/calibration/figures/KlausNature/Figure1_Restrict.jpeg",
         height=11,width=8.5, units = "in", res=300)    
  }
  
  
  par(mfrow=c(6,1), mar=c(4,0,0,0))
  restrict=FALSE
  if(restrict){
    xlim<-cbind(windows,
                range(c(FinalContributionList[[2]][,6],FinalContributionList[[3]][,6])),
                range(c(FinalContributionList[[2]][,7],FinalContributionList[[3]][,7])),
                range(c(FinalContributionList[[2]][,8],FinalContributionList[[3]][,8])),
                range(c(FinalContributionList[[2]][,9],FinalContributionList[[3]][,9])),
                range(c(FinalContributionList[[2]][,10],FinalContributionList[[3]][,10]))
    )
    
  }else{
    xlim<-rbind(rep(-27,10),rep(27,10))
  }
  
  
  
  for(kk in c(2)){# c(2,1) for 11-emulation comparison
    for(i in c(10,8,6,3,2,1)){
      if( i %in% c(1,2,3,4)){
        d1<-density(FinalContributionList[[3]][,i], from=windows[1,i], to = windows[2,i])
        d2<-density(FinalContributionList[[kk]][,i], from=windows[1,i], to = windows[2,i])
      }else{
        d1<-density(FinalContributionList[[3]][,i])
        d2<-density(FinalContributionList[[kk]][,i])    
      }
      
      
      plot(d1, col=colA, ylim=range(0,d1$y,d2$y)*1.1, typ="n",
           lwd=3, main = "",axes=FALSE,xlim=xlim[,i], xlab="")
      legend("topleft",legend=labs[i],bty = "n", cex=2.75,adj=0.1)  
      
      if(i==6){text(x=25,y=0.3,labels="Projections", cex=1.75); 
        arrows(25, 0.6, 25, max(d2$y,d1$y))}
      
      if(i==3){
        abline(h=max(d2$y,d1$y)*1.1,lwd=3, lty=1)
        text(x=25,y=max(d2$y,d1$y)*0.9,labels="Constraints", cex=1.75); 
        arrows(25, max(d2$y)*0.8, 25, 0)}
      
      # Polygons
      if(i %in% c(1,2,3,4)){
        polygon(c(windows[1,i],windows[1,i], windows[2,i], windows[2,i]), 
                c(0, rep(max(d1$y,d2$y),2), 0),col=colC,border=NA)
        polygon(c(windows[1,i], d2$x, windows[2,i]), c(0, d2$y, 0),col=colB,border=NA)
        polygon(c(windows[1,i], d1$x, windows[2,i]), c(0, d1$y, 0),col=colA,border=NA)
      }else{
        polygon(d2$x, d2$y,col=colB,border=NA)
        polygon(d1$x, d1$y,col=colA,border=NA)
      }
      
      if(i %in% c(6,8,10)){
        points(x=12,y=max(d2$y,d1$y)*1.03,col=colAFont,pch=17,cex=2)
        text(x=17,y=max(d2$y,d1$y)*0.95,labels=paste("Tail area risk \n rises by ",round(100*tailSummary[i]),"%",sep=""), 
             cex=1.75, col=colAFont); 
        points(x=tailParticle[i],y=0,col=colAFont,pch=17,cex=2)
        points(x=tail3[i],y=0,col=colBFont,pch=17,cex=2)
      }
      
      if(i==10){
        legendLab<-c("Emulation-Calibration","Subset of 3 Parameters")
        usLab<-c( "Particle-based","All 11 Parameter")
        legend(x=-27.5, y= 0.12 ,legend=c(usLab[kk],legendLab[kk]),
               lty=c(1,1), col=c(colA,colB),bty = "n", cex=2,
               lwd=c(3,3)
        )
        
        
      }
      
      
      tickPoints<-seq(-25,35,by=5)
      text(x=tickPoints+0.02, y=par("usr")[3]-abs(3.5*par("usr")[3]), 
           labels = tickPoints,
           srt = 0, xpd = TRUE,cex=1.5)
      axis(1, at=tickPoints, labels=NA,tick = TRUE)
      text(x=0,y=par("usr")[3]-abs(6.5*par("usr")[3]),srt = 0, xpd = TRUE,
           labels = "Antarctic Ice Sheet Contribution to Sea Level Rise (m)",cex=1.5)
      
      if(i %in% c(1,2,3,4)){
        abline(v=windows[,i],lty=2,col="black",lwd=2)  
        
      }
      
      
      
    }
    
  }
  dev.off()
}
