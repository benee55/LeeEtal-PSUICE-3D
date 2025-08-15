# Figures for Klaus
# Figure 1 
rm(list=ls())
hpd <- function(samp,p=0.05){
  
  r <- length(samp)
  samp <- sort(samp)
  rang <- matrix(0,nrow=trunc(p*r),ncol=3)
  dimnames(rang) <- list(NULL,c("low","high","range"))
  for (i in 1:trunc(p*r)) {
    rang[i,1] <- samp[i]
    rang[i,2] <- samp[i+(1-p)*r]
    rang[i,3] <- rang[i,2]-rang[i,1]
  }
  hpd <- rang[order(rang[,3])[1],]
  return(hpd)
}

library(RColorBrewer)
burnin=50000

setwd("~/work/LeeEtal-PSUICE-3D/calibration/Emulation/ElevenPar/")
source("../../Official/run/mcmc_source.R")
load("projections_LHS_11.RData")
load("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/mhParameters_2.RData")
load("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/contribution_2.RData")

parMatList<-list()
parMatList[[1]]<-amcmc.out[[1]][-(1:burnin),]
colnames(parMat)<-parNames
parMatList[[3]]<-t(apply(parMat,1,transformLogBase,log=TRUE))
FinalContributionList<-list()
FinalContributionList[[1]]<-ProjMat #11-Emulation
FinalContributionList[[3]]<-FinalcontributionMat #Particle

load("../PollardThreePar/projections_LHS_Three_Factorial_Edwards.RData") # 3 parameter emulation
parMatList[[2]]<-amcmc.out[[1]][-(1:burnin),]
FinalContributionList[[2]]<-ProjMat
colnames(FinalcontributionMat)<-c("Pliocene","Last Interglacial Age","Last Glacial Maximum",
                                  "Modern Volume", "Modern Grounded Area","Year 2100",
                                  "Year 2200", "Year 2300", "Year 2400", "Year 2500")
labs<-c("Pliocene","Last \nInterglacial","Last Glacial \nMaximum",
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

colA<-t_col(rgb.val=c(55, 126, 184), percent=40) # Blue
colAFont<-t_col(rgb.val=c(55, 126, 184), percent=0) # Blue
colB<-t_col(rgb.val=c(228, 26, 28), percent=50) # Red
colBFont<-t_col(rgb.val=c(228, 26, 28), percent=0) # Red
colC<-t_col(rgb.val=c(77, 175, 74), percent=70) # Green
colC<-t_col(rgb.val=c(211,211,211), percent=70) # Green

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
  
  
  par(mfrow=c(5,1), mar=c(4,0,0,0))
  restrict=TRUE
  
  minMax<-rbind(range(FinalContributionList[[2]][,6],FinalContributionList[[3]][,6]),
            range(FinalContributionList[[2]][,8],FinalContributionList[[3]][,8]),
            range(FinalContributionList[[2]][,10],FinalContributionList[[3]][,10]))
  totLength<-c(abs(windows[2,1:3]-windows[1,1:3]),
               apply(minMax,1,diff))
  if(restrict){
    xlim<-cbind(c(windows[1,1]-0.25*totLength[1],windows[2,1]+0.15*totLength[1]),
                c(windows[1,2]-0.25*totLength[2],windows[2,2]+0.15*totLength[2]),
                c(windows[1,3]-0.25*totLength[3],windows[2,3]+0.15*totLength[3]),
                NA,
                NA,
                c(minMax[1,1]-0.25*totLength[4],minMax[1,2]+0.15*totLength[4]),
                NA,
                c(minMax[2,1]-0.25*totLength[5],minMax[2,2]+0.15*totLength[5]),
                NA,
                c(minMax[3,1]-0.25*totLength[6],minMax[3,2]+0.15*totLength[6]))
    
  }else{
    xlim<-rbind(rep(-27,10),rep(27,10))
  }
  
  
  
  for(kk in c(2)){# c(2,1) for 11-emulation comparison
    for(i in c(8,6,3,2,1)){ # 2500, 2300, 2100, LGM, LIG, Pliocene
      if( i %in% c(1,2,3)){
        d1<-density(FinalContributionList[[3]][,i], from=windows[1,i], to = windows[2,i]) # Particle
        d2<-density(FinalContributionList[[kk]][,i], from=windows[1,i], to = windows[2,i]) # 3 parameter emulation
      }else{
        d1<-density(FinalContributionList[[3]][,i]) # Particle
        d2<-density(FinalContributionList[[kk]][,i])     # 3 parameter emulation
      }
      
      # Plot particle-based PDF
      plot(d1, col=colB, ylim=range(0,d1$y,d2$y)*1.1, typ="n",  # Red for Particle-based
           lwd=3, main = "",axes=FALSE,xlim=xlim[,i], xlab="")
      
      # Multiplier 
      commonMult<-0.05
      
      # Arrows for Projections on 2100
      if(i==6){text(x=xlim[2,i]-commonMult*totLength[4],y=0.3,labels="Projections", cex=1.75); 
        arrows(xlim[2,i]-commonMult*totLength[4], 0.6, xlim[2,i]-commonMult*totLength[4], max(d2$y,d1$y))}
      # Arrows for Constraints on LGM
      if(i==3){
        abline(h=max(d2$y,d1$y)*1.1,lwd=3, lty=1)
        text(x=xlim[2,i]-commonMult*totLength[3],y=max(d2$y,d1$y)*0.9,labels="Constraints", cex=1.75); 
        arrows(xlim[2,i]-commonMult*totLength[3], max(d2$y)*0.8, xlim[2,i]-commonMult*totLength[3], 0)}
      
      # Polygons
      if(i %in% c(1,2,3)){
        polygon(c(windows[1,i],windows[1,i], windows[2,i], windows[2,i]), 
                c(0, rep(max(d1$y,d2$y),2), 0),col=colC,border=NA) # Green Background
        polygon(c(windows[1,i], d1$x, windows[2,i]), c(0, d1$y, 0),col=colB,border=NA) # particle
        polygon(c(windows[1,i], d2$x, windows[2,i]), c(0, d2$y, 0),col=colA,border=NA) # emulation
        
        tickPoints<-seq(windows[1,i],windows[2,i],length.out = 5)
        
      }else{
        # polygon(d1$x, d1$y,col=colB,border=NA)  # particle
        # polygon(d2$x, d2$y,col=colA,border=NA)  # emulation
        # Tail Area
        
        # Tail Area
        bulkParticle<-which(d1$x<=Inf)
        bulkEmul<-which(d2$x<=Inf)
        tailPointsParticle<-which(d1$x>=tail3[i])
        tailPointsEmul<-which(d2$x>=tail3[i])
        # Regular Polygon
        
        
        polygon(c(d1$x[bulkParticle[1]], d1$x[bulkParticle], d1$x[length(d1$x[bulkParticle])]), 
                c(0, d1$y[bulkParticle], 0),
                col=colB,border=NA) # particle
        polygon(c(d2$x[bulkEmul[1]], d2$x[bulkEmul], d2$x[length(d1$x[bulkEmul])]), 
                c(0, d2$y[bulkEmul], 0),
                col=colA,border=NA) # particle
        
        # Tail Start
        polygon(c(d1$x[tailPointsParticle[1]], d1$x[tailPointsParticle], 
                  d1$x[max(tailPointsParticle)]), 
                c(0,d1$y[tailPointsParticle], 0),lwd=3,
                col="white",border=colB,density=15) # particle
        polygon(c(d2$x[tailPointsEmul[1]], d2$x[tailPointsEmul], 
                  d2$x[max(tailPointsEmul)]), lwd=3,
                c(0,d2$y[tailPointsEmul], 0),
                col="white",border=colA,density=15,angle = 135)
        points(x=tail3[i],y=0,col=colAFont,pch=17,cex=0.5)
        newK<-(i-6)/2+1
        tickPoints<-seq(minMax[newK,1],minMax[newK,2],length.out = 5)
      }
      
      if(i %in% c(6,8)){
        # points(x=14,y=max(d2$y,d1$y)*1,col=colAFont,pch=17,cex=2)
        text(x=tickPoints[4],y=max(d2$y,d1$y)*0.9,labels=paste("Tail area risk increases\n  by a factor of ",round(100*tailSummary[i]),sep=""),
             cex=1.75, col=colBFont);
        #points(x=tailParticle[i],y=0,col=colBFont,pch=17,cex=2)
        # points(x=tail3[i],y=0,col="orange",pch=17,cex=2)
      }
      
      newtotLength<-c(totLength[1:3],NA,NA,totLength[4],NA,totLength[5],NA,totLength[6])
      legend(x=xlim[1,i]-0.14*newtotLength[i],y=max(d2$y,d1$y)*1.2,
             legend=labs[i],bty = "n", cex=2.75) 
      
      if(i==8){
        legendLab<-c("Emulation-Calibration","Subset of \n3 Parameters")
        usLab<-c( "Particle-based","All 11 Parameters")
        legend(x=xlim[1,i]-0.075*newtotLength[i],y=max(d2$y,d1$y)*0.9,legend=c(usLab[kk],legendLab[kk]),
               fill=c(colB,colA),bty = "n", cex=2, y.intersp = 1
               
        )
        
        
      }
      
      if(i==3){
        legend(x=xlim[1,i]-0.075*newtotLength[i],y=max(d2$y,d1$y)*0.55,
               legend="Observation \nWindow",
               fill=c(colC),bty = "n", cex=2,y.intersp = 0.4)
        
        
      }
      
      
      text(x=tickPoints+0.02, y=par("usr")[3]-abs(3.5*par("usr")[3]), 
           labels = round(tickPoints,digits=1),
           srt = 0, xpd = TRUE,cex=1.5)
      axis(1, at=tickPoints, labels=NA,tick = TRUE)
      text(x=mean(tickPoints),y=par("usr")[3]-abs(7*par("usr")[3]),srt = 0, xpd = TRUE,
           labels = "Antarctic Ice Sheet Contribution to Sea Level Rise (m)",cex=1.5)
      
      if(i %in% c(1,2,3,4)){
        abline(v=windows[,i],lty=2,col="black",lwd=2)  
        
      }
      
      
      
    }
    
  }
  dev.off()
}
