rm(list=ls())
setwd("~/Box Sync/LeeEtal-PSUICE-3D/calibration/MPITest/output_ParTest/")
parNames<-c( "OCFACMULT",
             "OCFACMULTASE",
             "CALVNICK",
             "CRHSHELF",
             "TAUASTH",
             "CALVLIQ",
             "CLIFFVMAX",
             "FACEMELTRATE",
             "ENHANCESHEET",
             "ENHANCESHELF",
             "crhfac")
mainNames<-c("Pliocene","LIG","LGMFuture","Ice Volume","Grounded Ice Area","SLR in 2100","SLR in 2200","SLR in 2300","SLR in 2400","SLR in 2500")
windows<-matrix(c(5,30,3,8,-20,-4,25.5,28.5,10.8,13.8),nrow=2,ncol=5,byrow = FALSE)

pdf(file="SpeedLimitComparison.pdf",height = 8.5, width=11)
for(kk in 1:11){
  load(paste("~/Box Sync/LeeEtal-PSUICE-3D/calibration/MPITest/output_ParTest/ModelOutput_Par",kk,".RData",sep=""))
  if(kk%in%c(1,2,4,9,11)){
    x=log(parList,10)
  }else if(kk==10){
    x=log(parList,3)
  }else{
    x=parList
  }
  
  
  par(mfrow=c(3,4),mar=c(2, 2, 3, 2) + 0.1)
  
  for(i in 0:length(resultsObsList)){
    
    if(i==0){
      plot(x=x,y=resultsObsList[[i+1]][,1],typ="n",main=paste(parNames[kk],"Legend",sep="\n "),ylim=range(resultsObsList[[i+1]],na.rm=TRUE))
      legend("topleft",legend=c("Speed Limit = 5km/yr","Speed Limit = 10km/yr","Speed Limit = None"),col=c("black","blue","red"),pch=c(16,16,16),
             cex=1.5)
    }else{
      # if(i%in%c(1:5)){
      #   plot(x=x,y=resultsObsList[[i]][,1],pch=16,col="black",main=paste(parNames[kk],mainNames[i],sep="\n "),
      #        ylim=range(resultsObsList[[i]],windows[,i],na.rm=TRUE))
      #   abline(h=windows[,i],col="darkgreen",lty=2,lwd=2)
      # }else{
        plot(x=x,y=resultsObsList[[i]][,1],pch=16,col="black",main=paste(parNames[kk],mainNames[i],sep="\n "),ylim=range(resultsObsList[[i]],na.rm=TRUE))  
        # }
      
     
      points(x=x,y=resultsObsList[[i]][,2],pch=16,col="blue")
      points(x=x,y=resultsObsList[[i]][,3],pch=16,col="red")  
      
    }
    
    
    
    
  }
  
  
}


dev.off()