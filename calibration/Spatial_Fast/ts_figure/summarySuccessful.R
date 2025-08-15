
rm(list=ls())
load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/ts_figure/tsResults.RData")

posInd<-which(sapply(resultsTS,length)==2)
load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/ts_figure/tsFull.RData")

source("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast_NoPlio/run/mcmc_source_Tr.R")
logLlhd<-function(results){
  sle<-57.554
  if(any(results[[1]][2:3]==-1)){
    llhd<--Inf
  }else{
   
      
      output<-c(sle-results[[2]]["plio", "sle"],
                sle-results[[2]]["lig",  "sle"],
                
                results[[2]]["mod", "sle"]
                - results[[2]]["lgm", "sle"],
                
                results[[2]]["mod", "total"]/1e+15,
                results[[2]]["mod", "grounded"]/1e+12)
      
      # Model Output
      llhd<-sum(
        # dtnorm(output[1],mean=windows[1,1]+abs(windows[2,1]-windows[1,1])/2, Remove Pliocene
        #         sd=30,lower=windows[1,1],upper=windows[2,1],log=TRUE),
        dtnorm(output[2],mean=windows[1,2]+abs(windows[2,2]-windows[1,2])/2,
               sd=10,lower=windows[1,2],upper=windows[2,2],log=TRUE),
        dtnorm(output[3],mean=windows[1,3]+abs(windows[2,3]-windows[1,3])/2,
               sd=20,lower=windows[1,3],upper=windows[2,3],log=TRUE),
        dtnorm(output[4],mean=windows[1,4]+abs(windows[2,4]-windows[1,4])/2,
               sd=abs((windows[2,4]-windows[1,4])/4),
               lower=windows[1,4],upper=windows[2,4],log=TRUE), # assume window contains 95%% so STD is window/4
        dtnorm(output[5],mean=windows[1,5]+abs(windows[2,5]-windows[1,5])/2,
               sd=abs((windows[2,5]-windows[1,5])/4),
               lower=windows[1,5],upper=windows[2,5],log=TRUE))

  }
  return(llhd)
}

llhdVector<-vector("numeric")
newInd<-posInd[useInd]
for(k in 1:length(newInd)){
  llhdVector[k]<-logLlhd(resultsTS[[newInd[k]]])
}
#llhdVector dim 1456
# TimeVect1736
plotuseInd<-useInd[(which(llhdVector>-Inf))]
outUseInd<-useInd[(which(llhdVector==-Inf))]
# plotuseInd<-plotuseInd[1:10]
# outUseInd<-outUseInd[1:10]
##################################
# pdf("~/work/LeeEtal-PSUICE-3D/calibration/figures/Appendix_ModelRuns_Successful.pdf", height=8.5, width=13)
png("~/work/LeeEtal-PSUICE-3D/calibration/figures/Appendix_ModelRuns_Successful.png", height=8.5, width=13,units="in",res=1000)
par(mfrow=c(2,2))
for(jk in c(1:4)){
  if (jk==4){
    hk=3;
    xrange<-range(2000,2500)
    yrange=range(unlist(RelsleList[[hk]]),na.rm = TRUE)
    # yrange=c(40,65)
    mainLab<-"Projections \n (Present-2500)"
    xlabtext<-"Year"
  }else if (jk==3){
    hk=jk
    xrange<-range(-30000,-1100)
    yrange<-range(unlist(RelsleList[[hk]]),na.rm = TRUE)
    # yrange=c(50,80)
    mainLab<-"Last Glacial Maximum \n (~20k years before present)"
    xlabtext<-"Years Before Present"
  }else if (jk==2){
    hk=jk
    xrange<-range(unlist(as.numeric(timeList[[hk]][[1]])),na.rm = TRUE)
    yrange<-range(unlist(RelsleList[[hk]]),na.rm = TRUE)
    # yrange=c(45,60)
    mainLab<-"Last Interglacial Age \n (~120k years before present)"
    xlabtext<-"Years Before Present"
  }else if (jk==1){
    hk=jk
    xrange<-range(unlist(as.numeric(timeList[[hk]][[1]])),na.rm = TRUE)
    yrange<-range(unlist(RelsleList[[hk]]),na.rm = TRUE)
    # yrange=c(45,60)
    mainLab<-"Pliocene Era \n (~2.6M-3.2M years before present)"
    xlabtext<-"Years after Initialization"
  }
  
  
  if(jk==4){
    #Last Plot
    for(kk in outUseInd){
      if(kk==min(outUseInd)){
        plot(x=as.numeric(timeList[[hk]][[kk]])+1950,y= RelsleList[[hk]][[kk]], ylab="Sea Level Equivalent (m)", xlab= xlabtext,
             main=mainLab, cex.lab=1.5, cex.main=1.5, cex.axis=1.5,
             typ="l",ylim=yrange, xlim=xrange,col="gray")
      }else{
        lines(x=as.numeric(timeList[[hk]][[kk]])+1950,y= RelsleList[[hk]][[kk]],col="gray",lwd=2)  
      }
      
      for(kk in plotuseInd){
          lines(x=as.numeric(timeList[[hk]][[kk]])+1950,y= RelsleList[[hk]][[kk]],col=kk,lwd=2)
        }
        
      }
    
  }else{
    
    for(kk in outUseInd){
      if(kk==min(outUseInd)){
        plot(x=as.numeric(timeList[[hk]][[kk]]),y= RelsleList[[hk]][[kk]], ylab="Sea Level Equivalent (m)", xlab= xlabtext,
             main=mainLab, cex.lab=1.5, cex.main=1.5, cex.axis=1.5,
             typ="l",ylim=yrange, xlim=xrange,col="gray", xaxt='n')
        axis(side=1, at=axTicks(1), cex.axis=1.5, labels=formatC(axTicks(1),  big.mark=','))
        
      }else{
          lines(x=as.numeric(timeList[[hk]][[kk]]),y= RelsleList[[hk]][[kk]],col="gray",lwd=2)
        }
      
      for(kk in plotuseInd){
        lines(x=as.numeric(timeList[[hk]][[kk]]),y= RelsleList[[hk]][[kk]],col=kk,lwd=2)  
      }
      
      
    }
  }
  
}
dev.off()
