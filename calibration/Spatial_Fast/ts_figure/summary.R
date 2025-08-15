rm(list=ls())

load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/ts_figure/tsResults.RData")
posInd<-which(sapply(resultsTS,length)==2)
# Build containers
timeList<-list();
sleList<-list()
RelsleList<-list()
baseSLEList<-list()
# Load data
for(i in 1:3){
  timeList[[i]]<-list();sleList[[i]]<-list()
  
  for(j in 1:length(posInd)){
    print(j)
    if(i==1){dat<-readLines(paste("/glade/scratch/bslee/ts_",posInd[j],"_plio/fort.22",sep="")); }  
    if(i==2){dat<-readLines(paste("/glade/scratch/bslee/ts_",posInd[j],"_lig/fort.22",sep="")); }  
    if(i==3){dat<-readLines(paste("/glade/scratch/bslee/ts_",posInd[j],"_lgm/fort.22",sep="")); }  
    foo<-ifelse(substr(dat, start=1, stop=2)=="  ",0,1)
    removeInd<-which(foo==1)
    keepInd<-which(foo==0)[-1]
    timeList[[i]][[j]]<-substr(dat[keepInd], start=4, stop=11)
    sleList[[i]][[j]]<-substr(dat[keepInd], start=213, stop=220)
  }
  
}

save(timeList,sleList,RelsleList,baseSLEList,
     file="~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/ts_figure/tsFull.RData")


load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/ts_figure/tsFull.RData")

foo1<-sapply(timeList[[1]],function(x)which(is.na(as.numeric(x))))
foo2<-sapply(timeList[[2]],function(x)which(is.na(as.numeric(x))))
foo3<-sapply(timeList[[3]],function(x)which(is.na(as.numeric(x))))
useInd<-which((sapply(foo1,length)==0)&(sapply(foo2,length)==0)&(sapply(foo3,length)==0))
      
for(i in 1:3){
  baseSLEList[[i]]<-list()
  RelsleList[[i]]<-list()
  for( j in useInd){
    print(j)
  if(i==3){
    # Base year for SLE --- We use modern SLE for the LGM and Future
        baseSLEList[[i]][[j]]<- as.numeric(sleList[[i]][[j]][which.min(abs(as.numeric(timeList[[i]][[j]])-0))])
  }else{
    # Base year for SLE --- We use POllard's SLE estimate
    baseSLEList[[i]][[j]]<-57.554
  }
  RelsleList[[i]][[j]]<-baseSLEList[[i]][[j]]-as.numeric(sleList[[i]][[j]])
  } 
}

save(timeList,sleList,RelsleList,baseSLEList,useInd,
     file="~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/ts_figure/tsFull.RData")


load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/ts_figure/tsFull.RData")
pdf("~/work/LeeEtal-PSUICE-3D/calibration/figures/Appendix_ModelRuns.pdf", height=8.5, width=11)
par(mfrow=c(2,2))
for(jk in c(1:4)){
  if (jk==4){
    hk=3;
    xrange<-range(2000,2500)
    yrange=range(unlist(RelsleList[[hk]]),na.rm = TRUE)
    mainLab<-"Projections \n (2000-2300)"
    xlabtext<-"Year"
  }else if (jk==3){
    hk=jk
    xrange<-range(-30000,-1100)
    yrange<-range(unlist(RelsleList[[hk]]),na.rm = TRUE)
    mainLab<-"Last Glacial Maximum \n (~20k years before 1950)"
    xlabtext<-"Years Before Present (yr)"
  }else if (jk==2){
    hk=jk
    xrange<-range(unlist(as.numeric(timeList[[hk]][[1]])),na.rm = TRUE)
    yrange<-range(unlist(RelsleList[[hk]]),na.rm = TRUE)
    mainLab<-"Last Interglacial Age \n (~120k years before 1950)"
    xlabtext<-"Years Before Present (yr)"
  }else if (jk==1){
    hk=jk
    xrange<-range(unlist(as.numeric(timeList[[hk]][[1]])),na.rm = TRUE)
    yrange<-range(unlist(RelsleList[[hk]]),na.rm = TRUE)
    mainLab<-"Pliocene Era \n (~2.6M-3.2M years before 1950)"
    xlabtext<-"Years after Initialization"
  }

  
if(jk==4){
  for(kk in useInd){
    if(kk==1){
      plot(x=as.numeric(timeList[[hk]][[kk]])+1950,y= RelsleList[[hk]][[kk]], ylab="Sea Level Equivalent (km^3)", xlab= xlabtext,
           main=mainLab, cex.lab=1.5, cex.main=1.5, cex.axis=1.5,
           typ="l",ylim=yrange, xlim=xrange,col="gray")
    }else{
      lines(x=as.numeric(timeList[[hk]][[kk]])+1950,y= RelsleList[[hk]][[kk]],col=kk,lwd=2)
    }
  }
}else{
  
  for(kk in useInd){
    if(kk==1){
      plot(x=as.numeric(timeList[[hk]][[kk]]),y= RelsleList[[hk]][[kk]], ylab="Sea Level Equivalent (km^3)", xlab= xlabtext,
           main=mainLab, cex.lab=1.5, cex.main=1.5, cex.axis=1.5,
           typ="l",ylim=yrange, xlim=xrange,col="gray")
    }else{
      lines(x=as.numeric(timeList[[hk]][[kk]]),y= RelsleList[[hk]][[kk]],col=kk,lwd=2)
    }
  }
}

}

dev.off()
# # Plots
# pdf("~/work/LeeEtal-PSUICE-3D/intercomparison/MainIntercomparisonPollard.pdf",
#     height=8.5, width=11)
# par(mfrow=c(2,2))
# mainLab<-c("SLE: Pliocene","SLE: LIG","SLE: LGM to Future")
# # years where we check model output against observational constraints
# refYear<-list()
# refYear[[1]]<-5000 # Pliocene
# refYear[[2]]<--120000 # LIG
# refYear[[3]]<-c(-21000,0) # LGM and Modern
# 
# 
# for(i in 1:3){
#   plot(x=timeList[[i]][[1]],y=RelsleList[[i]][[1]],typ="l",
#        ylim=range(RelsleList[[i]]), main=mainLab[i],
#        ylab="SLE (m)", xlab="Year",cex.main=2, cex.lab=1.5, cex.axis=1.5)
#   lines(x=timeList[[i]][[2]],y=RelsleList[[i]][[2]],col="blue")
#   abline(v=refYear[[i]],col="gray",lty=2)
#   legend("bottomright",legend=c("80km+8year","40km+1/2year"),lty=c(1,1),
#          col=c("black","blue"),bty = "n",cex=1.5)
# }
# 
# dev.off()
