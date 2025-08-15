################################################################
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
fileList<-list.files(pattern="LHSDataSummary_")

resultsObsList<-list()

sle=57.554
for(i in 1:length(fileList)){
  print(i)
  
  if(i==1){
    for(j in 1:6){
      resultsObsList[[j]]<-matrix(NA,nrow = 1000,ncol=5)  
    }
    }
  load(fileList[i]) 
   
  resultsObsList[[1]][,i]<-sle-resultsObs[,1]
  resultsObsList[[2]][,i]<-sle-resultsObs[,2]
  resultsObsList[[3]][,i]<-resultsObs[,4]-resultsObs[,3]
  resultsObsList[[4]][,i]<-IceVol
  resultsObsList[[5]][,i]<-groundLine
  resultsObsList[[6]][,i]<-SLR2100
}

save(resultsObsList,file="combinedLHSTest.RData")

#############################################################################
# Pollard

load("../output_ParTest/pollardResults.RData")
polResults<-c(sle-resultsPollard[[2]][1,3],
              sle-resultsPollard[[2]][2,3],
              resultsPollard[[2]][4,3]-resultsPollard[[2]][3,3],
              resultsPollard[[2]][4,1]/1e+15,
              resultsPollard[[2]][4,2]/1e+12,
              resultsPollard[[2]][4,3]-resultsPollard[[2]][6,3])
######################################################################
# Set range limits for output
windows<-matrix(c(5,30,3,8,-20,-4,25.5,28.5,10.8,13.8,NA,NA),nrow=2,ncol=6,byrow = FALSE)
rangeList<-list()
rangeList[[1]]<-range(resultsObsList[[1]],windows[,1],polResults[1],na.rm = TRUE)
rangeList[[2]]<-range(resultsObsList[[2]],windows[,2],polResults[2],na.rm = TRUE)
rangeList[[3]]<-range(resultsObsList[[3]],windows[,3],polResults[3],na.rm = TRUE)
rangeList[[4]]<-range(resultsObsList[[4]],windows[,4],polResults[4],na.rm = TRUE)
rangeList[[5]]<-range(resultsObsList[[5]],windows[,5],polResults[5],na.rm = TRUE)
rangeList[[6]]<-range(resultsObsList[[6]],polResults[6],na.rm = TRUE)


######################################################################
mainNames<-c("Pliocene","LIG","LGMFuture","Ice Volume","Grounded Ice Area","SLR in 2100")
pdf("KeyOutputDensity.pdf",width = 11,height = 8.5)
# Density of Parameters from LHS
load("LHS_Sample.RData")
par(mfrow=c(3,4),mar=c(2,2,2,2))
for(newi in 1:11){
  plot(density(parameters.lhs[,newi]),main=paste("Prior:",parNames[newi]),
       cex.main=2)
}

par(mfrow=c(2,3))

  
  for(j in 1:6){
    d1<-density(resultsObsList[[j]][,1],na.rm=TRUE)$y
    d2<-density(resultsObsList[[j]][,2],na.rm=TRUE)$y
    d3<-density(resultsObsList[[j]][,3],na.rm=TRUE)$y
    d4<-density(resultsObsList[[j]][,4],na.rm=TRUE)$y
    d5<-density(resultsObsList[[j]][,5],na.rm=TRUE)$y
    for(i in 1:4){
        if(i==1){
      plot(density(resultsObsList[[j]][,i],na.rm=TRUE),
           xlim=rangeList[[j]],main=mainNames[j],col=i,cex.main=2,
           ylim=range(d1,d2,d3,d4))
      abline(v=windows[,j],col="gray",lwd=2,lty=2)
      abline(v=polResults[j],col="blue",lwd=2)
    }else{
      lines(density(resultsObsList[[j]][,i],na.rm=TRUE),col=i)
    }
    }
  # Pliocene
  if(j==1){
    legend("topleft",legend=c("Speed0-LIG0","Speed0-LIG1","Speed1-LIG0","Speed1-LIG1"),lty=rep(1,4),col=1:4,
           bg="transparent",cex = 1.2)
  }
}




dev.off()