for (parNum in 1:11){
  
  parNames<-c( "OCFACMULT",
               "OCFACMULTASE",
               "CALVNICK",
               "CRHSHELF",
               "AUASTH",
               "ALVLIQ",
               "CLIFFVMAX",
               "FACEMELTRATE",
               "ENHANCESHEET",
               "ENHANCESHELF",
               "crhfac")
  
  pdf(file=paste("OAT_par",parNames[parNum],".pdf",sep=""),height = 8.5,width = 11)
  par(mfrow=c(3,4),mar=c(2,2,2,2))
  
  for(h in c(1:1)){
    indexList<-h
    occInd<-paste("Results_par",parNum,"_",sep="")
    fileList<-list.files(path = "../output_ParTest/",pattern=occInd)
    
    resultsObs<-matrix(NA,nrow=length(fileList),ncol=6)
    IceVol<-vector("numeric")
    groundLine<-vector("numeric")
    lengthVect<-vector("numeric")
    for(i in 1:length(fileList)){
      load(paste("../output_ParTest/",fileList[i],sep=""))
      lengthVect[i]<-length(lpost.lhs)
      if (lengthVect[i]==1){
        resultsObs[i,]<-NA
        IceVol[i]<-NA
        groundLine[i]<-NA
      }else{
        resultsObs[i,]<-lpost.lhs[[2]][1:6,3]
        IceVol[i]<-lpost.lhs[[2]][4,1]
        groundLine[i]<-lpost.lhs[[2]][4,2]
      }
      
    }
    print(table(lengthVect)/length(lengthVect))
  }
  
  
  par(mfrow=c(2,3))
  sle=57.554
  load("../output_ParTest/pollardResults.RData")
  polResults<-c(-(resultsPollard[[2]][1,3]-sle),
                -(resultsPollard[[2]][2,3]-sle),
                -(resultsPollard[[2]][4,3]-resultsPollard[[2]][3,3]),
                resultsPollard[[2]][4,1],
                resultsPollard[[2]][4,2],
                -(resultsPollard[[2]][6,3]-resultsPollard[[2]][4,3]))
  
  # Pliocene
  plioRange<--(resultsObs[,1]-sle)
  plot(density(plioRange,na.rm=TRUE),xlim=range(plioRange,5,30,na.rm=TRUE),main="Pliocene")
  abline(v=c(5,30),col="red")
  abline(v=polResults[1],col="blue")
  # LIG
  ligRange<--(resultsObs[,2]-sle)
  plot(density(ligRange,na.rm=TRUE),xlim=range(ligRange,3,8,na.rm=TRUE),main="LIG")
  abline(v=c(3,8),col="red")
  abline(v=polResults[2],col="blue")
  # LGMFuture
  LGMFutRange<--(resultsObs[,4]-resultsObs[,3])
  plot(density(LGMFutRange,na.rm=TRUE),xlim=range(LGMFutRange,7,16,na.rm=TRUE),main="LGMFuture")
  abline(v=c(4,20),col="red")
  abline(v=polResults[3],col="blue")
  #Modern Ice Volume
  IceVolMillkm3<-IceVol/1e+15 #In terms of million km3 (1000^3)*1e+6=1e+15
  polResults[4]<-polResults[4]/1e+15
  plot(density(IceVolMillkm3,na.rm=TRUE),xlim=range(IceVolMillkm3,25.5,28.5,na.rm=TRUE),main="Ice Volume")
  abline(v=c(25.5,28.5),col="red")
  abline(v=polResults[4],col="blue")
  
  #Grounding Lines
  groundLineMillkm2<-groundLine/1e+12  #In terms of million km2 (1000^2)*1e+6=1e+12
  polResults[5]<-polResults[5]/1e+12
  plot(density(groundLineMillkm2,na.rm=TRUE),xlim=range(groundLineMillkm2,10.8,13.8,na.rm=TRUE),main="Grounded Ice Area")
  abline(v=c(10.8,13.8),col="red")
  abline(v=polResults[5],col="blue")
  #2100 SLR
  SLR2100 <- -(resultsObs[,6]-resultsObs[,4])
  plot(density(SLR2100,na.rm=TRUE),xlim=range(SLR2100,polResults[6],na.rm=TRUE),main="Contributon to SLR in 2100")
  abline(v=polResults[6],col="blue")
  
  dev.off()
  save(resultsObs,IceVol, groundLine,SLR2100,polResults,file=paste("OATSummary_par",parNum,".RData",sep=""))
  
  
}

#############

print("summary file")
pdf(file="OAT_summary.pdf",height = 8.5,width = 11)
par(mfrow=c(2,3))
for(h in c(1:11)){
  occInd<-paste("Results_par",h,"_",sep="")
  fileList<-list.files(path = "../output_ParTest/",pattern=occInd)
  lengthVect<-vector("numeric")
  for(i in 1:length(fileList)){
    load(paste("../output_ParTest/",fileList[i],sep=""))
    lengthVect[i]<-length(lpost.lhs)
  }
  print(lengthVect)
  
  logparameters.OAT<-parameters.OAT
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
  logPars<-parNames[c(1,2,4,9,10,11)]  
  parameters.OAT[,logPars[-5]]<-log(parameters.OAT[,logPars[-5]],base=10)
  parameters.OAT[,logPars[5]]<-log(parameters.OAT[,logPars[5]],base=3)
  
  indexList<-h
  goodInd<-which(lengthVect==2)
  goodMat<-parameters.OAT[goodInd,]
  badInd<-which(lengthVect==1)
  badMat<-parameters.OAT[badInd,]
  
  
  boundMat<-matrix(c(#OCFACMULT
    -0.5, 0, 0.5, 
    #OCFACMULTASE
    0, 0.5, 1, 
    #CALVNICK
    0, 1, 2, 
    #CRHSHELF
    -7, -5.5, -4,
    #TAUASTH
    1000, 3000, 5000,
    #CALVLIQ
    0, 100, 200,
    #CLIFFVMAX
    0, 6000, 12000,
    #FACEMELTRATE
    0, 10, 20,
    #ENHANCESHEET
    -1, 0, 1,
    #ENHANCESHELF
    -1,0,1,
    #crhfac
    -2, 0, 2),
    nrow=3,ncol=length(parNames),byrow = FALSE)
  
  if(nrow(goodMat)<(length(lengthVect)-2)){
    dRange<-range(density(goodMat[,indexList])$y,density(badMat[,indexList])$y)
    plot(density(goodMat[,indexList]),
         xlim=range(goodMat[,indexList],badMat[,indexList],boundMat[,indexList]),
         ylim=dRange,lwd=2,main=parNames[indexList])
    lines(density(badMat[,indexList]),col="red",lwd=2)
    rug(badMat[,indexList],ticksize = 0.1,lwd = 3,col="red")
  }else{
    dRange<-range(density(goodMat[,indexList])$y)
    plot(density(goodMat[,indexList]),
         xlim=range(goodMat[,indexList],boundMat[,indexList]),
         ylim=dRange,lwd=2,main=parNames[indexList])
  }
  
  abline(v=boundMat[c(1,3),indexList],col="blue",lwd=2,lty=2)
  rug(goodMat[,indexList],ticksize = 0.05,lwd = 2,col="black")
  
  if(h==1){
    legend("topright",legend=c("Success","Fail"),lty=c(1,1),
           lwd=c(2,2),col=c("black","red"),
           text.width =0.5,seg.len = 0.5,cex = 1)
  }
  
  
  table(lengthVect)/length(lengthVect)
  
}
dev.off()

#############################################################################

