args = commandArgs(trailingOnly=TRUE)
print(args)

pdf(file=paste("LatinHyperCube_",args,".pdf",sep=""),height = 8.5,width = 11)
par(mfrow=c(3,4),mar=c(2,2,2,2))

for(h in c(1:1)){
  indexList<-h
  occInd<-c("LHS")
  fileList<-list.files(path =paste("../output_ParTest/",args,"/",sep=""),pattern="LHS")
  
  resultsObs<-matrix(NA,nrow=length(fileList),ncol=6)
  IceVol<-vector("numeric")
  groundLine<-vector("numeric")
  lengthVect<-vector("numeric")
  for(i in 1:length(fileList)){
    load(paste("../output_ParTest/",args,"/",fileList[i],sep=""))
    lengthVect[i]<-length(lpost.lhs)
    if (lengthVect[i]==1){
      resultsObs[i,]<-NA
      IceVol[i]<-NA
      groundLine[i]<-NA
    }else{
      resultsObs[i,]<-lpost.lhs[[2]][1:6,3]
      IceVol[i]<-lpost.lhs[[2]][4,1]/1e+15
      groundLine[i]<-lpost.lhs[[2]][4,2]/1e+12
    }
    
  }
  print(table(lengthVect)/length(lengthVect))
}

#############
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
parameters.lhs[,logPars[-5]]<-log(parameters.lhs[,logPars[-5]],base=10)
parameters.lhs[,logPars[5]]<-log(parameters.lhs[,logPars[5]],base=3)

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

#############

for(h in c(1:11)){
  indexList<-h
  goodInd<-which(lengthVect==2)
  goodMat<-parameters.lhs[goodInd,]
  badInd<-which(lengthVect==1)
  badMat<-parameters.lhs[badInd,]
  
  
  
  
  if(nrow(goodMat)<998){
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
    rug(badMat[indexList],ticksize = 0.1,lwd = 3,col="red")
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
#############################################################################
# Density of Parameters from LHS
par(mfrow=c(3,4),mar=c(2,2,2,2))
for(newi in 1:11){
  plot(density(parameters.lhs[,newi]),main=parNames[newi])
}
#############################################################################

par(mfrow=c(2,3))
sle=57.554
load("../output_ParTest/pollardResults.RData")
polResults<-c(sle-resultsPollard[[2]][1,3],
              sle-resultsPollard[[2]][2,3],
              resultsPollard[[2]][4,3]-resultsPollard[[2]][3,3],
              resultsPollard[[2]][4,1]/1e+15,
              resultsPollard[[2]][4,2]/1e+12,
              resultsPollard[[2]][4,3]-resultsPollard[[2]][6,3])

# Pliocene
plioRange<-sle-resultsObs[,1]
plot(density(plioRange,na.rm=TRUE),xlim=range(plioRange,0,30,na.rm=TRUE),main="Pliocene")
abline(v=c(5,30),col="red")
abline(v=polResults[1],col="blue")
# LIG
ligRange<-sle-resultsObs[,2]
plot(density(ligRange,na.rm=TRUE),xlim=range(ligRange,8,na.rm=TRUE),main="LIG")
abline(v=c(3,8),col="red")
abline(v=polResults[2],col="blue")
# LGMFuture
LGMFutRange<-resultsObs[,4]-resultsObs[,3]
plot(density(LGMFutRange,na.rm=TRUE),xlim=range(LGMFutRange,16,na.rm=TRUE),main="LGMFuture")
abline(v=c(-4,-20),col="red")
abline(v=polResults[3],col="blue")
#Modern Ice Volume
IceVolMillkm3<-IceVol #In terms of million km3 (1000^3)*1e+6=1e+15
polResults[4]<-polResults[4]
plot(density(IceVolMillkm3,na.rm=TRUE),xlim=range(IceVolMillkm3,28.5,25.5,na.rm=TRUE),main="Ice Volume")
abline(v=c(25.5,28.5),col="red")
abline(v=polResults[4],col="blue")

#Grounding Lines
groundLineMillkm2<-groundLine  #In terms of million km2 (1000^2)*1e+6=1e+12
polResults[5]<-polResults[5]
plot(density(groundLineMillkm2,na.rm=TRUE),xlim=range(groundLineMillkm2,10.8,13.8,na.rm=TRUE),main="Grounded Ice Area")
abline(v=c(10.8,13.8),col="red")
abline(v=polResults[5],col="blue")
#2100 SLR
SLR2100 <- resultsObs[,4]-resultsObs[,6]
plot(density(SLR2100,na.rm=TRUE),xlim=range(SLR2100,polResults[6],na.rm=TRUE),main="Contributon to SLR in 2100")
abline(v=polResults[6],col="blue")

dev.off()
save(resultsObs,IceVol, groundLine,SLR2100,polResults,file=paste("LHSDataSummary_",args,".RData",sep=""))


