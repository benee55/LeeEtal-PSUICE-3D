rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_Wide/pollardSpatial/")
load("spatialGridResults.RData")

rangeCALVLIQ<-log(unique(parameters.lhs[,6]),10)
rangeCLIFFVMAX<-log(unique(parameters.lhs[,7])/6,10)
revrangeCLIFFVMAX<-rev(rangeCLIFFVMAX)

varVect<-cbind(log(parameters.lhs[,6],10),
               log(parameters.lhs[,7]/6,10))
# Refer to pollard's email and the spatial map
# Remove 
discardVect<-c(63, 72, 85 )
rmInd<-c(which(varVect[,2]>=rangeCLIFFVMAX[8]),
          which(varVect[,2]==rangeCLIFFVMAX[7]&varVect[,1]%in%rangeCALVLIQ[7:10]),
          which(varVect[,2]==rangeCLIFFVMAX[6]&varVect[,1]%in%rangeCALVLIQ[8:10]))
rmInd<-rmInd[!(rmInd%in%discardVect)]

keepInd<-(1:nrow(parameters.lhs))[-rmInd]
keepInd<-keepInd[!(keepInd%in%discardVect)]

foo<-t(sapply(resultsLHS,function(x){x[[3]]}))
mapList<-list()
mapList[[1]]<-foo[keepInd,]
mapList[[2]]<-foo[rmInd,]

similarVect<-list()
similarVect[[1]]<-which(apply(mapList[[1]],2,function(x){all(x[1]==x)})==TRUE)
similarVect[[2]]<-which(apply(mapList[[2]],2,function(x){all(x[1]==x)})==TRUE)

par(mfrow=c(1,2),mar=c(2,2,2,2))
for(i in 1:2){
  zeroVect<-rep(0,length(mapList[[1]][1,]))
  zeroVect[similarVect[[i]]]<-1
  testMat<-matrix(zeroVect,nrow=nrow(resultsLHS[[1]][[3]]),ncol=nrow(resultsLHS[[1]][[3]]))
  image(testMat)
}




# Find which points are in the good runs but not in bad runs
similarMat<-similarVect[[2]][(similarVect[[2]]%in%similarVect[[1]])]
comparMat<-rbind(mapList[[1]][1,similarMat],mapList[[2]][1,similarMat])

diffLocation<-similarMat[which((comparMat[1,]!=comparMat[2,])==TRUE)]
diffLocation
zeroVect<-rep(0,length(mapList[[1]][1,]))
zeroVect[diffLocation]<-1
testMat<-matrix(zeroVect,nrow=nrow(resultsLHS[[1]][[3]]),
                ncol=nrow(resultsLHS[[1]][[3]]))
par(mfrow=c(1,1))
image(testMat)

############################################################

pdf(file="~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_Wide/pollardSpatial/comparison.pdf")
par(mfrow=c(11,11),mar=c(0,0,0,0))
revInd<-c(91:100,81:90,71:80,61:70,51:60,41:50,31:40,21:30,11:20,1:10)
XMat<-expand.grid(seq(0,1,length.out = 70),
                  seq(0,1,length.out = 70))

for(k in 1:10){
  plot.new();legend("center",legend=round(revrangeCLIFFVMAX[k],digits=2))
  for(i in ((k-1)*10+1):(k*10)){
    image(resultsLHS[[revInd[i]]][[3]],xaxt= "n", yaxt= "n")  
    points(x=XMat[diffLocation,1],
           y=XMat[diffLocation,2],col="blue",pch=15,cex=0.1,
           lwd=0.2)
  }
}


plot(x=-10:10,y=-10:10,typ="l",xlim=c(-1,1),ylim=c(-1,1))
text(x=.5,y=-.5,labels = "CALVLIQ")
text(x=-.35,y=.5,labels = "CLIFFVMAX")
for(j in 1:10){
  plot.new();legend("center",legend=round(rangeCALVLIQ[j],digits=2))
}


dev.off()


############################################################
load("mhParameters2Full.RData")
mapMat<-matrix(NA,nrow=length(resultsLHS),ncol=length(resultsLHS[[1]][[3]]))
for(i in 1:length(resultsLHS)){
  if(length(resultsLHS[[i]])!=3){
    mapMat[i,]<-NA
  }else{
    mapMat[i,]<-resultsLHS[[i]][[3]]
  }
}

keepIndex<-which(apply(mapMat[,diffLocation],1,function(x){all(x==1)}))

load("../output/contribution_2.RData")
pollardMat<-FinalcontributionMat[keepIndex,]
par(mfrow=c(4,3),mar=c(2,2,2,2))
for(k in 1:10){
  d1<-density(FinalcontributionMat[,k])
  d2<-density(pollardMat[,k])
  plot(d1,ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x))
  lines(d2,col="red")
}


#Pliocene COmparison
keepIndex<-which(pollardMat[,1]<10)
foo<-pollardMat[keepIndex,]
rmIndex<-which(pollardMat[,1]>=10)
bar<-pollardMat[rmIndex,]
par(mfrow=c(3,4),mar=c(2,2,2,2))
for(k in 1:10){
  d1<-density(FinalcontributionMat[,k])
  d2<-density(foo[,k])
  d3<-density(bar[,k])
  plot(d1,ylim=range(d1$y,d2$y,d3$y),xlim=range(d1$x,d2$x,d3$x))
  lines(d2,col="red")
  lines(d3,col="blue")
}

