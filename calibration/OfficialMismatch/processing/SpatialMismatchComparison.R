setwd("~/work/LeeEtal-PSUICE-3D/calibration/OfficialMismatch/output/")
source("../run/mcmc_source_Tr.R")
# Priors
load("rsParameters_1.RData")
priorPar<-parWeightMat
priorContribution<-FinalcontributionMat[,6:10]


load("binObs_final.RData")
spm<-function(z){
  # indIce<-which(resultsBin[[1]][[4]]==1)
  sum((z[[3]]-z[[4]])^2)/sum(z[[4]]==1)
  # sum((z[[3]]-z[[4]])^2)/length(z[[4]])
  # sum((z[[3]]-z[[4]])^2)
}
diff<-lapply(resultsBin,spm)
diff<-vector("numeric")
for(i in 1:length(resultsBin)){
diff[i]<-spm(resultsBin[[i]])  
}
plot(density((diff)),main="Spatial Mismatch Metric - <10% is good")
abline(v=0.1,col="red")

SPMind<-which(diff<quantile(diff,probs = 0.5))
SPMind<-which(diff<0.1)

spmresultsBin<-list()
spmresultsVect<-matrix(NA,nrow=length(SPMind),ncol=5)
for(j in 1:length(SPMind)){
  spmresultsBin[[j]]<-resultsBin[[SPMind[j]]]  
  spmresultsVect[j,]<-spmresultsBin[[j]][[2]][4,3]-spmresultsBin[[j]][[2]][6:10,3]
}
fullresultsBin<-list()
fullresultsVect<-matrix(NA,nrow=length(diff),ncol=5)
for(j in 1:length(diff)){
  fullresultsBin[[j]]<-resultsBin[[j]]  
  fullresultsVect[j,]<-fullresultsBin[[j]][[2]][4,3]-fullresultsBin[[j]][[2]][6:10,3]
}

par(mfrow=c(3,2),mar=c(2,2,2,2))
for(k in 1:5){
  d1<-density(fullresultsVect[,k])
  d2<-density(priorContribution[,k],na.rm = TRUE)
  d3<-density(spmresultsVect[,k])
  plot(d1,main=2000+k*100,col="black",xlim=range(d1$x,d2$x,d3$x),
       ylim=range(d1$y,d2$y,d3$y))
  lines(d2,col="red")
  lines(d3,col="blue")
}


#########################################
load("~/work/LeeEtal-PSUICE-3D/calibration/OfficialMismatch/output/mhParameters_6.RData")
load("~/work/LeeEtal-PSUICE-3D/calibration/OfficialMismatch/output/contribution_6.RData")

logParMat<-parMat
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
colnames(logParMat)<-parNames
logPars<-parNames[c(1,2,4,9,10,11)]
logParMat[,logPars[which(logPars!="ENHANCESHELF")]]<-log(logParMat[,logPars[which(logPars!="ENHANCESHELF")]],10)
logParMat[,logPars[which(logPars=="ENHANCESHELF")]]<- log((logParMat[,logPars[which(logPars=="ENHANCESHELF")]]/0.3),10)


spmparMat<-logParMat[SPMind,]
par(mfrow=c(3,4),mar=c(2,2,2,2))
for(k in 1:ncol(logParMat)){
  x<-seq(boundMat[1,k]-0.1*(boundMat[3,k]-boundMat[1,k]),
         boundMat[3,k]+0.1*(boundMat[3,k]-boundMat[1,k]),length.out = 1000)
  y<-dunif(x=x,min = boundMat[1,k],max = boundMat[3,k])
  d1<-density(spmparMat[,k])
  d2<-density(logParMat[,k])
  plot(x=x,y=y,xlim=range(d1$x,d2$x,x),
       ylim=range(d1$y,d2$y,y),col="red",main=parNames[k],typ="l",lwd=2)
  
  lines(density(spmparMat[,k]),col="blue",main=parNames[k])
  lines(density(logParMat[,k]),col="black")
}


# Priors


# Add weights
maxVal<-0.2
sdOptim<-optimize(f=function(x){abs(qtnorm(p=0.95,mean=0,sd=x,lower = 0)-maxVal)},interval = c(0,10))


weight<-dtnorm(x=diff,mean=0,sd=sdOptim$minimum,lower=0)
msWeight<-weight/sum(weight)
indMS<-sample(1:length(msWeight),prob = msWeight,replace=TRUE)


spmparMat<-logParMat[indMS,]
par(mfrow=c(3,4),mar=c(2,2,2,2))
for(k in 1:ncol(logParMat)){
  x<-seq(boundMat[1,k]-0.1*(boundMat[3,k]-boundMat[1,k]),
         boundMat[3,k]+0.1*(boundMat[3,k]-boundMat[1,k]),length.out = 1000)
  y<-dunif(x=x,min = boundMat[1,k],max = boundMat[3,k])
  d1<-density(spmparMat[,k])
  d2<-density(logParMat[,k])
  plot(x=x,y=y,xlim=range(d1$x,d2$x,x),
       ylim=range(d1$y,d2$y,y),col="red",main=parNames[k],typ="l",lwd=2)
  
  lines(density(spmparMat[,k]),col="blue",main=parNames[k])
  lines(density(logParMat[,k]),col="black")
}



spmresultsBin<-list()
spmresultsVect<-matrix(NA,nrow=length(indMS),ncol=5)
for(j in 1:length(indMS)){
  spmresultsBin[[j]]<-resultsBin[[indMS[j]]]  
  spmresultsVect[j,]<-spmresultsBin[[j]][[2]][4,3]-spmresultsBin[[j]][[2]][6:10,3]
}
fullresultsBin<-list()
fullresultsVect<-matrix(NA,nrow=length(diff),ncol=5)
for(j in 1:length(diff)){
  fullresultsBin[[j]]<-resultsBin[[j]]  
  fullresultsVect[j,]<-fullresultsBin[[j]][[2]][4,3]-fullresultsBin[[j]][[2]][6:10,3]
}

par(mfrow=c(3,2),mar=c(2,2,2,2))
for(k in 1:5){
  d1<-density(fullresultsVect[,k])
  d2<-density(priorContribution[,k],na.rm = TRUE)
  d3<-density(spmresultsVect[,k])
  plot(d1,main=2000+k*100,col="black",xlim=range(d1$x,d2$x,d3$x),
       ylim=range(d1$y,d2$y,d3$y))
  lines(d2,col="red")
  lines(d3,col="blue")
}

