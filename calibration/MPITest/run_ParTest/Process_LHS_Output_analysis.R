load("combinedLHSTest.RData")
library(msm)
# Parameter Names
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

boundMat<-TrueBoundMat<-matrix(c(
  #OCFACMULT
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

rownames(TrueBoundMat)<-rownames(boundMat)<-c("lower","expert","upper")  
colnames(TrueBoundMat)<-colnames(boundMat)<-parNames

TrueBoundMat[,logPars[which(logPars!="ENHANCESHELF")]]<-(1*10)^(boundMat[,logPars[which(logPars!="ENHANCESHELF")]])
TrueBoundMat[,logPars[which(logPars=="ENHANCESHELF")]]<- (0.3*10)^(boundMat[,logPars[which(logPars=="ENHANCESHELF")]])




baseVect<-rep(NA,11)
logVect<-c(1,2,4,9,10,11)
baseVect[logVect]<-c(10,10,10,10,3,10)
windows<-matrix(c(5,30,3,8,-20,-4,24.5,29.5,10.8,13.8,NA,NA),nrow=2,ncol=6,byrow = FALSE)

# log uniform density
dlunif<-function(x,lower.unif,upper.unif,base,log){
   if(x<base^lower.unif|x>base^upper.unif){
     d<--Inf
   }else{
     d<-  -log((base^upper.unif)-(base^lower.unif)) - log(x)-log(log(base))
   }
  # Not Log
  if(log!=TRUE){d<-exp(d)}
  
  return(d)
}

base=10
lower.unif<-1
upper.unif<-2
xlog<-c(seq(lower.unif,upper.unif,length.out = 100000))
x<-base^xlog
x<-matrix(x,ncol=1)
t<-apply(x,1,dlunif,lower.unif=lower.unif,upper.unif=upper.unif,base=base,log=FALSE)
sum(t/as.numeric(x))

plot(x=x,y=t,typ="l")

hist(x)
hist(10^xlog)

t2<-dunif(xlog,min = lower.unif,max=upper.unif)
plot(x=xlog,y=t2,typ="l")

#################################################################################
logPost<-function(par,output,boundMat,logPars,baseVect,windows){
  if(any(is.na(par))|any(is.na(output))){lpost<--Inf}
  else{
  
  priorA<-sum(dunif(x=par[-logPars],min=boundMat[1,-logPars],
                    max=boundMat[3,-logPars],log = TRUE))
  
  priorB<-sum(dlunif(x=par[logPars[1]],lower.unif=boundMat[1,logPars[1]],upper.unif=boundMat[3,logPars[1]],
                     base=baseVect[logVect[1]],log=TRUE),
              dlunif(x=par[logPars[2]],lower.unif=boundMat[1,logPars[2]],upper.unif=boundMat[3,logPars[2]],
                     base=baseVect[logVect[2]],log=TRUE),
              dlunif(x=par[logPars[3]],lower.unif=boundMat[1,logPars[3]],upper.unif=boundMat[3,logPars[3]],
                     base=baseVect[logVect[3]],log=TRUE),
              dlunif(x=par[logPars[4]],lower.unif=boundMat[1,logPars[4]],upper.unif=boundMat[3,logPars[4]],
                     base=baseVect[logVect[4]],log=TRUE),
              dlunif(x=par[logPars[5]],lower.unif=boundMat[1,logPars[5]],upper.unif=boundMat[3,logPars[5]],
                     base=baseVect[logVect[5]],log=TRUE),
              dlunif(x=par[logPars[6]],lower.unif=boundMat[1,logPars[6]],upper.unif=boundMat[3,logPars[6]],
                     base=baseVect[logVect[6]],log=TRUE))
  
  
  llhd<-sum(dtnorm(output[1],mean=windows[1,1]+abs(windows[2,1]-windows[1,1])/2,
                   sd=30,lower=windows[1,1],upper=windows[2,1],log=TRUE),
            dtnorm(output[2],mean=windows[1,2]+abs(windows[2,2]-windows[1,2])/2,
                  sd=10,lower=windows[1,2],upper=windows[2,2],log=TRUE),
            dtnorm(output[3],mean=windows[1,3]+abs(windows[2,3]-windows[1,3])/2,
                   sd=20,lower=windows[1,3],upper=windows[2,3],log=TRUE),
            dtnorm(output[4],mean=windows[1,4]+abs(windows[2,4]-windows[1,4])/2,
                  sd=abs((windows[2,4]-windows[1,4])/4),
                  lower=windows[1,4],upper=windows[2,4],log=TRUE), # assume window contains 95%% so STD is window/4
            dtnorm(output[5],mean=windows[1,5]+abs(windows[2,5]-windows[1,5])/2,
                  sd=abs((windows[2,5]-windows[1,5])/4),
                  lower=windows[1,5],upper=windows[2,5],log=TRUE)) # assume window contains 95% so STD is window/4
  lpost<-sum(priorA,priorB,llhd)
  
  }
  return(lpost)
  
}
# Draw LHS sample
load("LHS_Sample.RData")
# Load files
dev.off()
fileList<-list.files(pattern="LHSDataSummary_.+[.]RData")
PDFNames<-strsplit(fileList,split = c("_|[.]R"))


for(typScen in 1:length(fileList)){
  load(fileList[typScen])
  pdf(paste("PosteriorResults_",PDFNames[[typScen]][2],".pdf",sep=""),width = 11,height = 8.5)  
  
ParMat<-cbind(resultsObsList[[1]][,typScen],resultsObsList[[2]][,typScen],
              resultsObsList[[3]][,typScen],
      resultsObsList[[4]][,typScen],resultsObsList[[5]][,typScen])


lpostDat<-vector("numeric")
for(j in 1:1000){
  # print(j)
  lpostDat[j]<-logPost(par=parameters.lhs[j,],output=ParMat[j,],boundMat=boundMat,logPars=logVect,
          baseVect=baseVect,windows=windows)
  
}

par(mfrow=c(3,4),mar=c(2,2,2,2))
goodVect<-which(lpostDat!=-Inf);print(length(goodVect))
badVect<-which(lpostDat==-Inf);print(length(badVect))
for(i in 1:11){
  d1<-density(parameters.lhs[goodVect,i])
  d2<-density(parameters.lhs[badVect,i])
  plot(density(parameters.lhs[goodVect,i]),main=parNames[i],
       ylim=range(d1$y,d2$y),cex.main=2)
  lines(density(parameters.lhs[badVect,i]),col="red")
  rug(parameters.lhs[goodVect,i],ticksize = 0.05,lwd = 2,col="black")
  # rug(parameters.lhs[badVect,i],ticksize = 0.05,lwd = 2,col="red")
  
}

ResMat<-cbind(resultsObsList[[1]][,typScen],resultsObsList[[2]][,typScen],
              resultsObsList[[3]][,typScen],resultsObsList[[4]][,typScen],
              resultsObsList[[5]][,typScen],resultsObsList[[6]][,typScen])

ResNames<-c("Pliocene","LIG","LGM","Modern Volume","Modern Grounded Area",
            "SLE 2100")
par(mfrow=c(2,3),mar=c(2,2,2,2))
for(i in 1:6){
  d1<-density(ResMat[goodVect,i],na.rm = TRUE)
  d2<-density(ResMat[badVect,i],na.rm = TRUE)
  plot(density(ResMat[goodVect,i],na.rm = TRUE),main=paste("Posterior:",ResNames[i]),
       ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),cex.main=2)
  lines(density(ResMat[badVect,i],na.rm = TRUE),col="red")
  rug(ResMat[goodVect,i],ticksize = 0.05,lwd = 2,col="black")
  abline(v=windows[,i],col="gray",lwd=3,lty=2)
  abline(v=polResults[i],col="blue",lwd=2)
  
  # rug(parameters.lhs[badVect,i],ticksize = 0.05,lwd = 2,col="red")
  
}

sdVect<-c(30,10,20,abs((windows[2,4]-windows[1,4])/4),abs((windows[2,5]-windows[1,5])/4))
par(mfrow=c(2,3),mar=c(2,2,2,2))
for(i in 1:5){
  x<-seq(windows[1,i]-2,windows[2,i]+2,length.out = 100)
  if(i %in% 1:5){
    y<-dtnorm(x=x,mean=windows[1,i]+abs(windows[2,i]-windows[1,i])/2,
              sd=sdVect[i],lower=windows[1,i],upper=windows[2,i])
  }else{
    y<-dnorm(x=x,mean=windows[1,i]+abs(windows[2,i]-windows[1,i])/2,
             sd=abs((windows[2,i]-windows[1,i])/4))
  }
  plot(x=x,y=y,typ="l",main=paste("Likelihood:",ResNames[i]),cex.main=2,col="brown",
       xlim=range(ResMat[goodVect,i],ResMat[badVect,i],x,na.rm = TRUE),lwd=4)
  rug(ResMat[badVect,i],ticksize = 0.1,lwd = 1,col="red")
  rug(ResMat[goodVect,i],ticksize = 0.05,lwd = 2,col="black")
  
  abline(v=windows[,i],col="gray",lwd=3,lty=2)
  abline(v=polResults[i],col="blue",lwd=2)
  
}

dev.off()
}

