
########################################################################
rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Emulation/PollardThreePar")
load("LHSResults_Factorial.RData")

lengthVect<-unlist(lapply(resultsLHS,length))
keepInd<-which(lengthVect==2)
parMat<-parameters.lhs[keepInd,]
summary(log(parMat[,c(1)],10))
summary(parMat[,c(6,7)])
length(keepInd)
table(lengthVect)

resMat<-matrix(NA,nrow=length(resultsLHS),ncol=11)

for(i in 1:length(keepInd)){
  resMat[i,]<-c(resultsLHS[[keepInd[i]]][[2]][c("plio","lig"),"sle"],
                resultsLHS[[keepInd[i]]][[2]]["lgm","sle"],
                resultsLHS[[keepInd[i]]][[2]]["mod","sle"],
    resultsLHS[[keepInd[i]]][[2]]["mod", "total"]/1e+15,
    resultsLHS[[keepInd[i]]][[2]]["mod", "grounded"]/1e+12,
    resultsLHS[[keepInd[i]]][[2]][c("2100","2200","2300","2400","2500"),"sle"]
  )
}

sle<-57.554
sleMat<-cbind(sle-resMat[,1],
      sle-resMat[,2],
      resMat[,4]-resMat[,3],
      resMat[,5],
      resMat[,6],
      resMat[,4]-resMat[,7],
      resMat[,4]-resMat[,8],
      resMat[,4]-resMat[,9],
      resMat[,4]-resMat[,10],
      resMat[,4]-resMat[,11]
)
# par(mfrow=c(3,4),mar=c(2,2,2,2))
# apply(sleMat,2,function(x){plot(density(x))})
# 
# summary(sleMat)

n<-length(keepInd);n.cv<-round(n*0.1)
ind.test<-sample(1:n,n.cv,replace = FALSE)
ind.train<-(1:n)[!((1:n)%in%ind.test)]
z.train<-resMat[ind.train,]
z.test<-resMat[ind.test,]
ind.par<-c(1,6,7)
# Parameters
par.train<-parMat[ind.train,ind.par]
par.train[,1]<-log(par.train[,1],10)
par.test<-parMat[ind.test,ind.par]
par.test[,1]<-log(par.test[,1],10)

par(mfrow=c(2,2))
apply(par.train,2,function(x){
  ord.train<-order(x)
  plot(x=x[ord.train],y=z.train[ord.train],typ="l")
})


library(snow);library(snowfall);library(mlegp)
sfInit(parallel=TRUE, cpus=ncol(z.train), type='SOCK')
gpEmulator<-mlegp(X=par.train,Z=z.train,
                  constantMean = 0,
                  parallel = TRUE)
save(gpEmulator,file="GP_LHS_3_Factorial_Edwards.RData")

if(FALSE){
  load("~/work/LeeEtal-PSUICE-3D/calibration/Emulation/PollardThreePar/GP_LHS_3_Factorial_Edwards.RData")
par(mfrow=c(3,4),mar=c(2,2,2,2))
panelNames<-c("plio","lig","lgm","mod","modVol","modArea",
              "2100","2200","2300","2400","2500")
cv.mspe<-vector("numeric")
for(j in 1:ncol(z.train)){
  bar<-predict(gpEmulator[[j]], newData = par.test)
  cbind(bar,z.test[,j])
  cv.mspe[j]<-sum((bar-z.test[,j])^2)/length(z.test[,j])
  plot(density(z.test[,j]),col="red",main=panelNames[j]);lines(density(as.numeric(bar)))
}

save(cv.mspe,file="~/work/LeeEtal-PSUICE-3D/calibration/figures/cvmpse3.RData")


# Fit SLE
lower.window<-c(5,3.5,-15,24.4,10.8)
upper.window<-c(25,7.5,-5,29.4,13.8)# Pollard said set upper Pliocene bound to be 25m
windows<-matrix(c(lower.window,upper.window),nrow=2,ncol=5,byrow = TRUE)

par(mfrow=c(3,4),mar=c(2,2,2,2))
panelNames<-c("plio","lig","lgm","mod","modVol","modArea",
              "2100","2200","2300","2400","2500")
for(j in 1:ncol(z.train)){
  if(j %in%c(1:2)){
    sle<-57.554
    bar<-sle-predict(gpEmulator[[j]], newData = par.test)
    plot(density(sle-z.test[,j]),col="red",main=panelNames[j])
    lines(density(as.numeric(bar)))
    
  }else if(j%in%c(4:6)){
    bar<-predict(gpEmulator[[j]], newData = par.test)
    plot(density(z.test[,j]),col="red",main=panelNames[j]);lines(density(as.numeric(bar)))
    
    }else{
    modVal<-predict(gpEmulator[[4]], newData = par.test)
    bar<-predict(gpEmulator[[j]], newData = par.test)
    plot(density(z.test[,4]-z.test[,j]),col="red",main=panelNames[j])
    lines(density(as.numeric(modVal-bar)))
    }
  
  if(j%in%c(1:3)){abline(v=windows[c(1,2),j],col="blue")}
  if(j%in%c(5:6)){abline(v=windows[c(1,2),j-1],col="blue")}
  
}



}