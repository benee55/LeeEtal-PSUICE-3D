
########################################################################
rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Emulation/ThreePar")
load("LHSResults.RData")

lengthVect<-unlist(lapply(resultsLHS,length))
keepInd<-which(lengthVect==3)
parMat<-parameters.lhs[keepInd,]
summary(log(parMat[,c(4,9,11)],10))

if(FALSE){
  
  # Evaluate Failed runs
  par(mfrow=c(2,2))
  removeInd<-which(lengthVect!=3)
  removeParMat<-log(parameters.lhs[removeInd,c(4,9,11)],10)
  
  apply(removeParMat,2,function(x)plot(density(x)))
  summary(log(parameters.lhs,10))
}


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


n<-length(keepInd);n.cv<-round(n*0.1)
ind.test<-sample(1:n,n.cv,replace = FALSE)
ind.train<-(1:n)[!((1:n)%in%ind.test)]
z.train<-resMat[ind.train,]
z.test<-resMat[ind.test,]
ind.par<-c(4,9,11)
par.train<-parMat[ind.train,ind.par]
par.train<-log(par.train,10)
par.test<-parMat[ind.test,ind.par]
par.test<-log(par.test,10)

par(mfrow=c(2,2))
apply(par.train,2,function(x){
  ord.train<-order(x)
  plot(x=x[ord.train],y=z.train[ord.train],typ="l")
})


library(snow);library(snowfall);library(mlegp)
sfInit(parallel=TRUE, cpus=ncol(z.train), type='SOCK')
gpEmulator<-mlegp(X=par.train,Z=z.train,parallel = TRUE)
# load("~/work/LeeEtal-PSUICE-3D/calibration/OfficialMismatch/processing/GP_LHS.RData")
load("~/work/LeeEtal-PSUICE-3D/calibration/Emulation/ThreePar/GP_LHS_3.RData")

par(mfrow=c(2,2))
cv.mspe<-vector("numeric")
for(j in 1:ncol(z.train)){
  bar<-predict(gpEmulator[[j]], newData = par.test)
  cbind(bar,z.test[,j])
  cv.mspe[j]<-sum((bar-z.test[,j])^2)/length(z.test[,j])
  plot(density(z.test[,j]),col="red");lines(density(as.numeric(bar)))
}


removeResults<-matrix(NA,nrow=nrow(removeParMat),ncol=ncol(z.test))
for(j in 1:ncol(removeResults)){
  removeResults[,j]<-predict(gpEmulator[[j]], newData = removeParMat)
}
save(gpEmulator,file="GP_LHS_3.RData")
