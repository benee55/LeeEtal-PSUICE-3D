
########################################################################
rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Emulation/ElevenPar/")
source("~/work/LeeEtal-PSUICE-3D/calibration/Official/run/mcmc_source_Tr.R")
if(!file.exists("LHSResults_11.RData")){
  extractResults<-function(cycle){
    
    fileDirLoad<-list.files(pattern = paste("PF_",cycle,sep=""))
    
    orderNum<-sapply(fileDirLoad,function(x) as.numeric(strsplit(x,split="_|[/.]")[[1]][3])) # Need to order it by numerical JobNum
    fileDirLoad<-fileDirLoad[order(orderNum)]
    
    ens<-length(fileDirLoad)
    resultsList<-list()
    parMat<-matrix(NA,nrow=ens,ncol=11)
    # Load Files
    for(i in 1:length(fileDirLoad)){
      load(fileDirLoad[i])
      resultsList[[i]]<-llhd_t[[2]]
      parMat[i,]<-jobPar
    }
    return(list(resultsList,parMat))
  }
  cycle=1;
  resultsLHS<-extractResults(cycle = 1)
  save(resultsLHS,file="LHSResults_11.RData")
}else{
  load("LHSResults_11.RData")  
}


lengthVect<-unlist(lapply(resultsLHS[[1]],length))
keepInd<-which(lengthVect==2)
keepInd<-sample(keepInd,500)
parMat<-resultsLHS[[2]][keepInd,]


resMat<-matrix(NA,nrow=length(keepInd),ncol=11)

for(i in 1:length(keepInd)){
  resMat[i,]<-c(resultsLHS[[1]][[keepInd[i]]][[2]][c("plio","lig"),"sle"],
                resultsLHS[[1]][[keepInd[i]]][[2]]["lgm","sle"],
                resultsLHS[[1]][[keepInd[i]]][[2]]["mod","sle"],
    resultsLHS[[1]][[keepInd[i]]][[2]]["mod", "total"]/1e+15,
    resultsLHS[[1]][[keepInd[i]]][[2]]["mod", "grounded"]/1e+12,
    resultsLHS[[1]][[keepInd[i]]][[2]][c("2100","2200","2300","2400","2500"),"sle"]
  )
}


n<-length(keepInd);n.cv<-round(n*0.1)
ind.test<-sample(1:n,n.cv,replace = FALSE)
ind.train<-(1:n)[!((1:n)%in%ind.test)]
z.train<-resMat[ind.train,]
z.test<-resMat[ind.test,]
ind.par<-c(1:11)
par.train<-parMat[ind.train,ind.par];colnames(par.train)<-parNames
par.train<-t(apply(par.train,1,transformLogBase,log=TRUE))

par.test<-parMat[ind.test,ind.par];colnames(par.test)<-parNames
par.test<-t(apply(par.test,1,transformLogBase,log=TRUE))

par(mfrow=c(3,4))
apply(par.train,2,function(x){
  ord.train<-order(x)
  plot(x=x[ord.train],y=z.train[ord.train],typ="l")
})

# Fit Emulator 
library(snow);library(snowfall);library(mlegp)
sfInit(parallel=TRUE, cpus=ncol(z.train), type='SOCK')
# gpEmulator<-mlegp(X=par.train,Z=z.train,parallel = TRUE)
gpEmulator<-mlegp(X=par.train,Z=z.train,
                  constantMean = 0,
                  parallel = TRUE)

#save(gpEmulator,file="GP_LHS_11.RData")
load("GP_LHS_11.RData")


par(mfrow=c(3,4))
panelNames<-c("plio","lig","lgm","mod","modVol","modArea",
              "2100","2200","2300","2400","2500")
cv.mspe<-vector("numeric")
for(j in 1:ncol(z.train)){
  bar<-predict(gpEmulator[[j]], newData = par.test)
  cbind(bar,z.test[,j])
  cv.mspe[j]<-sum((bar-z.test[,j])^2)/length(z.test[,j])
  plot(density(z.test[,j]),col="red",main=panelNames[j])
  lines(density(as.numeric(bar)))
}
cv.mspe
save(cv.mspe,file="~/work/LeeEtal-PSUICE-3D/calibration/figures/cvmpse11.RData")
