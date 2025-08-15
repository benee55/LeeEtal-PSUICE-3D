rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast_Wide/oversample/")
source("../run/mcmc_source_Tr.R")
DirFiles<-list.files(pattern = "PF_")
lpost<-vector("numeric")
timing<-vector("numeric")
lengthResults<-vector("numeric")
parMat<-matrix(NA,nrow=length(DirFiles),ncol=11);colnames(parMat)<-parNames
resultsList<-list()
for (i in 1:length(DirFiles)){
  if(i%%1000==0){print(i)}
  load(DirFiles[i])
  parMat[i,]<-jobPar
  lpost[i]<-llhd_t[[1]]
  lengthResults[i]<-length(llhd_t[[2]])
  resultsList[[i]]<-llhd_t[[2]]
  timing[i]<-(pt[3]/60)
}
save(parMat,lpost,resultsList,timing,lengthResults,file="oversample_analysis.RData")

#####################################################################
rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast_Wide/oversample/")
source("../run/mcmc_source_Tr.R")
load("oversample_analysis.RData")
logLlhd_tempered<-function(par,temper,results){
  sle<-57.554
  names(par)<-parNames
    
    if(any(results[[1]]==-1)){
      llhd<--Inf
    }else{
      sp_pts<-results[[3]][iceInd]
      if(any(sp_pts==1)){ #Spatial Mismatch
        llhd<--Inf
      }else{
        
        output<-c(sle-results[[2]]["plio", "sle"],
                  sle-results[[2]]["lig",  "sle"],
                  
                  results[[2]]["mod", "sle"]
                  - results[[2]]["lgm", "sle"],
                  
                  results[[2]]["mod", "total"]/1e+15,
                  results[[2]]["mod", "grounded"]/1e+12)
        
        # Model Output
        # jacobian<-sum(par[logPars]*log(10)) # jacobian from change of variables. Note how many of the terms cancel out
        llhd<-temper*sum(dtnorm(output[1],mean=windows[1,1]+abs(windows[2,1]-windows[1,1])/2,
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
                                lower=windows[1,5],upper=windows[2,5],log=TRUE))
        
        
        
      }}

  return((llhd))
}

llhdVect<-vector("numeric")
priorVect<-vector("numeric")
resultsMat<-matrix(NA,nrow=length(timing),ncol=10)
spatIce<-vector("numeric")
lpost<-vector("numeric")
for(k in 1:length(timing)){
  foo<-transformLogBase(parMat[k,],log=TRUE)
  llhdVect[k]<-logLlhd_tempered(par=foo,results=resultsList[[k]],temper=1)
  priorVect[k]<-logPrior(par=foo)
  lpost[k]<-llhdVect[k]+priorVect[k]
  if(length(resultsList[[k]])!=1){
    sle<-57.554
    resultsMat[k,]<-c(sle-resultsList[[k]][[2]]["plio", "sle"],
                      
                      sle-resultsList[[k]][[2]]["lig",  "sle"],
                      
                      resultsList[[k]][[2]]["mod", "sle"]
                      - resultsList[[k]][[2]]["lgm", "sle"],
                      
                      resultsList[[k]][[2]]["mod", "total"]/1e+15,
                      resultsList[[k]][[2]]["mod", "grounded"]/1e+12,
                      
                      resultsList[[k]][[2]]["mod", "sle"]
                      - resultsList[[k]][[2]]["2100", "sle"],
                      
                      resultsList[[k]][[2]]["mod", "sle"]
                      - resultsList[[k]][[2]]["2200", "sle"],
                      
                      resultsList[[k]][[2]]["mod", "sle"]
                      - resultsList[[k]][[2]]["2300", "sle"],
                      
                      resultsList[[k]][[2]]["mod", "sle"]
                      - resultsList[[k]][[2]]["2400", "sle"],
                      
                      resultsList[[k]][[2]]["mod", "sle"]
                      - resultsList[[k]][[2]]["2500", "sle"])
    
    spatIce[k]<-sum(resultsList[[k]][[3]][iceInd]==1)
  }else{
    resultsMat[k,]<-NA
    spatIce[k]<-NA
  }
}
length(which(lpost>-Inf))

checkWindow<-function(x){
  (x>windows[1,]&x<windows[2,])
}


foo<-t(apply(resultsMat,1,checkWindow))
bar<-apply(foo,1,sum)
table(spatIce)
spatIce[which(bar==5)]
table(bar)
checkWindow(resultsMat[1,])

keepInd<-which(lpost>-Inf)
t1<-timing[keepInd]
t2<-timing[-keepInd]
plot(density(t1))
lines(density(t2),col="red")
summary(t1)
summary(t2)
summary(timing)
quantile(timing,probs=c(0.5,0.9,0.95,0.975,0.99))
quantile(t1 ,probs=c(0.5,0.9,0.95,0.975,0.99))
quantile(t2 ,probs=c(0.5,0.9,0.95,0.975,0.99))


foo<-t(apply(parMat,1,transformLogBase,log=TRUE))
keepInd<-which(lpost>-Inf)
succes<-which(!is.na(resultsMat[,10]))
par(mfrow=c(3,4),mar=c(2,2,2,2))
for(i in 1:11){
  d1<-density(foo[keepInd,i] )
  d2<-density(foo[succes,i])
  plot(d1,ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),main=parNames[i])
  lines(d2,col="red")
}

par(mfrow=c(3,4),mar=c(2,2,2,2))
for(i in 1:10){
  d1<-density(resultsMat[keepInd,i] ,na.rm = TRUE)
  d2<-density(resultsMat[succes,i],na.rm = TRUE)
  plot(d1,ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x))
  lines(d2,col="red")
}


XMat<-expand.grid(seq(0,1,length.out = 70),
                  seq(0,1,length.out = 70))

par(mfrow=c(5,5),mar=c(2,2,2,2))
for(k in keepInd[-lowCF]){
  image(resultsList[[k]][[3]])
  points(x=XMat[iceInd,1],
         y=XMat[iceInd,2],pch=15)
}



######################################################################################
pdf(file="~/work/LeeEtal-PSUICE-3D/calibration/figures/WidePriorCliffVMAX.pdf")
lowCF<-which(foo[keepInd,"CLIFFVMAX"]<3.1)

par(mfrow=c(3,4),mar=c(2,2,2,2))
for(i in 0:11){
  if(i==0){
    plot.new()
    legend("topleft",legend=c("CLIFFVMAX < 3.1","CLIFFVMAX > 3.1"),
           col=c("black","red"),
           lty=c(1,1), cex=0.75)
  }else{
  d1<-density(foo[keepInd[lowCF],i] )
  d2<-density(foo[keepInd[-lowCF],i])
  plot(d1,ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),main=parNames[i])
  lines(d2,col="red")
  }
}

obsNames<-c("Pliocene","LIG","LGM","Mod Vol",
            "Mod Area","2100","2200","2300",
            "2400","2500")
par(mfrow=c(3,4),mar=c(2,2,2,2))
for(i in 0:10){
  if(i==0){
    plot.new()
    legend("topleft",legend=c("CLIFFVMAX < 3.1","CLIFFVMAX > 3.1"),
           col=c("black","red"),
           lty=c(1,1), cex=0.75)
  }else{
  d1<-density(resultsMat[keepInd[lowCF],i] ,na.rm = TRUE)
  d2<-density(resultsMat[keepInd[-lowCF],i],na.rm = TRUE)
  plot(d1,ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),
       main=obsNames[i])
  lines(d2,col="red")
}
}

XMat<-expand.grid(seq(0,1,length.out = 70),
                  seq(0,1,length.out = 70))

par(mfrow=c(5,5),mar=c(2,2,2,2))
plot.new()
legend("topleft",legend="CLIFFVMAX < 3.1", cex=0.75)
for(k in keepInd[lowCF]){
  image(resultsList[[k]][[3]])
  points(x=XMat[iceInd,1],
         y=XMat[iceInd,2],pch=15)
}

par(mfrow=c(5,5),mar=c(2,2,2,2))
plot.new()
legend("topleft",legend="CLIFFVMAX > 3.1", cex=0.75)
for(k in keepInd[-lowCF]){
  image(resultsList[[k]][[3]])
  points(x=XMat[iceInd,1],
         y=XMat[iceInd,2],pch=15)
}
dev.off()
