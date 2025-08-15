rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/")
source("../run/mcmc_source_Tr.R")
for(tt in 1:2){
cycle=tt
fileDirLoad<-list.files(pattern =  paste("MCMC_",cycle,"_1_",sep=""))
ens<-length(fileDirLoad)
orderNum<-sapply(fileDirLoad,function(x) as.numeric(strsplit(x,split="_|[/.]")[[1]][4])) # need to order it by numerical JobNum
fileDirLoad<-fileDirLoad[order(orderNum)]


for(i in 1:length(fileDirLoad)){
  load(fileDirLoad[i])
  
  if(i==1 & tt==1){
    masterCont<-t(sapply(amcmc.out[[5]],outputToResults))
  }else{
    masterCont<-rbind(masterCont,
                      t(sapply(amcmc.out[[5]],outputToResults)))
  }  
   
}
}
save(masterCont,file="masterContribution.RData")



load("masterContribution.RData")
masterCont<-masterCont[-(1:(nrow(masterCont)/2)),]
tt<-floor(seq(5,nrow(masterCont),length.out = 2015))
ttLast<-floor(seq(15,nrow(masterCont),length.out = 2015))
masterCont1<-masterCont[ttLast,]
masterCont2<-masterCont[tt,]
# uniqueID<-!duplicated(masterCont[,1])
# masterCont<-masterCont[uniqueID,]
battaDistance(dat.current=masterCont1[,6],
              dat.previous=masterCont2[,6],
              breaks=200)

load("contribution_2.RData")
par(mfrow=c(3,4),mar=c(2,2,2,2))
for(k in 1:10){
  d1<-density(masterCont1[,k])
  d2<-density(FinalcontributionMat[,k])
  d3<-density(masterCont2[,k])
  plot(d1,xlim=range(d1$x,d2$x,d3$x),ylim=range(d1$y,d2$y,d3$y))
  lines(d2,col="blue")
  lines(d3,col="red")
}


ens=2015
meanvar<-0.4298909;sdvar<-0.3316785 #Values from the test runs
dat1<-rnorm(ens,mean=meanvar,sd=sdvar)
empirBattaBS<-vector("numeric")
breaks<-200
for(j in 1:1000){
  print(j)
  dat2<-rnorm(ens,mean=meanvar,sd=sdvar)
  empirBattaBS[j]<-battaDistance(dat.current=dat1,
                                 dat.previous=dat2,
                                 breaks=breaks)
  }
bdMCRange<-quantile(empirBattaBS,probs = c(0.025,0.5,0.975),na.rm = TRUE)

load("masterContribution.RData")
masterCont<-masterCont[-(1:(nrow(masterCont)/2)),]
bdVect<-vector("numeric")

for(k in 1:15){
  tt<-floor(seq(k,nrow(masterCont),length.out = 2015))
  ttLast<-floor(seq(15,nrow(masterCont),length.out = 2015))
  masterCont1<-masterCont[ttLast,]
  masterCont2<-masterCont[tt,]
  bdVect[k]<-battaDistance(dat.current=masterCont1[,1],
                dat.previous=masterCont2[,1],
                breaks=breaks)  
}
dev.off()
plot(x=1:15,y=bdVect,typ="l",ylim=range(bdMCRange,bdVect))
abline(h=bdMCRange[3],col="red")


plot(density(masterCont1[,6]))
lines(density(masterCont2[,6]))
