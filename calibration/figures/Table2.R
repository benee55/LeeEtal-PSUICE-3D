rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast_Wide/output/")
source("../run/mcmc_source_Split.R")
hpd <- function(samp,p=0.05){
  ## to find an approximate (1-p)*100% HPD interval from a
  ## given posterior sample vector samp
  
  r <- length(samp)
  samp <- sort(samp)
  rang <- matrix(0,nrow=trunc(p*r),ncol=3)
  dimnames(rang) <- list(NULL,c("low","high","range"))
  for (i in 1:trunc(p*r)) {
    rang[i,1] <- samp[i]
    rang[i,2] <- samp[i+(1-p)*r]
    rang[i,3] <- rang[i,2]-rang[i,1]
  }
  hpd <- rang[order(rang[,3])[1],]
  return(hpd)
}
# Parameters
parMatList<-list()
contributionList<-list()
# Wide Priors
load("mhParameters_2.RData")
colnames(parMat)<-parNames
parMatList[[1]]<-t(apply(parMat,1,transformLogBase,log=TRUE))
load("contribution_2.RData")
colnames(FinalcontributionMat)<-c("plio","lig","lgm","mod-vol","mod-area",
                                  "2100","2200","2300","2400","2500")
contributionList[[1]]<-FinalcontributionMat
apply(contributionList[[1]],2,function(x){c(mean(x),hpd(x))})

# Regular Priors
load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/mhParameters_2.RData")
colnames(parMat)<-parNames
parMatList[[2]]<-t(apply(parMat,1,transformLogBase,log=TRUE))
load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/contribution_2.RData")
colnames(FinalcontributionMat)<-c("plio","lig","lgm","mod-vol","mod-area",
                                  "2100","2200","2300","2400","2500")
contributionList[[2]]<-FinalcontributionMat
apply(contributionList[[2]],2,function(x){c(mean(x),hpd(x))})





hpd <- function(samp,p=0.05){
  ## to find an approximate (1-p)*100% HPD interval from a
  ## given posterior sample vector samp
  
  r <- length(samp)
  samp <- sort(samp)
  rang <- matrix(0,nrow=trunc(p*r),ncol=3)
  dimnames(rang) <- list(NULL,c("low","high","mean"))
  for (i in 1:trunc(p*r)) {
    rang[i,1] <- samp[i]
    rang[i,2] <- samp[i+(1-p)*r]
    rang[i,3] <- mean(samp)
  }
  hpd <- rang[order(rang[,3])[1],]
  return(hpd)
}

regHPD<-apply(contributionList[[2]],2,hpd)
wideHPD<-apply(contributionList[[1]],2,hpd)

dispHPD<-function(x){paste(round(x[3],1),
                           " (",round(x[1],1),", ",
                           round(x[2],1),")",sep="")}
comboTable<-rbind(apply(regHPD[,6:10],2,dispHPD),
                  apply(wideHPD[,6:10],2,dispHPD))
rownames(comboTable)<-c("Narrow","Wide")
library("xtable")

print(xtable(comboTable,digits = 2))
