rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/ToyExample/output/")
source("../run/mcmc_source_Tr.R")
load("mhParameters_2.RData")

colnames(parMat)

foo<-rbind(trueParameter,
      apply(parMat,2,function(x){c(mean(x),quantile(x,probs = c(0.025,0.975)))}))
foo<-t(apply(foo,1,transformLogBase,log=TRUE))
print(foo)

pdf(file="../processing/ToyExampleParameterEstimate.pdf",height = 8.5, width=11)
par(mfrow=c(3,4))      
colnames(parMat)<-parNames
logParMat<-t(apply(parMat,1,transformLogBase,log=TRUE))
for(i in 1:11){
  plot(density(logParMat[,i]),main=parNames[i]);
  abline(v=foo[1,i],col="red")
}
dev.off()

FinalcontributionMatList<-list()
load("contribution_1.RData")
colnames(FinalcontributionMat)<-names(toySample)
FinalcontributionMatList[[1]]<-FinalcontributionMat

load("contribution_2.RData")
colnames(FinalcontributionMat)<-names(toySample)
FinalcontributionMatList[[2]]<-FinalcontributionMat

plotNames<-c("Pliocene" , "LIG", "LGM" , "Modern Volume" , "Modern Grounded Area")
projNames<-c("Year 2100" , "Year 2200" , "Year 2300" ,"Year 2400" ,"Year 2500")

pdf(file="../processing/ToyExampleObservations.pdf",height = 8.5, width=11)
par(mfrow=c(2,3),mar=c(2,2,2,2))      
for(i in 1:5){
  plot(density(FinalcontributionMatList[[2]][,i]),main=plotNames[i]);
  # lines(density(FinalcontributionMatList[[1]][,i]),col="red")
  abline(v=toySample[i],col="red")
}
dev.off()
pdf(file="../processing/ToyExampleProjections.pdf",height = 8.5, width=11)
par(mfrow=c(2,3),mar=c(2,2,2,2))      
for(i in 6:10){
  plot(density(FinalcontributionMatList[[2]][,i]),main=projNames[i-5]);
  # lines(density(FinalcontributionMatList[[1]][,i]),col="red")
  abline(v=toySample[i],col="red")
}
dev.off()

summary(FinalcontributionMat)

rbind(toySample[1:5],windows)


