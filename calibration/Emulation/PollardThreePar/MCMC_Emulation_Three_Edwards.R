rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Emulation/PollardThreePar/")
source("../../Official_Fast/run/mcmc_source_Tr.R")
library(mlegp)
load("GP_LHS_3_Factorial_Edwards.RData")
# MCMC 
lower.window<-c(5,3.5,-15,24.4,10.8)
upper.window<-c(25,7.5,-5,29.4,13.8)# Pollard said set upper Pliocene bound to be 25m
windows<-matrix(c(lower.window,upper.window),nrow=2,ncol=5,byrow = TRUE)

parNames<-c( "OCFACMULT",
             "CALVLIQ",
             "CLIFFVMAX")
boundMat<-TrueBoundMat<-matrix(c(
  #OCFACMULT
  -0.5, 0, 0.5, 
  #CALVLIQ
  0, 100, 200,
  #CLIFFVMAX
  0, 6000, 12000),
  nrow=3,ncol=length(parNames),byrow = FALSE)

# Prior

logPrior<-function(par){
  prior<-sum(dunif(x=par,min=boundMat[1,],max=boundMat[3,],log = TRUE))
  return(prior)
}

#2. Log Likelihood
logLlhd<-function(par){
  sle<-57.554
  
  
  if(any(par<boundMat[1,]) | any(par>boundMat[3,]) ) {
    llhd<- -Inf
    results<-NA
  }else{
    sle<-57.554
    results<-c(
      predict(gpEmulator[[1]], newData = matrix(par,nrow=1)),#Pliocene 1
      predict(gpEmulator[[2]], newData = matrix(par,nrow=1)),#LIG 2
      predict(gpEmulator[[3]], newData = matrix(par,nrow=1)),#LGM 3
      predict(gpEmulator[[5]], newData = matrix(par,nrow=1)),#Modern - Vol 4
      predict(gpEmulator[[6]], newData = matrix(par,nrow=1)),#Modern - Area 5
      predict(gpEmulator[[4]], newData = matrix(par,nrow=1))#Modern - SLE 6
    )
    
    output<-c(
      sle-results[1],#pliocene
      sle-results[2],#LIG
      results[6]-results[3],#LGM
      results[4],#Modern - Volume
      results[5]#Modern - Area
    )
    
    # Model Output
    llhd<-sum(
      dtnorm(output[1],mean=windows[1,1]+abs(windows[2,1]-windows[1,1])/2,
             sd=30,lower=windows[1,1],upper=windows[2,1],log=TRUE)
      ,
      dtnorm(output[2],mean=windows[1,2]+abs(windows[2,2]-windows[1,2])/2,
             sd=10,lower=windows[1,2],upper=windows[2,2],log=TRUE)
      ,
      dtnorm(output[3],mean=windows[1,3]+abs(windows[2,3]-windows[1,3])/2,
             sd=20,lower=windows[1,3],upper=windows[2,3],log=TRUE)
      ,
      dtnorm(output[4],mean=windows[1,4]+abs(windows[2,4]-windows[1,4])/2,
             sd=abs((windows[2,4]-windows[1,4])/4),
             lower=windows[1,4],upper=windows[2,4],log=TRUE)
       , # assume window contains 95%% so STD is window/4
       dtnorm(output[5],mean=windows[1,5]+abs(windows[2,5]-windows[1,5])/2,
              sd=abs((windows[2,5]-windows[1,5])/4),
              lower=windows[1,5],upper=windows[2,5],log=TRUE)
    )
    
    
    
  }
  return(llhd)
}



#3. Log Posterior

logPost<-function(par){
  
  if(any(par<boundMat[1,]) | any(par>boundMat[3,])) {
    lPost<- -Inf
    results<-NA
  }else{
    lPrior<-logPrior(par=par)
    llhd<-logLlhd(par=par)
    
    lPost<-lPrior+llhd
  }
  
  return(lPost)
}
# Choose the initial parameter
# n.samp<-1000
# test.parMat<-cbind(runif(n.samp,boundMat[1,1],boundMat[3,1]),
#                    runif(n.samp,boundMat[1,2],boundMat[3,2]),
#                    runif(n.samp,boundMat[1,3],boundMat[3,3]))
# samp.lpost<-t(apply(test.parMat,1,logPost))
# which(samp.lpost==max(samp.lpost))
par.init<-c(4.046325e-02, 1.100833e+02, 5.640754e+03)

# par.init<-parPollard <- c(OCFACMULT =  0, # [1.e-.5, 1.e0, 1.e.5]
#                           CALVLIQ =     100.0,    # [0, 100, 200]
#                           CLIFFVMAX =    12.0e3  # [0.e3, 3.e3, 12.e3]
# )


# amcmc
library(adaptMCMC)
accept.mcmc = 0.234										# Optimal acceptance rate as # parameters->infinity
#	(Gelman et al, 1996; Roberts et al, 1997)
niter.mcmc = 500000										# number of iterations for MCMC
gamma.mcmc = 0.7										# rate of adaptation (between 0.5 and 1, lower is faster adaptation)
burnin = round(niter.mcmc*0.1)				# how much to remove for burn-in
stopadapt.mcmc = round(niter.mcmc*1)


# Log LIkelihood
amcmc.out = MCMC(p=logPost, n=niter.mcmc, init=par.init, adapt=TRUE, 
                 acc.rate=accept.mcmc,
                 gamma=gamma.mcmc, list=TRUE, n.start=round(0.01*niter.mcmc))

amcmc.out$acceptance.rate

# Projections
newSamp<-round(seq(1,niter.mcmc,length.out = 10000))# Thinning MCMC Sample for Comp. Efficiency
ProjMat<-matrix(NA,nrow=length(newSamp),ncol=11)
for(i in 1:length(newSamp)){
  if(i%%500==0){print(i)}
  par<-amcmc.out[[1]][newSamp[i],]
  mod=predict(gpEmulator[[4]], newData = matrix(par,nrow=1))
  # print(mod)
  sle<-57.554
  ProjMat[i,]<-c(
    sle-predict(gpEmulator[[1]], newData = matrix(par,nrow=1)),#2100
    sle-predict(gpEmulator[[2]], newData = matrix(par,nrow=1)),#2200
    mod-predict(gpEmulator[[3]], newData = matrix(par,nrow=1)),#2300
    predict(gpEmulator[[5]], newData = matrix(par,nrow=1)),#2400
    predict(gpEmulator[[6]], newData = matrix(par,nrow=1)), #2500
    
    mod-predict(gpEmulator[[7]], newData = matrix(par,nrow=1)),#2100
    mod-predict(gpEmulator[[8]], newData = matrix(par,nrow=1)),#2200
    mod-predict(gpEmulator[[9]], newData = matrix(par,nrow=1)),#2300
    mod-predict(gpEmulator[[10]], newData = matrix(par,nrow=1)),#2400
    mod-predict(gpEmulator[[11]], newData = matrix(par,nrow=1)),#2500
    mod
  )
}

summary(ProjMat)
save(amcmc.out,ProjMat,file="projections_LHS_Three_Factorial_Edwards.RData")


load("projections_LHS_Three_Factorial_Edwards.RData")

# lHAD
if(FALSE){
n.lhs<-2000
lhs.quant<-maximinLHS(n=n.lhs, k=3, dup=1)
parameters.lhs<-matrix(NA,nrow=n.lhs,ncol=length(parNames),byrow = TRUE)
for(i in 1:3){
  lhs.quant[,i]<-qunif(lhs.quant[,i], boundMat[1,i], boundMat[3,i])
  parameters.lhs[,i]<-lhs.quant[,i]
  }
  
colnames(parameters.lhs)<-parNames
summary(parameters.lhs)
predict(gpEmulator[[3]], newData = parameters.lhs)

ProjMat<-matrix(NA,nrow=nrow(parameters.lhs),ncol=10)
for(i in 1:nrow(parameters.lhs)){
  if(i%%500==0){print(i)}
  par<-parameters.lhs[i,]
  mod=predict(gpEmulator[[4]], newData = matrix(par,nrow=1))
  sle<-57.554
  ProjMat[i,]<-c(
    sle-predict(gpEmulator[[1]], newData = matrix(par,nrow=1)),#2100
    sle-predict(gpEmulator[[2]], newData = matrix(par,nrow=1)),#2200
    mod-predict(gpEmulator[[3]], newData = matrix(par,nrow=1)),#2300
    predict(gpEmulator[[5]], newData = matrix(par,nrow=1)),#2400
    predict(gpEmulator[[6]], newData = matrix(par,nrow=1)), #2500
    
    mod-predict(gpEmulator[[7]], newData = matrix(par,nrow=1)),#2100
    mod-predict(gpEmulator[[8]], newData = matrix(par,nrow=1)),#2200
    mod-predict(gpEmulator[[9]], newData = matrix(par,nrow=1)),#2300
    mod-predict(gpEmulator[[10]], newData = matrix(par,nrow=1)),#2400
    mod-predict(gpEmulator[[11]], newData = matrix(par,nrow=1))#2500
  )
}

summary(ProjMat)
par(mfrow=c(3,4))
for(k in 1:10){
  plot(density(ProjMat[foo,k]))
}

foo<-which(ProjMat[,1]<windows[2,1]&ProjMat[,1]>windows[1,1]&
ProjMat[,2]<windows[2,2]&ProjMat[,2]>windows[1,2]&
  ProjMat[,3]<windows[2,3]&ProjMat[,3]>windows[1,3]&
ProjMat[,4]<windows[2,4]&ProjMat[,4]>windows[1,4]&
ProjMat[,5]<windows[2,5]&ProjMat[,5]>windows[1,5])
}
# Compare to Particle
if(FALSE){
  
  rm(list=ls())
  burnin<-1
  setwd("~/work/LeeEtal-PSUICE-3D/calibration/Emulation/PollardThreePar/")
  source("../../Official/run/mcmc_source.R")
  load("projections_LHS_Three_Factorial_Edwards.RData")
  load("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_Three/output/iter25/mhParameters_2.RData")
  load("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_Three/output/iter25/contribution_2.RData")
  parMatList<-list()
  parMatList[[1]]<-amcmc.out[[1]][-(1:burnin),]
  colnames(parMat)<-parNames[c(4,9,11)]
  parMatList[[2]]<-t(apply(parMat,1,transformLogBase,log=TRUE))
  FinalContributionList<-list()
  FinalContributionList[[1]]<-ProjMat[-(1:burnin),]
  FinalContributionList[[2]]<-FinalcontributionMat[,1:10]
  load("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_Three/output/contribution_2.RData")
  FinalContributionList[[3]]<-FinalcontributionMat[,1:10]
  
  pdf(file="Posterior_Three.pdf",height = 8.5,width=11.5)
  par(mfrow=c(3,4))
  projNames<-c("plio","lig","lgm","mod vol", "mod area",
               2100,2200,2300,2400,2500)
  for(i in 1:10){
    d1<-density(FinalContributionList[[1]][,i])
    d2<-density(FinalContributionList[[2]][,i])
    d3<-density(FinalContributionList[[3]][,i])
    plot(d1,col="red",ylim=range(d1$y,d2$y,d3$y),xlim=range(d1$x,d2$x,d3$x),
         main=projNames[i])
    lines(d2,col="blue")
    lines(d3,col="black")
    if(i==90){
      legend("topright",legend=c("Particle","Emulation"),col=c("blue","red"),
             lty=1,cex=1)
    }
  }
  
  par(mfrow=c(2,2))
  load("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_Three/output/mhParameters_2.RData")
  colnames(parMat)<-parNames[c(4,9,11)]
  parMatList[[3]]<-t(apply(parMat,1,transformLogBase,log=TRUE))
  for(i in 1:3){
    d1<-density(parMatList[[1]][,i])
    # d2<-density(parMatList[[2]][,i])
    # d3<-density(parMatList[[3]][,i])
    plot(d1,col="red",ylim=range(d1$y),xlim=range(d1$x),
         main=parNames[i])
    # lines(d2,col="blue")
    # lines(d3,col="black")
    # if(i==1){
    # legend("topright",legend=c("Particle","Emulation"),col=c("blue","red"),
    # lty=1,cex=1)
    # }
  }
  dev.off()
}



if(FALSE){
  # Which parameters give us a value that fits in windows
  head(FinalContributionList[[1]])
  goodInd<-which(FinalContributionList[[1]][,1]>windows[1,1]&FinalContributionList[[1]][,1]<windows[2,1]&
                   FinalContributionList[[1]][,2]>windows[1,2]&FinalContributionList[[1]][,2]<windows[2,2]&
                   FinalContributionList[[1]][,3]>windows[1,3]&FinalContributionList[[1]][,3]<windows[2,3]&
                   FinalContributionList[[1]][,4]>windows[1,4]&FinalContributionList[[1]][,4]<windows[2,4]&
                   FinalContributionList[[1]][,5]>windows[1,5]&FinalContributionList[[1]][,5]<windows[2,5])
  
  keepPar<-parMatList[[1]][goodInd,]
  unique(keepPar[,1])
  
  par.init<-amcmc.out$samples[which.max(amcmc.out$log.p),]
  # OCFACMULT      CALVLIQ    CLIFFVMAX 
  # 0.4233204    0.2619079 3428.5651655 
}