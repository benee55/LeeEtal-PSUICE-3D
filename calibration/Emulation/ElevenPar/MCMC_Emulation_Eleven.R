rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Emulation/ElevenPar/")
source("../../Official/run/mcmc_source.R")
library(mlegp)
load("GP_LHS_11.RData");foo<-gpEmulator
# MCMC 
lower.window<-c(5,3.5,-15,24.4,10.8)
upper.window<-c(25,7.5,-5,29.4,13.8)# Pollard said set upper Pliocene bound to be 25m
windows<-matrix(c(lower.window,upper.window),nrow=2,ncol=5,byrow = TRUE)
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

boundMat<-TrueBoundMat<-matrix(c(
  #OCFACMULT
  -0.5, 0, 0.5, # Issue here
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
      predict(foo[[1]], newData = matrix(par,nrow=1)),#Pliocene
      predict(foo[[2]], newData = matrix(par,nrow=1)),#LIG
      predict(foo[[3]], newData = matrix(par,nrow=1)),#LGM
      predict(foo[[5]], newData = matrix(par,nrow=1)),#Modern - Vol
      predict(foo[[6]], newData = matrix(par,nrow=1)),#Modern - Area
      predict(foo[[4]], newData = matrix(par,nrow=1))#Modern - SLE
    )
    
    output<-c(
      sle-results[1],#pliocene
      sle-results[2],#LIG
      results[6]-results[3],#LGM
      results[4],#Modern - Volume
      results[5]#Modern - Area
    )
      
      # Model Output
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


parPollard<-c(OCFACMULT =     1.0,    # [.3, 1, 3]
                        OCFACMULTASE =  1.0,    # [1, 3, 10]
                        CALVNICK =      1.0,    # [0, 1, 2]
                        CRHSHELF =      1.0e-5, # [1.e-7, 1.e-5.5, 1.e-4]
                        TAUASTH =    3000.0,    # [1000, 3000, 5000]
                        CALVLIQ =     100.0,    # [0, 100, 150]
                        CLIFFVMAX =    12.0e3,  # [0.e3, 3.e3, 12.e3]
                        FACEMELTRATE = 10.0,    # [3, 10, 30]
                        ENHANCESHEET =  1.0,    # [.1, 1, 10]
                        ENHANCESHELF =  0.3,    # [.03, .3, 3]
                        crhfac =        1.0     # [.01, 1., 100.]
)

transformLogBase<-function(x,log=FALSE){
  if(log==TRUE){
    x[logPars[which(logPars!="ENHANCESHELF")]]<-log(x[logPars[which(logPars!="ENHANCESHELF")]],10)
    x[logPars[which(logPars=="ENHANCESHELF")]]<- log((x[logPars[which(logPars=="ENHANCESHELF")]]/0.3),10)
  }else{
    x[logPars[which(logPars!="ENHANCESHELF")]]<-(1*10)^(x[logPars[which(logPars!="ENHANCESHELF")]])
    x[logPars[which(logPars=="ENHANCESHELF")]]<- 0.3*10^(x[logPars[which(logPars=="ENHANCESHELF")]])  
  }
  return(x)
}

par.init<-transformLogBase(parPollard,log=TRUE)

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
newSamp<-round(seq(1,niter.mcmc,length.out = 10000))
ProjMat<-matrix(NA,nrow=length(newSamp),ncol=11)
for(i in 1:length(newSamp)){
  if(i%%500==0){print(i)}
  par<-amcmc.out[[1]][newSamp[i],]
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
    mod-predict(gpEmulator[[11]], newData = matrix(par,nrow=1)),#2500
    mod
  )
}

summary(ProjMat)

par(mfrow=c(3,4),mar=c(2,2,2,2))
for(k in 1:11){
  plot.ts(amcmc.out[[1]][newSamp,k])
}

par(mfrow=c(3,4),mar=c(2,2,2,2))
for(k in 1:11){
  plot(density(amcmc.out[[1]][,k]),main=parNames[k])
}

par(mfrow=c(3,4),mar=c(2,2,2,2))
boundsProj<-apply(ProjMat,2,quantile,probs=c(0.025,0.5,0.975))
apply(rbind(ProjMat,c(1,2,3,4,5,
                      2100,2200,2300,2400,2500)),2,function(x){plot(density(x[-length(x)]),main=x[length(x)])})

save(amcmc.out,ProjMat,file="projections_LHS_11.RData")
load("projections_LHS_11.RData")


dim(amcmc.out[[1]])


# Compare to Particle
if(FALSE){
  
rm(list=ls())
source("../../Official/run/mcmc_source.R")
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Emulation/ElevenPar/")
load("projections_LHS_11.RData")
load("~/work/LeeEtal-PSUICE-3D/calibration/OfficialMismatch/output/mhParameters_6.RData")
load("~/work/LeeEtal-PSUICE-3D/calibration/Official_NoPlio/output/contribution_6.RData")
parMatList<-list()
parMatList[[1]]<-amcmc.out[[1]][90000:100000,]
colnames(parMat)<-parNames
parMatList[[2]]<-t(apply(parMat,1,transformLogBase,log=TRUE))
FinalContributionList<-list()
FinalContributionList[[1]]<-ProjMat[90000:100000,]
FinalContributionList[[2]]<-FinalcontributionMat[,6:10]

pdf(file="Posterior_Eleven.pdf",height = 8.5,width=11.5)
par(mfrow=c(2,3))
for(i in 1:5){
  d1<-density(FinalContributionList[[1]][,i])
  d2<-density(FinalContributionList[[2]][,i])
plot(d1,col="red",ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),
     main=2000+i*100)
  lines(d2,col="blue")
  if(i==1){
    legend("topright",legend=c("Particle","Emulation"),col=c("blue","red"),
           lty=1,cex=1)
  }
}

par(mfrow=c(3,4))
for(i in 1:11){
  d1<-density(parMatList[[1]][,i])
  d2<-density(parMatList[[2]][,i])
  plot(d1,col="red",ylim=range(d1$y,d2$y),xlim=range(d1$x,d2$x),
       main=parNames[i])
  lines(d2,col="blue")
  if(i==1){
    legend("topright",legend=c("Particle","Emulation"),col=c("blue","red"),
           lty=1,cex=1)
  }
}
dev.off()
}