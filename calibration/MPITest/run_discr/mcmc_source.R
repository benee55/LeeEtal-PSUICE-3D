# # Copyright (C) 2018 Ben S. Lee
#email: skl5261@psu.edu
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.
#
# We remove the variance parameter for the lGM

library(msm);library(invgamma);library(lhs);library(pscl);library(compiler)
library(mvtnorm);
#loadIceModels() # Load the fortran models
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

parPollard<-c(OCFACMULT =     1.0,    # [.3, 1, 3]
              OCFACMULTASE =  1.0,    # [1, 3, 10]
              CALVNICK =      1.0,    # [.5, 1, 2]
              CRHSHELF =      1.0e-5, # [1.e-7, 1.e-5, 1.e-4]
              TAUASTH =    3000.0,    # [1000, 3000, 5000]
              CALVLIQ =     100.0,    # [0, 100, 150]
              CLIFFVMAX =    12.0e3,  # [0.e3, 3.e3, 12.e3]
              FACEMELTRATE = 10.0,    # [3, 10, 30]
              ENHANCESHEET =  1.0,    # [.1, 1, 10]
              ENHANCESHELF =  0.3,    # [.03, .3, 3]
              crhfac =        1.0     # [.01, 1., 100.]
)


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

TrueBoundMat[,logPars[which(logPars!="ENHANCESHELF")]]<-1*10^(boundMat[,logPars[which(logPars!="ENHANCESHELF")]])
TrueBoundMat[,logPars[which(logPars=="ENHANCESHELF")]]<- 0.3*10^(boundMat[,logPars[which(logPars=="ENHANCESHELF")]])

##################################################################################################################
baseVect<-rep(NA,11)
logVect<-c(1,2,4,9,10,11)
baseVect[logVect]<-c(10,10,10,10,3,10)
lower.window<-c(5,3,-20,24.5,10.8)
upper.window<-c(30,8,-4,29.5,13.8)

windows<-matrix(c(lower.window,upper.window),nrow=2,ncol=5,byrow = TRUE)

# Functions
# log uniform density
dlunif<-function(x,lower.unif,upper.unif,base,log){
   if(x<base^lower.unif|x>base^upper.unif){
     d<--Inf
   }else{
     d<-  -log((base^upper.unif)-(base^lower.unif)) - log(x)-log(log(3))
   }
  # Not Log
  if(log!=TRUE){d<-exp(d)}
  
  return(d)
}

# Log Prior
logPrior<-function(par){
  
  priorA<-sum(dunif(x=par[-logVect],min=boundMat[1,-logVect],
                    max=boundMat[3,-logVect],log = TRUE))
  
  priorB<-sum(dlunif(x=par[logVect[1]],lower.unif=boundMat[1,logVect[1]],upper.unif=boundMat[3,logVect[1]],
                     base=baseVect[logVect[1]],log=TRUE),
              dlunif(x=par[logVect[2]],lower.unif=boundMat[1,logVect[2]],upper.unif=boundMat[3,logVect[2]],
                     base=baseVect[logVect[2]],log=TRUE),
              dlunif(x=par[logVect[3]],lower.unif=boundMat[1,logVect[3]],upper.unif=boundMat[3,logVect[3]],
                     base=baseVect[logVect[3]],log=TRUE),
              dlunif(x=par[logVect[4]],lower.unif=boundMat[1,logVect[4]],upper.unif=boundMat[3,logVect[4]],
                     base=baseVect[logVect[4]],log=TRUE),
              dlunif(x=par[logVect[5]],lower.unif=boundMat[1,logVect[5]],upper.unif=boundMat[3,logVect[5]],
                     base=baseVect[logVect[5]],log=TRUE),
              dlunif(x=par[logVect[6]],lower.unif=boundMat[1,logVect[6]],upper.unif=boundMat[3,logVect[6]],
                     base=baseVect[logVect[6]],log=TRUE))
  
  return(priorA+priorB)
}

#1. Run the Models
psu3dRun<-function(par,runDir){
  
  # Pliocene
  plio   <- runIceModel(param = c(
    OCFACMULT =     par[1],    # [.3, 1, 3]
    OCFACMULTASE =  par[2],    # [1, 3, 10]
    CALVNICK =      par[3],    # [.5, 1, 2]
    CRHSHELF =      par[4], # [1.e-7, 1.e-5, 1.e-4]
    TAUASTH =    par[5],    # [1000, 3000, 5000]
    CALVLIQ =     par[6],    # [0, 100, 150]
    CLIFFVMAX =    par[7],  # [0.e3, 3.e3, 12.e3]
    FACEMELTRATE = par[8],    # [3, 10, 30]
    ENHANCESHEET =  par[9],    # [.1, 1, 10]
    ENHANCESHELF =  par[10],    # [.03, .3, 3]
    crhfac =        par[11]     # [.01, 1., 100.]
  ),
  runDir=runDir,
  PACKAGE='plio')
  
  # Last Interglacial Age
  lig    <- runIceModel(param = c(
    OCFACMULT =     par[1],    # [.3, 1, 3]
    OCFACMULTASE =  par[2],    # [1, 3, 10]
    CALVNICK =      par[3],    # [.5, 1, 2]
    CRHSHELF =      par[4], # [1.e-7, 1.e-5, 1.e-4]
    TAUASTH =    par[5],    # [1000, 3000, 5000]
    CALVLIQ =     par[6],    # [0, 100, 150]
    CLIFFVMAX =    par[7],  # [0.e3, 3.e3, 12.e3]
    FACEMELTRATE = par[8],    # [3, 10, 30]
    ENHANCESHEET =  par[9],    # [.1, 1, 10]
    ENHANCESHELF =  par[10],    # [.03, .3, 3]
    crhfac =        par[11]     # [.01, 1., 100.]
  ),
  runDir=runDir,
  PACKAGE='lig')
  
  #LGM and Future
  lgmfut <- runIceModel(param = c(
    OCFACMULT =     par[1],    # [.3, 1, 3]
    OCFACMULTASE =  par[2],    # [1, 3, 10]
    CALVNICK =      par[3],    # [.5, 1, 2]
    CRHSHELF =      par[4], # [1.e-7, 1.e-5, 1.e-4]
    TAUASTH =    par[5],    # [1000, 3000, 5000]
    CALVLIQ =     par[6],    # [0, 100, 150]
    CLIFFVMAX =    par[7],  # [0.e3, 3.e3, 12.e3]
    FACEMELTRATE = par[8],    # [3, 10, 30]
    ENHANCESHEET =  par[9],    # [.1, 1, 10]
    ENHANCESHELF =  par[10],    # [.03, .3, 3]
    crhfac =        par[11]     # [.01, 1., 100.]
  ),
  runDir=runDir,
  PACKAGE='lgmfut')
  
  results<-list()
  if (is.null(lgmfut) || is.null(lig) || is.null(plio))
  { # likelihood is zero  
    results[[1]]<-rep(-1,3)
  }else{
    results[[1]]<-c(plio[[16]],lig[[16]],lgmfut[[16]])
    results[[2]]<-rbind(plio[[2]],
                        lig[[3]],
                        lgmfut[[4]],
                        lgmfut[[5]],
                        lgmfut[[6]],
                        lgmfut[[7]],
                        lgmfut[[8]],
                        lgmfut[[9]],
                        lgmfut[[10]],
                        lgmfut[[11]])
  }
  return(results)
  
}


#2. Log Likelihood
logLlhd_tempered<-function(par,runDir,temper){
  sle<-57.554
  if(any(par[1:11]<TrueBoundMat[1,]) | any(par[1:11]>TrueBoundMat[3,])) {
    llhd<- -Inf
    results<-NA
  }else{
    results<-psu3dRun(par, runDir)
    
    if(any(results[[1]]==-1)){
      llhd<--Inf
    }else{
      output<-c(sle-results[[2]][1,3],
                sle-results[[2]][2,3],
                results[[2]][4,3]-results[[2]][3,3],
                results[[2]][4,1]/1e+15,
                results[[2]][4,2]/1e+12)
      
      # Model Output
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
  return(list(llhd,results))
}


#3. Log Posterior

logPost_tempered<-function(par,runDir,temper){
  
  if(any(par[1:11]<TrueBoundMat[1,]) | any(par[1:11]>TrueBoundMat[3,])) {
    lPost<- -Inf
    results<-NA
  }else{
    lPrior<-logPrior(par=par)
    llhd_t<-logLlhd_tempered(par=par,temper=temper,runDir=runDir)
    
    llhd<-llhd_t[[1]]
    lPost<-lPrior+llhd
    results<-llhd_t[[2]]
  }
  
  return(list(lPost,results))
}

#######################################################################################################
#############################################################################

mcmcManual_tempered<-function(iter,
                              init,
                              propCov,
                              runDir,
                              jobNum,
                              temper,
                              llhdTemper,
                              initResults){
  
  # Intialize containers
  parMat<-matrix(NA,nrow=iter,ncol=length(init))
  parMat[1,]<-init
  candMat<-matrix(NA,nrow=iter,ncol=length(init))
  candMat[1,]<-init
  alphaMat<-matrix(NA,nrow=iter,ncol=length(init))
  alphaMat[1,]<-1
  
  lpost<-vector("numeric");
  lpost[1]<-temper*(initResults[[1]]/llhdTemper)+logPrior(par=init) # Calculate Log Posterior from previous run
  # Note that we are doing this (MCMC Weight- Cumulative) x (Log Likelihood *likelihoodweight)/likelihoodweight + Log Prior
  resultsList<-list();resultsList[[1]]<-initResults[[2]]
  
  #Begin MCMC
  for(i in 2:iter){
    candMat[i,]<-rmvnorm(n = 1,mean = parMat[i-1,],sigma = propCov)
    
    # Run PSU3D-ICE 
    curResults<-logPost_tempered(par=as.numeric(candMat[i,]),
                                 runDir=runDir,
                                 temper=temper)
    alpha<-min(curResults[[1]]-lpost[i-1],log(1))
    alphaMat[i,]<-exp(alpha)
    # Accept/Reject
    if(log(runif(n = 1,min = 0,max = 1))<alpha){
      parMat[i,]<-candMat[i,];
      lpost[i]<-curResults[[1]]
      resultsList[[i]]<-curResults[[2]]
    }else{
      parMat[i,]<-parMat[i-1,]
      lpost[i]<-lpost[i-1]
      resultsList[[i]]<-resultsList[[i-1]]
    }
  }
  
  return(list(parMat,candMat,alphaMat,lpost,resultsList))
}



accRateFunc<-function(x){
  accRate<-(length(unique(x))-1)/(length(x)-1)
  return(accRate)
}
########################################################################
# Function to calculate weights + resample
combineIS<-function(cycle,ens){
  fileDirLoad<-list.files(pattern = paste("PF_",cycle,sep=""))
  ens<-length(fileDirLoad)
  weightVect<-vector("numeric")
  resultsList<-list()
  # Load Files
  for(i in 1:length(fileDirLoad)){
    load(fileDirLoad[i])
    resultsList[[i]]<-llhd_t[[2]]
    if(i==1){
      k<-length(jobPar)
      parWeightMat<-matrix(NA,nrow=ens,ncol=k)
      parWeightMat[1,]<-jobPar
      contributionMat<-matrix(NA,nrow=ens,ncol=12)
      if(length(llhd_t[[2]])==1){
        contributionMat[1,]<-NA
      }else{
        contributionMat[1,]<-c(llhd_t[[2]][[2]][1:3,3],
                               llhd_t[[2]][[2]][4,],
                               llhd_t[[2]][[2]][5:10,3])
      }
      
      
      
    }else{
      parWeightMat[i,]<-jobPar
      if(length(llhd_t[[2]])==1){
        contributionMat[i,]<-NA
      }else{
        contributionMat[i,]<-c(llhd_t[[2]][[2]][1:3,3],
                               llhd_t[[2]][[2]][4,],
                               llhd_t[[2]][[2]][5:10,3])
      }
      
      
    }
    
    weightVect[i]<-llhd_t[[1]]
  }
  
  # Weight 
  weights<-exp(weightVect-max(weightVect))
  weights<-weights/sum(weights)
  reSampleInd<-sample(x=1:ens,size = ens,replace = TRUE,prob = weights)
  # Resample
  parMat<-parWeightMat[reSampleInd,]
  SLRMat<-contributionMat[reSampleInd,]
  initResultsList<-list(weightVect[reSampleInd],resultsList[reSampleInd])
  #Transformed COntribution Mat
  FinalcontributionMat<-matrix(NA,nrow=ens,ncol=10)
  sle<-57.554
  FinalcontributionMat[,1]<-sle-contributionMat[,1] # Pliocene
  FinalcontributionMat[,2]<-sle-contributionMat[,2] # LIG
  FinalcontributionMat[,3]<-contributionMat[,6]-contributionMat[,3] # LGM Future
  FinalcontributionMat[,4]<-contributionMat[,4]/1e+15 #Modern Volume
  FinalcontributionMat[,5]<-contributionMat[,5]/1e+12 # Modern Grounded Area
  FinalcontributionMat[,6]<-contributionMat[,6]-contributionMat[,8] #SLR 2100
  FinalcontributionMat[,7]<-contributionMat[,6]-contributionMat[,9] #SLR 2200
  FinalcontributionMat[,8]<-contributionMat[,6]-contributionMat[,10] #SLR 2300
  FinalcontributionMat[,9]<-contributionMat[,6]-contributionMat[,11] #SLR 2400
  FinalcontributionMat[,10]<-contributionMat[,6]-contributionMat[,12] #SLR 2500
  
  # Save final files
  save(parMat,tempSched,tempMCMC,parWeightMat,weightVect,weights,reSampleInd,contributionMat,SLRMat,initResultsList,FinalcontributionMat,
       file=paste("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/discr_output/rsParameters_",cycle,".RData",sep=""))
}
########################################################################
# Function to combine MH output 

combineMH<-function(cycle,ens,stage){

fileDirLoad<-list.files(pattern =  paste("MCMC_",cycle,"_",stage,"_",sep=""))
ens<-length(fileDirLoad)

# Load Files
for(i in 1:length(fileDirLoad)){
  load(fileDirLoad[i])
  if(i==1){
    parMat<-matrix(NA,nrow=ens,ncol=ncol(amcmc.out[[1]]))
    parMat[1,]<-amcmc.out[[1]][nrow(amcmc.out[[1]]),]
    
    # Total particles
    if(stage==1){ # If first stage create new matrix
      TotalParMat<-amcmc.out[[1]]
    }else{ # just append if later stages
      load(paste("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/discr_output/totalParticles_",cycle,".RData",sep="")) 
      TotalParMat<-rbind(TotalParMat,amcmc.out[[1]])
    }
    
    
    acceptVect<-vector("numeric")
    acceptVect[i]<-accRateFunc(amcmc.out[[1]][,1])
    contributionMat<-matrix(NA,nrow=ens,ncol=12)
    FinalcontributionMat<-matrix(NA,nrow=ens,ncol=10)
    kMCMC<-length(amcmc.out[[5]])
    contributionMat[1,]<-c(amcmc.out[[5]][[kMCMC]][[2]][1:3,3],
                           amcmc.out[[5]][[kMCMC]][[2]][4,],
                           amcmc.out[[5]][[kMCMC]][[2]][5:10,3]
    )
  }else{
    parMat[i,]<-amcmc.out[[1]][nrow(amcmc.out[[1]]),]
    TotalParMat<-rbind(TotalParMat,amcmc.out[[1]])
    acceptVect[i]<-accRateFunc(amcmc.out[[1]][,1])
    kMCMC<-length(amcmc.out[[5]])
    contributionMat[i,]<-c(amcmc.out[[5]][[kMCMC]][[2]][1:3,3],
                           amcmc.out[[5]][[kMCMC]][[2]][4,],
                           amcmc.out[[5]][[kMCMC]][[2]][5:10,3]
    )
  }
}
#Transformed COntribution Mat
sle<-57.554
FinalcontributionMat[,1]<-sle-contributionMat[,1] # Pliocene
FinalcontributionMat[,2]<-sle-contributionMat[,2] # LIG
FinalcontributionMat[,3]<-contributionMat[,6]-contributionMat[,3] # LGM Future
FinalcontributionMat[,4]<-contributionMat[,4]/1e+15 #Modern Volume
FinalcontributionMat[,5]<-contributionMat[,5]/1e+12 # Modern Grounded Area
FinalcontributionMat[,6]<-contributionMat[,6]-contributionMat[,8] #SLR 2100
FinalcontributionMat[,7]<-contributionMat[,6]-contributionMat[,9] #SLR 2200
FinalcontributionMat[,8]<-contributionMat[,6]-contributionMat[,10] #SLR 2300
FinalcontributionMat[,9]<-contributionMat[,6]-contributionMat[,11] #SLR 2400
FinalcontributionMat[,10]<-contributionMat[,6]-contributionMat[,12] #SLR 2500

# Calculate Bhattacharrrya Distance


# Save 
# total particles
save(TotalParMat,
     file=paste("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/discr_output/totalParticles_",cycle,".RData",sep=""))

# Final Particles
save(parMat,acceptVect,tempSched,tempMCMC,
     file=paste("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/discr_output/mhParameters_",cycle,".RData",sep=""))

# Contribution to SLR
save(contributionMat,FinalcontributionMat,
     file=paste("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/discr_output/contribution_",cycle,".RData",sep=""))
}


########################################################################
# Bhattacharryya Distance
# Count Table Function
countTable<-function(x,dat1,dat2){
  d1<-sum(dat1>=x[1]&dat1<x[2],na.rm = TRUE)/length(dat1)
  d2<-sum(dat2>=x[1]&dat2<x[2],na.rm = TRUE)/length(dat2)
  BC<-(sqrt(d1*d2))
}
# Function to evaluate Battacharrya Distance 
battaDistance<-function(dat.current,dat.previous,breaks){
  
  penEnd<-quantile(dat.previous,probs = c(0.005,0.995),na.rm = TRUE)
  partition<-c(-Inf,seq(penEnd[1],penEnd[2],length.out = breaks-2),Inf)
  partitionTable<-rbind(partition[-length(partition)],partition[-1])
  
  sampBD<--log(sum(apply(partitionTable,2,countTable,
                            dat1=dat.previous,
                            dat2=dat.current)))
  return(sampBD)
}
########################################################################
# Function to generate covariance matrix
genPropMat<-function(cycle){
  load(paste("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/discr_output/rsParameters_",cycle,".RData",sep=""))
  
  # Covariance Matrix
  if(cycle==1){
    CovMat<-cov(parMat)*((2.38^2)/ncol(parMat)) # Optimal proposal from Rosenthal et al. (2008)
  }else{
    load(paste("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/discr_output/totalParticles_",cycle-1,".RData",sep=""))
    TotalParMat<-rbind(TotalParMat,parMat)
    CovMat<-cov(TotalParMat)*((2.38^2)/ncol(TotalParMat)) # Optimal proposal from Rosenthal et al. (2008)
  }
   return(CovMat)
}
########################################################################



