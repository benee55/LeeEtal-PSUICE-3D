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
library(mvtnorm);library(tmvtnorm)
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


logPars<-parNames[c(1,2,4,9,10,11)]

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

rownames(TrueBoundMat)<-rownames(boundMat)<-c("lower","expert","upper")  
colnames(TrueBoundMat)<-colnames(boundMat)<-parNames

TrueBoundMat[,logPars[which(logPars!="ENHANCESHELF")]]<-(1*10)^(boundMat[,logPars[which(logPars!="ENHANCESHELF")]])
TrueBoundMat[,logPars[which(logPars=="ENHANCESHELF")]]<- 0.3*10^(boundMat[,logPars[which(logPars=="ENHANCESHELF")]])

##################################################################################################################
baseVect<-rep(NA,11)
logVect<-c(1,2,4,9,10,11)
baseVect[logVect]<-c(10,10,10,10,3,10)
lower.window<-c(5,3.5,-15,24.4,10.8)
upper.window<-c(25,7.5,-5,29.4,13.8)# Pollard said set upper Pliocene bound to be 25m

windows<-matrix(c(lower.window,upper.window),nrow=2,ncol=5,byrow = TRUE)

# Functions

# Log Prior
logPrior<-function(par){
  prior<-sum(dunif(x=par,min=boundMat[1,],max=boundMat[3,],log = TRUE))
  return(prior)
}


#1. Run the Models
psu3dRun <- function(par, runDir)
{
  # Pliocene
  plio   <- runIceModel(param=par, runDir=runDir, PACKAGE='plio')
  
  # Last Interglacial Age
  lig    <- runIceModel(param=par, runDir=runDir, PACKAGE='lig')
  
  # LGM and Future
  lgmfut <- runIceModel(param=par, runDir=runDir, PACKAGE='lgmfut')
  
  results <- list()
  if (is.null(lgmfut) || is.null(lig) || is.null(plio)) {
    
    # assign a zero likelihood when the model fails
    results[[1]] <- rep(-1, 3)
    
  } else {
    
    results[[1]] <- c(plio$mod_rms, lig$mod_rms, lgmfut$mod_rms)
    results[[2]] <- rbind(plio$plio,
                          lig$lig,
                          lgmfut$lgm,
                          lgmfut$mod,
                          lgmfut$obs,
                          lgmfut$fut_2100,
                          lgmfut$fut_2200,
                          lgmfut$fut_2300,
                          lgmfut$fut_2400,
                          lgmfut$fut_2500)
    names(results[[1]]) <- c("plio", "lig", "mod")
    colnames(results[[2]]) <- c("total", "grounded", "sle")
    rownames(results[[2]]) <- c("plio", "lig", "lgm", "mod", "obs", as.character(seq(2100, 2500, by=100)))
  }
  
  return (results)
}


#####Transformed
#2. Log Likelihood
logLlhd_tempered<-function(par,runDir,temper,transform=FALSE){
  sle<-57.554
  names(par)<-parNames
  parEval<-par
  names(par)<-parNames
  parEval<-par
  if(transform==TRUE){ # Tranform if necessary
    parEval[logPars[which(logPars!="ENHANCESHELF")]]<-(1*10)^(parEval[logPars[which(logPars!="ENHANCESHELF")]])
    parEval[logPars[which(logPars=="ENHANCESHELF")]]<- 0.3*10^(parEval[logPars[which(logPars=="ENHANCESHELF")]])
  }else{
    par[logPars[which(logPars!="ENHANCESHELF")]]<-log(par[logPars[which(logPars!="ENHANCESHELF")]],10)
    par[logPars[which(logPars=="ENHANCESHELF")]]<- log((par[logPars[which(logPars=="ENHANCESHELF")]]/0.3),10)
  }
  
  
  if(any(par[1:11]<boundMat[1,]) | any(par[1:11]>boundMat[3,])) {
    llhd<- -Inf
    results<-NA
  }else{
    
    results<-psu3dRun(parEval, runDir)
    
    if(any(results[[1]]==-1)){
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
  return(list(llhd,results))
}




#3. Log Posterior

logPost_tempered<-function(par,runDir,temper){
  
  if(any(par[1:11]<boundMat[1,]) | any(par[1:11]>boundMat[3,])) {
    lPost<- -Inf
    results<-NA
  }else{
    lPrior<-logPrior(par=par)
    llhd_t<-logLlhd_tempered(par=par,temper=temper,runDir=runDir,transform=TRUE)
    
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
                              initResults,
                              TrueBoundMat,
                              additional=FALSE){
  ######
  ######
  names(init)<-parNames
  init[logPars[which(logPars!="ENHANCESHELF")]]<-log(init[logPars[which(logPars!="ENHANCESHELF")]],10)
  init[logPars[which(logPars=="ENHANCESHELF")]]<- log((init[logPars[which(logPars=="ENHANCESHELF")]]/0.3),10)
  # Intialize containers
  parMat<-matrix(NA,nrow=iter,ncol=length(init))
  parMat[1,]<-init
  candMat<-matrix(NA,nrow=iter,ncol=length(init))
  candMat[1,]<-init
  alphaMat<-matrix(NA,nrow=iter,ncol=length(init))
  alphaMat[1,]<-1
  colnames(parMat)<-colnames(candMat)<-colnames(alphaMat)<-parNames
  # Add posterior
  lpost<-vector("numeric");
  if(additional==FALSE){
    lpost[1]<-temper*(initResults[[1]]/llhdTemper)+logPrior(par=init) # Calculate Log Posterior from previous run  - IS step
  }else{
    lpost[1]<-initResults[[1]] # Use log posterior from previous run
  }
  
  # Note that we are doing this (MCMC Weight- Cumulative) x (Prev)/likelihoodweight + Log Prior, where Prev=(Log Likelihood *likelihoodweight)
  resultsList<-list();resultsList[[1]]<-initResults[[2]]
  curResultsList<-list();curResultsList[[1]]<-initResults[[2]]
  #Begin MCMC
  for(i in 2:iter){
    # Propose on the log scale from the mutlivariate truncated normal
    candMat[i,]<-rtmvnorm(n = 1,mean = parMat[i-1,],sigma = propCov,lower = boundMat[1,],upper = boundMat[3,]) 
    # Note how the bounds are the log transformed boundmat
    # Run PSU3D-ICE 
    curResults<-logPost_tempered(par=as.numeric(candMat[i,]),
                                 runDir=runDir,
                                 temper=temper)
    
    ############################################################################################################################
    # account for asymmetric proposal
    # Do some simulations to make sure this working properly
    adj1<-log(pmvnorm(upper= boundMat[3,],lower=boundMat[1,],mean=as.numeric(parMat[i-1,]),sigma=propCov))[1]#previous
    adj2<-log(pmvnorm(upper= boundMat[3,],lower=boundMat[1,],mean=as.numeric(candMat[i,]),sigma=propCov))[1]#current 
    alpha<-min(curResults[[1]]+adj1-lpost[i-1]-adj2,log(1)) # Asymmetric Proposal. Follow Example. Add and subtract constants. 
    #https://journal.r-project.org/archive/2010-1/RJournal_2010-1_Wilhelm+Manjunath.pdf
    ############################################################################################################################
    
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
    
    curResultsList[[i]]<-curResults[[2]]
    
  }
  
  # Transform so it is in the actual scale
  candMat[,logPars[which(logPars!="ENHANCESHELF")]]<-(1*10)^(candMat[,logPars[which(logPars!="ENHANCESHELF")]])
  candMat[,logPars[which(logPars=="ENHANCESHELF")]]<- 0.3*10^(candMat[,logPars[which(logPars=="ENHANCESHELF")]])
  parMat[,logPars[which(logPars!="ENHANCESHELF")]]<-(1*10)^(parMat[,logPars[which(logPars!="ENHANCESHELF")]])
  parMat[,logPars[which(logPars=="ENHANCESHELF")]]<- 0.3*10^(parMat[,logPars[which(logPars=="ENHANCESHELF")]])
  
  return(list(parMat,candMat,alphaMat,lpost,resultsList,curResultsList))
}



accRateFunc<-function(x){
  accRate<-(length(unique(x))-1)/(length(x)-1)
  return(accRate)
}
########################################################################################################
# Turn Full WEights to tempered weights and ESS
fullToESS<-function(fullWeight,tempSeq,showESS=FALSE){
  weights<-fullWeight*tempSeq
  weights<-exp(weights-max(weights))
  weights<-weights/sum(weights)
  ESS<-1/sum((weights^2))
  
  if(showESS==TRUE){
    return(ESS)
  }else{
    return(list(weights=weights,ESS=ESS))
  }
}

#Maximize ESS
maxESS<-function(fullWeight,tempSeq,ens){
  ESS<-fullToESS(fullWeight,tempSeq,showESS=TRUE)
  (ESS-0.5*ens)^2
}
########################################################################################################
optimizeWeights<-function(weightVect,cumulTemp,ens){
  optimTemp<-optimize(f = maxESS,fullWeight=weightVect,
                      ens=ens,interval = c(0.1,1-cumulTemp))
  useTemp<-optimTemp$minimum;
  useESSWeights<-fullToESS(fullWeight = weightVect,tempSeq = useTemp,showESS = FALSE)
  return(list(useTemp,useESSWeights))
}
########################################################################
# Function to calculate weights + resample
combineIS<-function(cycle,ens,cumulTemp){
  fileDirLoad<-list.files(pattern = paste("PF_",cycle,sep=""))
  
  orderNum<-sapply(fileDirLoad,function(x) as.numeric(strsplit(x,split="_|[/.]")[[1]][3])) # Need to order it by numerical JobNum
  fileDirLoad<-fileDirLoad[order(orderNum)]
  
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
        contributionMat[i,]<-NA
      }else{
        contributionMat[i,]<-c(llhd_t[[2]][[2]][1:3,3], #Plio,LIG and LGM SLE
                               llhd_t[[2]][[2]][4,], # Modern - Vol, Area, SLE
                               llhd_t[[2]][[2]][5:10,3]) #2100-2500 SLE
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
  
  #Optimize
  optimList<-optimizeWeights(weightVect=weightVect,cumulTemp=cumulTemp,ens=ens)
  temperVal<-list();
  temperVal$cumulative<-cumulTemp+optimList[[1]]
  temperVal$incremental<-optimList[[1]]
  save(temperVal,file=paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/temperVal_",cycle,".RData",sep=""))
  weights<-optimList[[2]]$weights
  # Weight 
  reSampleInd<-sample(x=1:ens,size = ens,replace = TRUE,prob = weights)
  # Resample
  parMat<-parWeightMat[reSampleInd,]
  SLRMat<-contributionMat
  contributionMat<-contributionMat[reSampleInd,]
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
  tempSched=NA
  tempMCMC=NA
  save(parMat,tempSched,tempMCMC,parWeightMat,weightVect,weights,reSampleInd,
       SLRMat,contributionMat,SLRMat,initResultsList,FinalcontributionMat,optimList,
       file=paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/rsParameters_",cycle,".RData",sep=""))
}
########################################################################

########################################################################
# Function to combine MH output 

combineMH<-function(cycle,ens,stage){
  
  fileDirLoad<-list.files(pattern =  paste("MCMC_",cycle,"_",stage,"_",sep=""))
  ens<-length(fileDirLoad)
  orderNum<-sapply(fileDirLoad,function(x) as.numeric(strsplit(x,split="_|[/.]")[[1]][4])) # need to order it by numerical JobNum
  fileDirLoad<-fileDirLoad[order(orderNum)]
  
  weightVect<-vector("numeric")
  resultsList<-list()
  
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
        load(paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/totalParticles_",cycle,".RData",sep="")) 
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
    resultsList[[i]]<-amcmc.out[[5]][[kMCMC]]
    weightVect[i]<-amcmc.out[[4]][[kMCMC]]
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
  
  #Initial Results for next run
  initResultsList<-list(weightVect,resultsList)
  
  
  # Save 
  # total particles
  save(TotalParMat,
       file=paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/totalParticles_",cycle,".RData",sep=""))
  
  # Final Particles
  tempSched=NA
  tempMCMC=NA
  save(parMat,acceptVect,tempSched,tempMCMC,initResultsList,
       file=paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/mhParameters_",cycle,".RData",sep=""))
  
  # Contribution to SLR
  save(contributionMat,FinalcontributionMat,
       file=paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/contribution_",cycle,".RData",sep=""))
}
########################################################################################################################
# Combine Total Particles Function
combineTotalParticles<-function(cycle){
  
  if(cycle==1){
    load(paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/totalParticles_",cycle,".RData",sep=""))
    masterTotalParticles<-TotalParMat
  }else{
    load("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/totalParticles_1.RData")
    masterTotalParticles<-TotalParMat
    for(i in 2:cycle){# Loop Through all Total particles files
      load(paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/totalParticles_",i,".RData",sep=""))
      masterTotalParticles<-rbind(masterTotalParticles,TotalParMat)  
    }
    
  }
  save(masterTotalParticles,file="~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/masterTotalParticles.RData")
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
genPropMat<-function(cycle,scale){
  load(paste("../calibration/Official_Fast/output/rsParameters_",cycle,".RData",sep=""))
  
  # Covariance Matrix
  if(cycle==1){
    load("../calibration/Official_Fast/output/BeginCovMat_Tr.RData")
    CovMat<-CovMat*scale # Optimal proposal from Rosenthal et al. (2008)
  }else{
    load("../calibration/Official_Fast/output/masterTotalParticles.RData")
    TotalParMat<-rbind(masterTotalParticles,parMat)
    uniqueID<-!duplicated(TotalParMat[,1])
    TotalParMat<-TotalParMat[uniqueID,]
    colnames(TotalParMat)<-parNames
    #####################################################################################################################
    # Transform to generate covariance matrix
    TotalParMat[,logPars[which(logPars!="ENHANCESHELF")]]<-log(TotalParMat[,logPars[which(logPars!="ENHANCESHELF")]],10)
    TotalParMat[,logPars[which(logPars=="ENHANCESHELF")]]<- log((TotalParMat[,logPars[which(logPars=="ENHANCESHELF")]]/0.3),10)
    #####################################################################################################################
    CovMat<-cov(TotalParMat)*((2.38^2)/ncol(TotalParMat))*scale # Optimal proposal from Rosenthal et al. (2008)
  }
  return(CovMat)
}
########################################################################
genPropMat_Additional<-function(cycle,scale){
  # Covariance Matrix
  if(cycle==1){
    load("../calibration/Official_Fast/output/BeginCovMat_Tr.RData")
    CovMat<-CovMat*scale # Optimal proposal from Rosenthal et al. (2008)
  }else{
    load("../calibration/Official_Fast/output/masterTotalParticles.RData")
    TotalParMat<-masterTotalParticles
    uniqueID<-!duplicated(TotalParMat[,1])
    TotalParMat<-TotalParMat[uniqueID,]
    colnames(TotalParMat)<-parNames
    #####################################################################################################################
    #Transform
    TotalParMat[,logPars[which(logPars!="ENHANCESHELF")]]<-log(TotalParMat[,logPars[which(logPars!="ENHANCESHELF")]],10)
    TotalParMat[,logPars[which(logPars=="ENHANCESHELF")]]<- log((TotalParMat[,logPars[which(logPars=="ENHANCESHELF")]]/0.3),10)
    #####################################################################################################################
    CovMat<-cov(TotalParMat)*((2.38^2)/ncol(TotalParMat))*scale # Optimal proposal from Rosenthal et al. (2008)
  }
  return(CovMat)
}

########################################################################
calcPF<-function(cycle,jobNum,llhdTemper,mcmcTemper,initResults){
  par<-parMat[jobNum,]
  ################################################################################################
  names(par)<-parNames
  par[logPars[which(logPars!="ENHANCESHELF")]]<-log(par[logPars[which(logPars!="ENHANCESHELF")]],10)
  par[logPars[which(logPars=="ENHANCESHELF")]]<- log((par[logPars[which(logPars=="ENHANCESHELF")]]/0.3),10)
  ################################################################################################
  lprior<-logPrior(par=par)
  llhd<-((initResults[[1]]-lprior)/mcmcTemper)*llhdTemper
  results<-initResults[[2]]
  return(list(llhd,results))
}


##########################################################################
# Transform 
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
##################################################
# Output to Results
outputToResults<-function(x){
  names(x[[1]]) <- c("plio", "lig", "mod")
  colnames(x[[2]]) <- c("total", "grounded", "sle")
  rownames(x[[2]]) <- c("plio", "lig", "lgm", "mod", "obs", as.character(seq(2100, 2500, by=100)))
  sle<-57.554
  output<-c(sle-x[[2]]["plio", "sle"],
            
            sle-x[[2]]["lig",  "sle"],
            
            x[[2]]["mod", "sle"]
            - x[[2]]["lgm", "sle"],
            
            x[[2]]["mod", "total"]/1e+15,
            
            x[[2]]["mod", "grounded"]/1e+12,
            
            x[[2]]["mod", "sle"]
            - x[[2]]["2100", "sle"],
            
            x[[2]]["mod", "sle"]
            - x[[2]]["2200", "sle"],
            
            x[[2]]["mod", "sle"]
            - x[[2]]["2300", "sle"],
            
            x[[2]]["mod", "sle"]
            - x[[2]]["2400", "sle"],
            
            x[[2]]["mod", "sle"]
            - x[[2]]["2500", "sle"])
  
  return(output)
}


##################################

mcmcESS<-function(iter,
                  init,
                  propCov,
                  runDir,
                  initResults,
                  TrueBoundMat){
  ######
  ######
  names(init)<-parNames
  init[logPars[which(logPars!="ENHANCESHELF")]]<-log(init[logPars[which(logPars!="ENHANCESHELF")]],10)
  init[logPars[which(logPars=="ENHANCESHELF")]]<- log((init[logPars[which(logPars=="ENHANCESHELF")]]/0.3),10)
  # Intialize containers
  parMat<-matrix(NA,nrow=iter,ncol=length(init))
  parMat[1,]<-init
  candMat<-matrix(NA,nrow=iter,ncol=length(init))
  candMat[1,]<-init
  alphaMat<-matrix(NA,nrow=iter,ncol=length(init))
  alphaMat[1,]<-1
  colnames(parMat)<-colnames(candMat)<-colnames(alphaMat)<-parNames
  # Add posterior
  lpost<-vector("numeric");
  lpost[1]<-initResults[[1]] # Use log posterior from previous run
  
  # Note that we are doing this (MCMC Weight- Cumulative) x (Prev)/likelihoodweight + Log Prior, where Prev=(Log Likelihood *likelihoodweight)
  resultsList<-list();resultsList[[1]]<-initResults[[2]]
  curResultsList<-list();curResultsList[[1]]<-initResults[[2]]
  #Begin MCMC
  for(i in 2:iter){
    # Propose on the log scale from the mutlivariate truncated normal
    candMat[i,]<-rtmvnorm(n = 1,mean = parMat[i-1,],sigma = propCov,lower = boundMat[1,],upper = boundMat[3,]) 
    # Note how the bounds are the log transformed boundmat
    # Run PSU3D-ICE 
    curResults<-logPost_tempered(par=as.numeric(candMat[i,]),
                                 runDir=paste(runDir,"_",i,sep=""),
                                 temper=1)
    
    ############################################################################################################################
    # account for asymmetric proposal
    # Do some simulations to make sure this working properly
    adj1<-log(pmvnorm(upper= boundMat[3,],lower=boundMat[1,],mean=as.numeric(parMat[i-1,]),sigma=propCov))[1]#previous
    adj2<-log(pmvnorm(upper= boundMat[3,],lower=boundMat[1,],mean=as.numeric(candMat[i,]),sigma=propCov))[1]#current 
    alpha<-min(curResults[[1]]+adj1-lpost[i-1]-adj2,log(1)) # Asymmetric Proposal. Follow Example. Add and subtract constants. 
    #https://journal.r-project.org/archive/2010-1/RJournal_2010-1_Wilhelm+Manjunath.pdf
    ############################################################################################################################
    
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
    
    curResultsList[[i]]<-curResults[[2]]
    
  }
  
  # Transform so it is in the actual scale
  candMat[,logPars[which(logPars!="ENHANCESHELF")]]<-(1*10)^(candMat[,logPars[which(logPars!="ENHANCESHELF")]])
  candMat[,logPars[which(logPars=="ENHANCESHELF")]]<- 0.3*10^(candMat[,logPars[which(logPars=="ENHANCESHELF")]])
  parMat[,logPars[which(logPars!="ENHANCESHELF")]]<-(1*10)^(parMat[,logPars[which(logPars!="ENHANCESHELF")]])
  parMat[,logPars[which(logPars=="ENHANCESHELF")]]<- 0.3*10^(parMat[,logPars[which(logPars=="ENHANCESHELF")]])
  
  return(list(parMat,candMat,alphaMat,lpost,resultsList,curResultsList))
}


