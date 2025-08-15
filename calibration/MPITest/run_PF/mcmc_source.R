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
             "crhfac",
             "VarPSU")

boundMat<-matrix(c(.3, 1, 3, #
                   1, 3, 10, #
                   .5, 1, 2, #
                   1.e-7, 1.e-5, 1.e-4,#
                   1000, 3000, 5000,#
                   0, 100, 150,#
                   0.e3, 3.e3, 12.e3,#
                   3, 10, 30,#
                   .1, 1, 10,#
                   .03, .3, 3,#
                   .01, 1., 100),#
                 nrow=3,ncol=length(parNames)-1,byrow = FALSE)
rownames(boundMat)<-c("lower","expert","upper")  
colnames(boundMat)<-parNames[-12]
alpha.var = 1     # alpha parameter for inverse gamma for var (E[x]=beta/(alpha-1))
beta.var = 1      # beta parameter for inverse gamma for var (uncertainty parameter)
var.prior = c(alpha.var,beta.var)# Log prior for Variance Parameter

#Pollard Suggestion to Pliocene 5-10m and 15-25
upper.wind = c(5,7.4, -6.9) # WIndow 1 from pollard, Window 2 from DeConto and Pollard 2016, Windows 3 from Kelsey, 
lower.wind = c(10,3.6, -15.8)
windows = matrix(c(lower.wind, upper.wind), nrow = length(upper.wind), ncol=2)
obs.targets = (windows[,2]+windows[,1])*.5    # middle of window = obs to compare model to
obs.err = (windows[,2]-windows[,1])*.5       # half-width of window = uncertainty
obs.err=0.5*obs.err                           # assume all windows are 2*stdErr 
# Obs.err is the Standard deviation

# Modern 
obs.targets[4]<-26.54e15 # Absolute Constraints
obs.err.modern = (0.1*obs.targets[4]) # 2sigma= 10% of the absolute volume
obs.err.modern = 0.5*obs.err.modern # assume all windows are 2*stdErr(sigma)
abs.range=(0.1*obs.targets[4]) # 2sigma= 10% of the absolute volume
# Obs.err is the Standard deviation

# Functions

# Log Prior
logPrior<-function(par,var.prior,boundMat){
  logPrior<-sum(dunif(x=par[1:11],min = boundMat[1,],max = boundMat[3,],log=TRUE),
                dinvgamma(x=par[12],shape = var.prior[1],scale = var.prior[2],log=TRUE))
  return(logPrior)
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
  {
    # likelihood is zero  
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
logLlhd<-function(par,obs.targets, obs.err,obs.err.modern,abs.range,results){
  
  var.psu3D<-par[12]
  if(var.psu3D<=0 | any(results[[1]]==-1)){llhd<--Inf}
  else{
    # Model Output
    mod.output<-c(results[[2]][1,3], # Pliocene
                  results[[2]][2,3], # LIG
                  results[[2]][3,3], # LGM
                  results[[2]][4,1]) # Modern
    
    # Residuals
    resid=obs.targets-mod.output
    llhd<-sum(dnorm(x=resid[1:3],mean=0,sd=sqrt(var.psu3D+obs.err^2),log=TRUE),
              dtnorm(x=resid[4], mean=0,sd=obs.err.modern,
                     lower=-Inf, upper=Inf, log=TRUE))
  }
  return(llhd)
}

#2. Log Likelihood
logLlhd_tempered<-function(par,obs.targets, obs.err,obs.err.modern,abs.range,temper,runDir,boundMat){
  
  if(any(par[1:11]<boundMat[1,]) | any(par[1:11]>boundMat[3,]) | par[12]<0) {
    llhd<- -Inf
    results<-NA
  }else{
    var.psu3D<-par[12]
    results<-psu3dRun(par, runDir)
    
  if(any(results[[1]]==-1)){
    llhd<--Inf
  }else{
    # Model Output
    mod.output<-c(results[[2]][1,3], # Pliocene
                  results[[2]][2,3], # LIG
                  results[[2]][3,3], # LGM
                  results[[2]][4,1]) # Modern
    
    # Residuals
    resid=obs.targets-mod.output
    llhd<-temper*sum(dnorm(x=resid[1:3],mean=0,sd=sqrt(var.psu3D+obs.err^2),log=TRUE),
                     dtnorm(x=resid[4], mean=0,sd=obs.err.modern,
                            lower=-Inf, upper=Inf, log=TRUE))
  }}
  return(list(llhd,results))
}

#3. Log Posterior

logPost<-function(par,runDir,obs.targets, obs.err,obs.err.modern,
                  abs.range,var.prior,boundMat){
  
  if(any(par[1:11]<boundMat[1,]) | any(par[1:11]>boundMat[3,]) | par[12]<0) {
    lPost<- -Inf
    results<-NA
  }else{
    lPrior<-logPrior(par,var.prior,boundMat)
    results<-psu3dRun(par, runDir)
    if(length(results)==1){
      lPost<--Inf}else{
        llhd<-logLlhd(par=par,obs.targets=obs.targets, obs.err=obs.err,obs.err.modern=obs.err.modern,abs.range=abs.range,results=results)
        lPost<-lPrior+llhd
        
      }
  }
  
  return(list(lPost,results))
}


#3. Log Posterior Tempered

logPost_tempered<-function(par,runDir,obs.targets, obs.err,obs.err.modern,
                           abs.range,var.prior,boundMat,temper){
  
  if(any(par[1:11]<boundMat[1,]) | any(par[1:11]>boundMat[3,]) | par[12]<0) {
    lPost<- -Inf
    results<-NA
  }else{
    lPrior<-logPrior(par,var.prior,boundMat)
    results<-psu3dRun(par, runDir)
    if(length(results)==1){
      lPost<--Inf}else{
        llhd<-temper*logLlhd(par=par,obs.targets=obs.targets, obs.err=obs.err,obs.err.modern=obs.err.modern,abs.range=abs.range,results=results)
        lPost<-lPrior+llhd
        
      }
  }
  
  return(list(lPost,results))
}

#######################################################################################################
# 
mcmcManual<-function(iter,
                     init,
                     propCov,
                     obs.targets,
                     runDir,
                     jobNum,
                     obs.err,
                     obs.err.modern,
                     abs.range,
                     var.prior,
                     boundMat){
  
  # Intialize containers
  parMat<-matrix(NA,nrow=iter,ncol=length(init))
  parMat[1,]<-init
  candMat<-matrix(NA,nrow=iter,ncol=length(init))
  candMat[1,]<-init
  alphaMat<-matrix(NA,nrow=iter,ncol=length(init))
  alphaMat[1,]<-1
  
  # Run Model first
  initResults<-logPost(par=parMat[1,],
                       runDir=runDir,
                       obs.targets=obs.targets, 
                       obs.err=obs.err,
                       obs.err.modern=obs.err.modern,
                       abs.range=abs.range,
                       var.prior=var.prior,
                       boundMat=boundMat)
  lpost<-vector("numeric");lpost[1]<-initResults[[1]]
  resultsList<-list();resultsList[[1]]<-initResults[[2]]
  
  #Begin MCMC
  for(i in 2:iter){
    candMat[i,]<-rmvnorm(n = 1,mean = parMat[i-1,],sigma = propCov)
    
    # Run PSU3D-ICE 
    curResults<-logPost(par=candMat[i,],
                        runDir=runDir,
                        obs.targets=obs.targets, 
                        obs.err=obs.err,
                        obs.err.modern=obs.err.modern,
                        abs.range=abs.range,
                        var.prior=var.prior,
                        boundMat=boundMat)
    alpha<-curResults[[1]]-lpost[i-1]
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



########################################################################################

mcmcManual_tempered<-function(iter,
                              init,
                              propCov,
                              obs.targets,
                              runDir,
                              jobNum,
                              obs.err,
                              obs.err.modern,
                              abs.range,
                              var.prior,
                              boundMat,
                              temper){
  
  # Intialize containers
  parMat<-matrix(NA,nrow=iter,ncol=length(init))
  parMat[1,]<-init
  candMat<-matrix(NA,nrow=iter,ncol=length(init))
  candMat[1,]<-init
  alphaMat<-matrix(NA,nrow=iter,ncol=length(init))
  alphaMat[1,]<-1
  
  # Run Model first
  initResults<-logPost_tempered(par=parMat[1,],
                                runDir=runDir,
                                obs.targets=obs.targets, 
                                obs.err=obs.err,
                                obs.err.modern=obs.err.modern,
                                abs.range=abs.range,
                                var.prior=var.prior,
                                boundMat=boundMat,
                                temper=temper)
  lpost<-vector("numeric");lpost[1]<-initResults[[1]]
  resultsList<-list();resultsList[[1]]<-initResults[[2]]
  
  #Begin MCMC
  for(i in 2:iter){
    candMat[i,]<-rmvnorm(n = 1,mean = parMat[i-1,],sigma = propCov)
    
    # Run PSU3D-ICE 
    curResults<-logPost_tempered(par=candMat[i,],
                                 runDir=runDir,
                                 obs.targets=obs.targets, 
                                 obs.err=obs.err,
                                 obs.err.modern=obs.err.modern,
                                 abs.range=abs.range,
                                 var.prior=var.prior,
                                 boundMat=boundMat,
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


########################################################################
# Function to generate covariance matrix


########################################################################
# Function to evaluate Battacharrya Distance 

########################################################################
# Function to generate covariance matrix


