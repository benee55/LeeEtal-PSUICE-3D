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
# Arguments
args = as.numeric(commandArgs(trailingOnly=TRUE))
print(args)


####################################################################################################
# Intialize
ens=args[2] # Total number of particles
cycle=args[1] # Cycle <- passed in through PBS file
niter<-args[3] # Number of MCMC iterations
src_name<-"mcmc_source_Tr.R"

####################################################################################################
setwd("~/work/LeeEtal-PSUICE-3D/R")
source('psuice3d.R')
source(paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_NoPlio/run/",src_name,sep=""))
####################################################################################
# Parallelize
library(snow);library(Rmpi);library(doParallel);library(foreach)
nprocs <- ens
mp_type = "MPI" # PSOCK or MPI
cl <- parallel::makeCluster(nprocs, type=mp_type)
doParallel::registerDoParallel(cl)

####################################################################################

####################################################################################################
####################################################################################################
# Importance Sampling - Parallelize

if(cycle==1){
  source("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_NoPlio/run/Initialize.R")  
}else{
  load(paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_NoPlio/output/temperVal_",cycle-1,".RData",sep=""))
  if(temperVal$cumulative>0.98){stop("Stopping Criterion Met")}
  load(paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_NoPlio/output/mhParameters_",cycle-1,".RData",sep=""))
  }

# #Parallel Settings
if(cycle==1){

foreach::foreach(jobNum=1:ens,
                 .packages=c('pscl','compiler')) %dopar% {
                   setwd("~/work/LeeEtal-PSUICE-3D/R")
                   source('~/work/LeeEtal-PSUICE-3D/R/psuice3d.R')
                   source(paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_NoPlio/run/",src_name,sep=""))
                   load(paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_NoPlio/output/mhParameters_",(cycle-1),".RData",sep=""))
                   jobPar<-parMat[jobNum,]
                   llhd_t<-logLlhd_tempered(par=jobPar,
                                            temper=1, # we are tempering this by 1 to get the full likelihood
                                            runDir=paste("/glade/scratch/bslee/run_IS_", jobNum, sep=""))
                   # Save the file
                   save(jobPar,llhd_t,file=paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_NoPlio/output/PF_",cycle,"_",jobNum,".RData",sep=""))}
}else{
  load(paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_NoPlio/output/temperVal_",cycle-1,".RData",sep=""))
  MCMCtemperVal<-temperVal$cumulative
  
  for(jobNum in 1:ens){
    load(paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_NoPlio/output/mhParameters_",(cycle-1),".RData",sep=""))
    jobPar<-parMat[jobNum,]
    llhd_t<-calcPF(cycle=cycle,jobNum=jobNum,llhdTemper=1, # we are tempering this by 1 to get the full likelihood
                   mcmcTemper=MCMCtemperVal,
                   initResults=list(initResultsList[[1]][jobNum],initResultsList[[2]][[jobNum]]))
    # Save the file
    save(jobPar,llhd_t,file=paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_NoPlio/output/PF_",cycle,"_",jobNum,".RData",sep=""))
  }
}

print("Stopped")
rm(list=setdiff(ls(), c("ens","cycle","niter","src_name")))
# ####################################################################################################
# ####################################################################################################
# Combine - Central Node
print("Central")
source(paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_NoPlio/run/",src_name,sep=""))
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_NoPlio/output/")

####################################################################################################
# Combine and Optimize
load(paste("temperVal_",cycle-1,".RData",sep=""))
combineIS(cycle=cycle,ens=ens,cumulTemp=temperVal$cumulative)
print("Central Complete")
rm(list=setdiff(ls(), c("ens","cycle","niter","src_name")))
####################################################################################################

# Metropolis Hastings  - Parallelize
#Parallel Settings



foreach::foreach(jobNum=1:ens,
                 .packages=c('pscl','compiler')) %dopar% {
                  setwd("~/work/LeeEtal-PSUICE-3D/R")
                  source('psuice3d.R')
                   source(paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_NoPlio/run/",src_name,sep=""))
                   ################################################################################
                   load(paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_NoPlio/output/rsParameters_",cycle,".RData",sep=""))
                   # MCMC
                   niter.mcmc = niter
                   par.init<-parMat[jobNum,]
##############################
                   load(paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_NoPlio/output/temperVal_",cycle,".RData",sep=""))
                   MCMCtemperVal<-temperVal$cumulative
                   temperVal<-temperVal$incremental
                   ##############################
                   CovMat<-genPropMat(cycle=cycle,scale=1)   # Note that we use a different function. This finds a good proposal based on the sample cov of particles form current cycle.  
                   
                   initResults<-list(initResultsList[[1]][jobNum],initResultsList[[2]][[jobNum]])
                   set.seed(jobNum*1234*cycle) #set seed
                   amcmc.out<-mcmcManual_tempered(iter=niter.mcmc,
                                                  init=par.init,
                                                  propCov=CovMat,
                                                  runDir=paste("/glade/scratch/bslee/run_MCMC_", jobNum, sep=""),
                                                  jobNum=jobNum,
                                                  temper=MCMCtemperVal,
                                                  llhdTemper=temperVal,
                                                  initResults=initResults,
                                                  TrueBoundMat=TrueBoundMat,
                                                  additional=FALSE)

                   save(amcmc.out,MCMCtemperVal,temperVal,
                        file=paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_NoPlio/output/MCMC_",cycle,"_1_",jobNum,".RData",sep=""))
                   ################################################################################
                   rm(list=setdiff(ls(), c("ens","cycle","niter","src_name")))
                 }

# 
# # # ####################################################################################################
# # # ####################################################################################################
# # # # Combine MH- Central Node

source(paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_NoPlio/run/",src_name,sep=""))
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_NoPlio/output/")
combineMH(cycle=cycle,ens=ens,stage=1) # Combine MH
combineTotalParticles(cycle=cycle)# combine Total Particles for Covariance Matrix generation(proposal)

