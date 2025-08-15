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
src<-args[4]
if(src==0){
  src_name<-"mcmc_source_NoTr.R"
}else{
  src_name<-"mcmc_source_Tr.R"
  }
##############################################################################


# Check Bhattacharrya Distance and evaluate whether we have met the stopping criterion
if(cycle!=1){
  # Check if stopping criterion met in the cycle before previous cycle
  if(file.exists(paste("~/work/LeeEtal-PSUICE-3D/calibration/OfficialMismatch/output/sampBD_",(cycle-1),".RData",sep=""))){
    print("Proceed to Stopping Criterion Calculation")
    #Begin Stopping Criterion calculation
    load("~/work/LeeEtal-PSUICE-3D/calibration/OfficialMismatch/output/Empirical_BD.RData")
    load(paste("~/work/LeeEtal-PSUICE-3D/calibration/OfficialMismatch/output/sampBD_",(cycle-1),".RData",sep=""))
    # Bhattacharrya distance under threshold + assimilated 95% of posterior
    if(sampbd<bdMCRange[3] & tempMCMC[cycle-1]>=0.95){ 
      stop(paste("Met Stopping Criterion: bd=",round(sampbd,4),
                 " vs. threshold=",round(bdMCRange[3],4),sep="")) # Stopping Criterion Met
    }else{
      print(paste("DID NOT MEET Stopping Criterion: bd=",round(sampbd,4),
                  " vs. threshold=",round(bdMCRange[3],4),sep="")) # Stopping Criterion NOT Met
    }
    
  }else{# End if we have met stopping criterion in previous cycle
    stop("Stopping Criterion achieved in previous cycle") 
  }
  
  
}
####################################################################################################
setwd("~/work/LeeEtal-PSUICE-3D/R")
source('psuice3d.R')
source(paste("~/work/LeeEtal-PSUICE-3D/calibration/OfficialMismatch/run/",src_name,sep=""))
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
  source("~/work/LeeEtal-PSUICE-3D/calibration/OfficialMismatch/run/Initialize.R")  
}else{
  load(paste("~/work/LeeEtal-PSUICE-3D/calibration/OfficialMismatch/output/mhParameters_",cycle-1,".RData",sep=""))
  }

# #Parallel Settings
if(cycle==1){

foreach::foreach(jobNum=1:ens,
                 .packages=c('pscl','compiler')) %dopar% {
                   setwd("~/work/LeeEtal-PSUICE-3D/R")
                   source('~/work/LeeEtal-PSUICE-3D/R/psuice3d.R')
                   source(paste("~/work/LeeEtal-PSUICE-3D/calibration/OfficialMismatch/run/",src_name,sep=""))
                   load(paste("~/work/LeeEtal-PSUICE-3D/calibration/OfficialMismatch/output/mhParameters_",(cycle-1),".RData",sep=""))
                   jobPar<-parMat[jobNum,]
                   temperVal<-tempSched[cycle]
                   llhd_t<-logLlhd_tempered(par=jobPar,
                                            temper=temperVal,
                                            runDir=paste("/glade/scratch/bslee/run_IS_", jobNum, sep=""))
                   # Save the file
                   save(jobPar,llhd_t,temperVal,tempSched,tempMCMC,
                        file=paste("~/work/LeeEtal-PSUICE-3D/calibration/OfficialMismatch/output/PF_",cycle,"_",jobNum,".RData",sep=""))}
}else{
  for(jobNum in 1:ens){
    load(paste("~/work/LeeEtal-PSUICE-3D/calibration/OfficialMismatch/output/mhParameters_",(cycle-1),".RData",sep=""))
    jobPar<-parMat[jobNum,]
    temperVal<-tempSched[cycle]
    ##############################################################################################################
    #Add function to calculate llhd from mhParameters + pull the results
    ##############################################################################################################
    llhd_t<-calcPF(cycle=cycle,jobNum=jobNum,llhdTemper=tempSched,mcmcTemper=tempMCMC,
                   initResults=list(initResultsList[[1]][jobNum],initResultsList[[2]][[jobNum]]))
    # Save the file
    save(jobPar,llhd_t,temperVal,tempSched,tempMCMC,
         file=paste("~/work/LeeEtal-PSUICE-3D/calibration/OfficialMismatch/output/PF_",cycle,"_",jobNum,".RData",sep=""))
  }
}

print("Stopped")
rm(list=setdiff(ls(), c("ens","cycle","niter","src_name","src")))
# ####################################################################################################
# ####################################################################################################
# Combine - Central Node
print("Central")
source(paste("~/work/LeeEtal-PSUICE-3D/calibration/OfficialMismatch/run/",src_name,sep=""))
setwd("~/work/LeeEtal-PSUICE-3D/calibration/OfficialMismatch/output/")
combineIS(cycle=cycle,ens=ens)
print("Central Complete")
rm(list=setdiff(ls(), c("ens","cycle","niter","src_name","src")))

####################################################################################################
####################################################################################################
# Metropolis Hastings  - Parallelize
#Parallel Settings



foreach::foreach(jobNum=1:ens,
                 .packages=c('pscl','compiler')) %dopar% {
                  setwd("~/work/LeeEtal-PSUICE-3D/R")
                  source('psuice3d.R')
                   source(paste("~/work/LeeEtal-PSUICE-3D/calibration/OfficialMismatch/run/",src_name,sep=""))
                   ################################################################################
                   load(paste("~/work/LeeEtal-PSUICE-3D/calibration/OfficialMismatch/output/rsParameters_",cycle,".RData",sep=""))
                   # MCMC
                   niter.mcmc = niter
                   par.init<-parMat[jobNum,]
                   MCMCtemperVal<-tempMCMC[cycle]
                   temperVal<-tempSched[cycle]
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

                   save(amcmc.out,tempSched,tempMCMC,
                        file=paste("~/work/LeeEtal-PSUICE-3D/calibration/OfficialMismatch/output/MCMC_",cycle,"_1_",jobNum,".RData",sep=""))
                   ################################################################################
                   rm(list=setdiff(ls(), c("ens","cycle","niter","src_name","src")))
                 }

# 
# # # ####################################################################################################
# # # ####################################################################################################
# # # # Combine MH- Central Node

source(paste("~/work/LeeEtal-PSUICE-3D/calibration/OfficialMismatch/run/",src_name,sep=""))
setwd("~/work/LeeEtal-PSUICE-3D/calibration/OfficialMismatch/output/")
combineMH(cycle=cycle,ens=ens,stage=1) # Combine MH
combineTotalParticles(cycle=cycle)# combine Total Particles for Covariance Matrix generation(proposal)

if(cycle==1){
# Compare Bhattacharrya Distance
  load(paste("contribution_",cycle,".RData",sep=""))
  dat.current<-FinalcontributionMat[,6]
  load("rsParameters_1.RData")
  dat.previous<-FinalcontributionMat[,6]
}else{
  # Compare Bhattacharrya Distance
  load(paste("contribution_",cycle,".RData",sep=""))
  dat.current<-FinalcontributionMat[,6]
  load(paste("contribution_",cycle-1,".RData",sep=""))
  dat.previous<-FinalcontributionMat[,6]
}
# Calculate BD
sampbd<-battaDistance(dat.current=dat.current,dat.previous=dat.previous,breaks=1000)
save(sampbd, file=paste("sampBD_",cycle,".RData",sep=""))
# In the next iteration, we check the previous BD and compare it to actual BD 
