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
stage<-args[4] # Number of MCMC iterations

setwd("~/work/LeeEtal-PSUICE-3D/R")
source('psuice3d.R')
source("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/run_discr/mcmc_source.R")

########################################################
#Check if we already met the stopping criterion
if(file.exists(paste("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/discr_output/mhParameters_",cycle,".RData",sep=""))){
  # Note that this file exists only if we had not met stopping criterion in the previous cycle
  load(paste("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/discr_output/mhParameters_",cycle,".RData",sep=""))   # If we have not met stopping criterion
}else{
  stop("Stopping Criterion achieved in cycle") # End if we have met stopping criterion in previous cycle
}

#Check if the MCMC samples are above a certain threshold
essThreshold<-ens*(3/4)
essVal<-length(unique(parMat[,1])) #3/4 of n is threshold
print(essVal)
if(essVal>essThreshold & stage>2){ # Have enough samples
  stop("ESS achieved")
}else{
# Obtain more samples


foreach::foreach(jobNum=1:ens,
                 .packages=c('pscl','compiler')) %dopar% {
                   source('psuice3d.R')
                   source("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/run_discr/mcmc_source.R")
                   ################################################################################
                   load(paste("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/discr_output/rsParameters_",cycle,".RData",sep=""))
                   # MCMC
                   niter.mcmc = niter
                   par.init<-parMat[jobNum,]
                   MCMCtemperVal<-tempMCMC[cycle]
                   temperVal<-tempSched[cycle]
                   CovMat<-genPropMat(cycle)
                   initResults<-list(initResultsList[[1]][[jobNum]],initResultsList[[2]][[jobNum]])
                   set.seed(jobNum*1234)
                   amcmc.out<-mcmcManual_tempered(iter=niter.mcmc,
                                                  init=par.init,
                                                  propCov=CovMat,
                                                  runDir=paste("/glade/scratch/bslee/run_MCMC_", jobNum, sep=""),
                                                  jobNum=jobNum,
                                                  temper=MCMCtemperVal,
                                                  llhdTemper=temperVal,
                                                  initResults=initResults)
                   
                   save(amcmc.out,tempSched,tempMCMC,
                        file=paste("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/discr_output/MCMC_",cycle,"_",stage,"_",jobNum,".RData",sep=""))
                   ################################################################################
                   rm(list=setdiff(ls(), c("ens","cycle","niter")))
                 }


# # # ####################################################################################################
# # # ####################################################################################################
# # # # Combine MH- Central Node

source("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/run_discr/mcmc_source.R")
setwd("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/discr_output/")
combineMH(cycle=cycle,ens=ens)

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

}
# In the next iteration, we check the previous BD and compare it to actual BD 