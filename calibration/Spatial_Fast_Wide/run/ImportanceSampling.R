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
####################################################################################################
# Arguments
args = as.numeric(commandArgs(trailingOnly=TRUE))
print(args)
# Intialize
ens=args[2] # Total number of particles
cycle=args[1] # Cycle <- passed in through PBS file
niter<-args[3] # Number of MCMC iterations
src_name<-"mcmc_source_Split.R"
path_dir<-"Spatial_Fast_Wide"
####################################################################################################
source(paste("~/work/LeeEtal-PSUICE-3D/calibration/",path_dir,"/run/",src_name,sep=""))
####################################################################################
# Importance Sampling - Parallelize

if(cycle!=1){
  # Update MCMC files to latest stage
  # Copy previous file if does not exist 
  # Find Missing Files
  setwd(paste("~/work/LeeEtal-PSUICE-3D/calibration/",path_dir,"/output",sep=""))
  DirFiles<-list.files(pattern = paste("MCMC_",cycle-1,"_",niter,"_",sep=""))
  orderNum<-sapply(DirFiles,function(x) as.numeric(strsplit(x,split="_|[/.]")[[1]][4]))
  DirFiles<-DirFiles[order(orderNum)]
  totFiles<-1:ens
  replaceInd<-totFiles[which(!(totFiles%in%orderNum))]# Missing files
  # Replace last MCMC file with previous one if any are missing
  if(length(replaceInd)>0){
    for(tt in replaceInd){
      file.copy(from=paste("MCMC_",cycle-1,"_",niter-1,"_",tt,".RData",sep=""), 
                to=paste("MCMC_",cycle-1,"_",niter,"_",tt,".RData",sep=""))
    }
    load(paste("MCMC_",cycle-1,"_",niter,"_",tt,".RData",sep=""))
    amcmc.out[[1]]<-rbind(amcmc.out[[1]][nrow(amcmc.out[[1]]),],amcmc.out[[1]][nrow(amcmc.out[[1]]),])
    amcmc.out[[2]]<-rbind(amcmc.out[[2]][nrow(amcmc.out[[2]]),],amcmc.out[[2]][nrow(amcmc.out[[2]]),])
    amcmc.out[[3]]<-rbind(amcmc.out[[3]][nrow(amcmc.out[[3]]),],amcmc.out[[3]][nrow(amcmc.out[[3]]),])
    amcmc.out[[4]]<-c(amcmc.out[[4]][length(amcmc.out[[4]])],amcmc.out[[4]][length(amcmc.out[[4]])])
    amcmc.out[[5]]<-list(amcmc.out[[5]][[length(amcmc.out[[5]])]],amcmc.out[[5]][[length(amcmc.out[[5]])]])
    amcmc.out[[6]]<-list(amcmc.out[[6]][[length(amcmc.out[[6]])]],amcmc.out[[6]][[length(amcmc.out[[6]])]])
    save(amcmc.out,file=paste("MCMC_",cycle-1,"_",niter,"_",tt,".RData",sep=""))
    
    
  }
  
  # Combine previous iteration 
  # # # # Combine MH- Central Node
  source(paste("~/work/LeeEtal-PSUICE-3D/calibration/",path_dir,"/run/",src_name,sep=""))
  setwd(paste("~/work/LeeEtal-PSUICE-3D/calibration/",path_dir,"/output/",sep=""))
  for(yy in 1:niter){
    combineMH(cycle=cycle-1,ens=ens,stage=yy) # Combine MH
  }
  combineTotalParticles(cycle=cycle-1)# combine Total Particles for Covariance Matrix generation(proposal)
  
  
  ##########CHECK STOPPING CRITERION
  load(paste("~/work/LeeEtal-PSUICE-3D/calibration/",path_dir,"/output/temperVal_",cycle-1,".RData",sep=""))
  if(temperVal$cumulative>0.98){stop("Stopping Criterion Met")}
  
  MCMCtemperVal<-temperVal$cumulative
  load(paste("~/work/LeeEtal-PSUICE-3D/calibration/",path_dir,"/output/mhParameters_",(cycle-1),".RData",sep=""))
  for(jobNum in 1:ens){
    jobPar<-parMat[jobNum,]
    llhd_t<-calcPF(cycle=cycle,par=jobPar,
                   llhdTemper=1, # we are tempering this by 1 to get the full likelihood
                   mcmcTemper=MCMCtemperVal,
                   initResults=list(initResultsList[[1]][jobNum],initResultsList[[2]][[jobNum]]))
    # Save the file
    save(jobPar,llhd_t,file=paste("~/work/LeeEtal-PSUICE-3D/calibration/",path_dir,"/output/PF_",cycle,"_",jobNum,".RData",sep=""))
  }
  
  print("Stopped")
  rm(list=setdiff(ls(), c("ens","cycle","niter","src_name","path_dir")))
  
  # ####################################################################################################
  # ####################################################################################################
  # Combine - Central Node
  print("Central")
  source(paste("~/work/LeeEtal-PSUICE-3D/calibration/",path_dir,"/run/",src_name,sep=""))
  setwd(paste("~/work/LeeEtal-PSUICE-3D/calibration/",path_dir,"/output/",sep=""))
  
  ####################################################################################################
  # Combine and Optimize
  load(paste("temperVal_",cycle-1,".RData",sep=""))
  combineIS(cycle=cycle,ens=ens,cumulTemp=temperVal$cumulative)
}

print("Central Complete")
rm(list=setdiff(ls(), c("ens","cycle","niter","src_name","path_dir")))
####################################################################################################

# # # ####################################################################################################
# # # ####################################################################################################
