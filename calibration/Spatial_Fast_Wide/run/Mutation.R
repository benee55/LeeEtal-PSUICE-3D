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
stage<-args[3]
src_name<-"mcmc_source_Split.R"
path_dir<-"Spatial_Fast_Wide"
####################################################################################################
source(paste("~/work/LeeEtal-PSUICE-3D/calibration/",path_dir,"/run/",src_name,sep=""))
####################################################################################
# Parallelize
library(snow);library(Rmpi);library(doParallel);library(foreach)
nprocs <- ens
mp_type = "MPI" # PSOCK or MPI
cl <- parallel::makeCluster(nprocs, type=mp_type)
doParallel::registerDoParallel(cl)
####################################################################################

print("Begin Mutation")
rm(list=setdiff(ls(), c("ens","cycle","src_name","path_dir","stage")))
####################################################################################################
# Copy previous file if does not exist 
# Find Missing Files
if(stage!=2){
setwd(paste("~/work/LeeEtal-PSUICE-3D/calibration/",path_dir,"/output",sep=""))
DirFiles<-list.files(pattern = paste("MCMC_",cycle,"_",stage-1,"_",sep=""))
orderNum<-sapply(DirFiles,function(x) as.numeric(strsplit(x,split="_|[/.]")[[1]][4]))
DirFiles<-DirFiles[order(orderNum)]
totFiles<-1:ens
replaceInd<-totFiles[which(!(totFiles%in%orderNum))]# Missing files
# Replace last MCMC file with previous one if any are missing
if(length(replaceInd)>0){
  for(tt in replaceInd){
    file.copy(from=paste("MCMC_",cycle,"_",stage-2,"_",tt,".RData",sep=""), 
              to=paste("MCMC_",cycle,"_",stage-1,"_",tt,".RData",sep=""))
    load(paste("MCMC_",cycle,"_",stage-1,"_",tt,".RData",sep=""))
    amcmc.out[[1]]<-rbind(amcmc.out[[1]][nrow(amcmc.out[[1]]),],amcmc.out[[1]][nrow(amcmc.out[[1]]),])
    amcmc.out[[2]]<-rbind(amcmc.out[[2]][nrow(amcmc.out[[2]]),],amcmc.out[[2]][nrow(amcmc.out[[2]]),])
    amcmc.out[[3]]<-rbind(amcmc.out[[3]][nrow(amcmc.out[[3]]),],amcmc.out[[3]][nrow(amcmc.out[[3]]),])
    amcmc.out[[4]]<-c(amcmc.out[[4]][length(amcmc.out[[4]])],amcmc.out[[4]][length(amcmc.out[[4]])])
    amcmc.out[[5]]<-list(amcmc.out[[5]][[length(amcmc.out[[5]])]],amcmc.out[[5]][[length(amcmc.out[[5]])]])
    amcmc.out[[6]]<-list(amcmc.out[[6]][[length(amcmc.out[[6]])]],amcmc.out[[6]][[length(amcmc.out[[6]])]])
    save(amcmc.out,file=paste("MCMC_",cycle,"_",stage-1,"_",tt,".RData",sep=""))
    
  }
}

# Combine previous iteration 
source(paste("~/work/LeeEtal-PSUICE-3D/calibration/",path_dir,"/run/",src_name,sep=""))
if(stage==3){combineMH(cycle=cycle,ens=ens,stage=1)} # Need to do this for first stage}
setwd(paste("~/work/LeeEtal-PSUICE-3D/calibration/",path_dir,"/output/",sep=""))
combineMH(cycle=cycle,ens=ens,stage=stage-1) # Combine MH for previous stage
combineTotalParticles(cycle=cycle)# combine Total Particles for Covariance Matrix generation(proposal)
}
####################################################################################################
# Metropolis Hastings  - Parallelize
#Parallel Settings
print("Begin MCMC")
foreach::foreach(jobNum=1:ens,
                 .packages=c('compiler')) %dopar% {
                   setwd("~/work/LeeEtal-PSUICE-3D/R")
                   source('psuice3d.R')
                   source(paste("~/work/LeeEtal-PSUICE-3D/calibration/",path_dir,"/run/",src_name,sep=""))
                   # MCMC
                   niter.mcmc = 2 # This is one iteration of MH algorithm
                   load(paste("~/work/LeeEtal-PSUICE-3D/calibration/",path_dir,"/output/temperVal_",cycle,".RData",sep=""))
                   MCMCtemperVal<-temperVal$cumulative
                   temperVal<-temperVal$incremental
                   CovMat<-genPropMat(cycle=cycle,scale=0.3,path_dir=path_dir)
                   ################################################################################
                   if(stage==2){
                     load(paste("~/work/LeeEtal-PSUICE-3D/calibration/",path_dir,"/output/rsParameters_",cycle,".RData",sep=""))
                     par.init<-parMat[jobNum,];names(par.init)<-parNames
                     newlpost<-MCMCtemperVal*(initResultsList[[1]][[jobNum]]/temperVal)+logPrior(par=transformLogBase(par.init,log=TRUE)) 
                     amcmc.out<-list(rbind(par.init,par.init),
                                     rbind(par.init,par.init),
                                     rbind(rep(1,11),rep(1,11)),
                                     rep(newlpost,2),
                                     list(initResultsList[[2]][[jobNum]],initResultsList[[2]][[jobNum]]),
                                     list(initResultsList[[2]][[jobNum]],initResultsList[[2]][[jobNum]]))
                     save(amcmc.out,file=paste("~/work/LeeEtal-PSUICE-3D/calibration/",path_dir,
                                               "/output/MCMC_",cycle,"_",stage-1,"_",jobNum,".RData",sep=""))
                     initResults<-list(newlpost,initResultsList[[2]][[jobNum]])
                     additionalSetting<-TRUE
                   }else{
                     load(paste("~/work/LeeEtal-PSUICE-3D/calibration/",path_dir,
                                "/output/MCMC_",cycle,"_",stage-1,"_",jobNum,".RData",sep=""))
                     par.init<-amcmc.out[[1]][nrow(amcmc.out[[1]]),]
                     initResults<-list(amcmc.out[[4]][length(amcmc.out[[4]])],
                                       amcmc.out[[5]][[length(amcmc.out[[5]])]])
                     additionalSetting<-TRUE
                   }
                   
                   #Run MCMC
                   amcmc.out<-mcmcManual_tempered(iter=niter.mcmc,
                                                  init=par.init,
                                                  propCov=CovMat,
                                                  runDir=paste("/glade/scratch/bslee/Mutation_",cycle,"_",stage,"_",jobNum, sep=""),
                                                  jobNum=jobNum,
                                                  temper=MCMCtemperVal,
                                                  llhdTemper=temperVal,
                                                  initResults=initResults,
                                                  TrueBoundMat=TrueBoundMat,
                                                  additional=additionalSetting)
                   
                   save(amcmc.out,MCMCtemperVal,temperVal,
                        file=paste("~/work/LeeEtal-PSUICE-3D/calibration/",path_dir,
                                   "/output/MCMC_",cycle,"_",stage,"_",jobNum,".RData",sep=""))
                   ################################################################################
                 }

# 
# # # ####################################################################################################
# # # ####################################################################################################
