#Test

# Arguments
args = as.numeric(commandArgs(trailingOnly=TRUE))
print(args)


####################################################################################################
# Intialize
ens=args[2] # Total number of particles
cycle=args[1] # Cycle <- passed in through PBS file
niter<-args[3] # Number of MCMC iterations


#Parallel Settings
setwd("~/work/LeeEtal-PSUICE-3D/R")
# Parallelize
library(snow);library(Rmpi);library(doParallel);library(foreach)
# #Parallel Settings
nprocs <- ens
mp_type = "MPI" # PSOCK or MPI
cl <- parallel::makeCluster(nprocs, type=mp_type)
doParallel::registerDoParallel(cl)


foreach::foreach(jobNum=1:ens,
                 .packages=c('pscl','compiler')) %dopar% {
                   source('psuice3d.R')
                   source("~/work/LeeEtal-PSUICE-3D/calibration/Official/run/mcmc_source.R")
                   ################################################################################
                   load(paste("~/work/LeeEtal-PSUICE-3D/calibration/Official/output/rsParameters_",cycle,".RData",sep=""))
                   # MCMC
                   niter.mcmc = niter
                   par.init<-parMat[jobNum,]
                   MCMCtemperVal<-tempMCMC[cycle]
                   temperVal<-tempSched[cycle]
                   CovMat<-genPropMat(cycle)
                   initResults<-list(initResultsList[[1]][jobNum],initResultsList[[2]][[jobNum]])
                   set.seed(jobNum*1234*cycle) #set seed
                   amcmc.out<-mcmcManual_tempered(iter=niter.mcmc,
                                                  init=par.init,
                                                  propCov=CovMat,
                                                  runDir=paste("/glade/scratch/bslee/run_TS_", jobNum, sep=""),
                                                  jobNum=jobNum,
                                                  temper=MCMCtemperVal,
                                                  llhdTemper=temperVal,
                                                  initResults=initResults)
                   # 
                   # save(amcmc.out,tempSched,tempMCMC,
                   #      file=paste("~/work/LeeEtal-PSUICE-3D/calibration/Official/output/TroubleShoot_",cycle,"_1_",jobNum,".RData",sep=""))
                   ################################################################################
                   save(amcmc.out,initResults,niter.mcmc,par.init,CovMat,jobNum,MCMCtemperVal,temperVal,
                              file=paste("~/work/LeeEtal-PSUICE-3D/calibration/Official/output/TroubleShoot_",cycle,"_1_",jobNum,".RData",sep=""))
                   rm(list=setdiff(ls(), c("ens","cycle","niter")))
                 }


