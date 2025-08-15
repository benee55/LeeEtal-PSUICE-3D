
####################################################################################################
# Intialize
cycle=2 # Cycle <- passed in through PBS file
niter<-15 # Number of MCMC iterations
ind<-145:179
src_name<-"mcmc_source_Tr.R"

# Parallelize
library(snow);library(Rmpi);library(doParallel);library(foreach)
nprocs <- 35
mp_type = "MPI" # PSOCK or MPI
cl <- parallel::makeCluster(nprocs, type=mp_type)
doParallel::registerDoParallel(cl)

foreach::foreach(jobNum=ind,
                 .packages=c('pscl','compiler')) %dopar% {
                   setwd("~/work/LeeEtal-PSUICE-3D/R")
                   source('psuice3d.R')
                   source(paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_Wide/run/",src_name,sep=""))
                   ################################################################################
                   load(paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_Wide/output/rsParameters_",cycle,".RData",sep=""))
                   # MCMC
                   niter.mcmc = niter
                   par.init<-parMat[jobNum,]
                   ##############################
                   load(paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_Wide/output/temperVal_",cycle,".RData",sep=""))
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
                        file=paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_Wide/output/MCMC_",cycle,"_1_",jobNum,".RData",sep=""))
                   ################################################################################
                   rm(list=setdiff(ls(), c("ens","cycle","niter","src_name")))
                 }

# 
# # # ####################################################################################################
# # # ####################################################################################################
# # # # Combine MH- Central Node

source(paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_Wide/run/",src_name,sep=""))
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_Wide/output/")
combineMH(cycle=cycle,ens=ens,stage=1) # Combine MH
combineTotalParticles(cycle=cycle)# combine Total Particles for Covariance Matrix generation(proposal)
