
src_name<-"mcmc_source_Tr.R"
cycle=1
setwd("~/work/LeeEtal-PSUICE-3D/R")
source('psuice3d.R')
source(paste("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/run/",src_name,sep=""))
load(paste("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/rsParameters_",cycle,".RData",sep=""))
                   # MCMC
jobNum=1
niter.mcmc = 2
par.init<-parMat[jobNum,]
load(paste("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/temperVal_",cycle,".RData",sep=""))
MCMCtemperVal<-temperVal$cumulative
temperVal<-temperVal$incremental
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
                        file=paste("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/MCMC_",cycle,"_1_",jobNum,".RData",sep=""))
