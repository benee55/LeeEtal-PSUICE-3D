# Arguments
args = as.numeric(commandArgs(trailingOnly=TRUE))
print(args)
####################################################################################################
# Intialize
cycle=2 # Cycle <- passed in through PBS file
niter<-15 # Number of MCMC iterations
ind<-144:179
# setwd("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_Wide/output/")
# fileDirLoad<-list.files(pattern =  paste("MCMC_",cycle,"_",1,"_",sep=""))
# orderNum<-sapply(fileDirLoad,function(x) as.numeric(strsplit(x,split="_|[/.]")[[1]][4])) # need to order it by numerical JobNum
# '%!in%' <- function(x,y)!('%in%'(x,y))
# t<-1:2015
# ind<-which(t%!in%as.numeric(orderNum))

jobNum<-ind[args]
src_name<-"mcmc_source_Tr.R"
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
