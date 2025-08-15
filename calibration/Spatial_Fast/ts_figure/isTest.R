# File to extract values
rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output")

usePar<-list.files(pattern="PF_1_")
parMat<-matrix(NA,nrow=length(usePar),ncol=11)
lengthPar<-vector("numeric")
for(i in 1:23203){
  if(i%%1000==0){print(i)}
  load(usePar[i])
  lengthPar[i]<-length(llhd_t[[2]])
  parMat[i,]<-jobPar
}
keepInd<-which(lengthPar==3)
set.seed(2019)
sampleID<-sample(keepInd,size=2015)
save(usePar,parMat,keepInd,sampleID,file="~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/ts_figure/ts_par.RData")

rm(list=ls())
##############Parallelize
setwd("~/work/LeeEtal-PSUICE-3D/R")
source('psuice3d.R')
source("../calibration/Spatial_Fast/run/mcmc_source_Tr.R")
psu3dRun <- function(par, runDir)
{
  # Pliocene
  plio   <- runIceModel(param=par, runDir=paste(runDir,"_plio",sep=""), PACKAGE='plio')
  
  # Last Interglacial Age
  lig    <- runIceModel(param=par, runDir=paste(runDir,"_lig",sep=""), PACKAGE='lig')
  
  # LGM and Future
  lgmfut <- runIceModel(param=par, runDir=paste(runDir,"_lgm",sep=""), PACKAGE='lgmfut')
  
  results <- list()
  if (is.null(lgmfut) || is.null(lig) || is.null(plio)) {
    
    # assign a zero likelihood when the model fails
    results[[1]] <- rep(-1, 3)
    
  } else {
    
    results[[1]] <- c(plio$mod_rms, lig$mod_rms, lgmfut$mod_rms)
    results[[2]] <- rbind(plio$plio,
                          lig$lig,
                          lgmfut$lgm,
                          lgmfut$mod,
                          lgmfut$obs,
                          lgmfut$fut_2100,
                          lgmfut$fut_2200,
                          lgmfut$fut_2300,
                          lgmfut$fut_2400,
                          lgmfut$fut_2500)
    names(results[[1]]) <- c("plio", "lig", "mod")
    colnames(results[[2]]) <- c("total", "grounded", "sle")
    rownames(results[[2]]) <- c("plio", "lig", "lgm", "mod", "obs", as.character(seq(2100, 2500, by=100)))
    # spatial mismatch divided by grounded Ice area
    # results[[3]]<-lgmfut$mod_mask
    
  }
  
  return (results)
}

# #Parallel Settings
library(snow);library(Rmpi);library(doParallel);library(foreach)

ens=(36*56)-1
mp_type = "MPI" # PSOCK or MPI
cl <- parallel::makeCluster(ens, type=mp_type)
doParallel::registerDoParallel(cl)


# rm(initResultsList,acceptVect,tempMCMC,tempSched)
# Obtain more samples
resultsTS<- foreach::foreach(jobNum=1:ens,
                              .packages=c('pscl','compiler')) %dopar% {
                                load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/ts_figure/ts_par.RData")
                                psu3dRun(par=parMat[jobNum,], runDir=paste("/glade/scratch/bslee/ts_", jobNum, sep=""))
                              }


save(resultsTS,file="~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/ts_figure/tsResults.RData")
