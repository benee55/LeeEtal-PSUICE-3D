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
# Run at Pollard's settings
setwd("~/work/LeeEtal-PSUICE-3D/R")
source('psuice3d.R')
source("../calibration/Official_Fast_Wide/run/mcmc_source_Tr.R")

psu3dRun <- function(par, runDir)
{
  # Pliocene
  plio   <- runIceModel(param=par, runDir=runDir, PACKAGE='plio')
  
  # Last Interglacial Age
  lig    <- runIceModel(param=par, runDir=runDir, PACKAGE='lig')
  
  # LGM and Future
  lgmfut <- runIceModel(param=par, runDir=runDir, PACKAGE='lgmfut')
  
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
    results[[3]]<-lgmfut$mod_mask
    
  }
  
  return (results)
}


#########
breaks<-10
ens=breaks^2
modPar<-c(6,7)

#################
calvliqRange<-seq(1,3,length.out = 10)
cliffvmaxRange<-seq(0,5,length.out = 10)
lhs.quant<-expand.grid(calvliqRange,cliffvmaxRange)
parameters.lhs<-matrix(parPollard,nrow=ens,ncol=length(parNames),byrow = TRUE)
for(i in 1:2){
  parameters.lhs[,modPar[i]]<-baseVect[modPar[i]]*10^(lhs.quant[,i])      
}

colnames(parameters.lhs)<-parNames
summary(parameters.lhs)
library(snow);library(Rmpi);library(doParallel);library(foreach)
# #Parallel Settings
mp_type = "MPI" # PSOCK or MPI
cl <- parallel::makeCluster(ens, type=mp_type)
doParallel::registerDoParallel(cl)

# Obtain more samples
resultsLHS<- foreach::foreach(jobNum=1:ens,
                              .packages=c('pscl','compiler')) %dopar% {
                                setwd("~/work/LeeEtal-PSUICE-3D/R")
                                source('psuice3d.R')
                                psu3dRun(par=parameters.lhs[jobNum,], runDir=paste("/glade/scratch/bslee/run_spatial_", jobNum, sep=""))
                              }

save(parameters.lhs, resultsLHS ,file="../calibration/Official_Fast_Wide/pollardSpatial/spatialGridResults.RData")
