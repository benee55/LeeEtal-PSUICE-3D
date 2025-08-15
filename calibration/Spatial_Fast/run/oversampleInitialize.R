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
####################################################################################################
# Intialize
ens=16498 # Total number of particles
####################################################################################################
setwd("~/work/LeeEtal-PSUICE-3D/R")
source('psuice3d.R')
source("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/run/mcmc_source_Tr.R")
####################################################################################
# Parallelize
library(snow);library(Rmpi);library(doParallel);library(foreach)
nprocs <- 2015
mp_type = "MPI" # PSOCK or MPI
cl <- parallel::makeCluster(nprocs, type=mp_type)
doParallel::registerDoParallel(cl)

####################################################################################

####################################################################################################
####################################################################################################
# Importance Sampling - Parallelize
parMat<-apply(boundMat[c(1,3),],2,function(x,ens){runif(ens,min=x[1],max=x[2])},ens=ens)
parMat[,logPars[which(logPars!="ENHANCESHELF")]]<-(1*10)^(parMat[,logPars[which(logPars!="ENHANCESHELF")]])
parMat[,logPars[which(logPars=="ENHANCESHELF")]]<- 0.3*10^(parMat[,logPars[which(logPars=="ENHANCESHELF")]])

save(parMat,file="../calibration/Spatial_Fast/output/mhParameters_0B_oversample.RData")
parInd<-(12021+1):(12021+ens)

# #Parallel Settings
foreach::foreach(jobNum=1:ens,
                   .packages=c('compiler')) %dopar% {
                     setwd("~/work/LeeEtal-PSUICE-3D/R")
                     source('~/work/LeeEtal-PSUICE-3D/R/psuice3d.R')
                     source("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/run/mcmc_source_Tr.R")
                     load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/mhParameters_0B_oversample.RData")
                     jobPar<-parMat[jobNum,]
                     llhd_t<-logLlhd_tempered(par=jobPar,
                                              temper=1, # we are tempering this by 1 to get the full likelihood
                                              runDir=paste("/glade/scratch/bslee/run_IS_", parInd[jobNum], sep=""))
                     # Save the file
                     save(jobPar,llhd_t,file=paste("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/PF_1_",parInd[jobNum],".RData",sep=""))
                     }
