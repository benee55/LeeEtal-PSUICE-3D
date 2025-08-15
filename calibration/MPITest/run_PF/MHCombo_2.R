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
cycle=2
setwd("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/PF_output")
source("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/run_PF/mcmc_source.R")
fileDirLoad<-list.files(pattern =  paste("MCMC_",cycle,sep=""))
ens<-length(fileDirLoad)

# Load Files
for(i in 1:length(fileDirLoad)){
  load(fileDirLoad[i])
  if(i==1){
    parMat<-matrix(NA,nrow=ens,ncol=ncol(amcmc.out[[1]]))
    parMat[1,]<-amcmc.out[[1]][nrow(amcmc.out[[1]]),]
    TotalParMat<-amcmc.out[[1]]
    acceptVect<-vector("numeric")
    acceptVect[i]<-accRateFunc(amcmc.out[[1]])
    # contributionMat<-matrix(NA,nrow=ens,ncol=k)
    # contributionMat[1,]<-NA
  }else{
    parMat[i,]<-amcmc.out[[1]][nrow(amcmc.out[[1]]),]
    TotalParMat<-rbind(TotalParMat,amcmc.out[[1]])
    acceptVect[i]<-accRateFunc(amcmc.out[[1]][,1])
  }
}

# Bhattacharrya Distance



#New Covariance Matrix
CovMat<-cov(TotalParMat)*((2.38^2)/ncol(TotalParMat)) # Optimal proposal from Rosenthal et al. (2008)

# Save 
save(TotalParMat,CovMat,
     file=paste("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/PF_output/totalParticles_",cycle,".RData",sep=""))

save(parMat,acceptVect,tempSched,tempMCMC,
     file=paste("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/PF_output/mhParameters_",cycle,".RData",sep=""))