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
setwd("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/PF_output")
cycle=2
fileDirLoad<-list.files(pattern = paste("PF_",cycle,sep=""))
ens<-length(fileDirLoad)
weightVect<-vector("numeric")

# Load Files
for(i in 1:length(fileDirLoad)){
  load(fileDirLoad[i])
  if(i==1){
    k<-length(jobPar)
    parWeightMat<-matrix(NA,nrow=ens,ncol=k)
    parWeightMat[1,]<-jobPar
  }else{
    parWeightMat[i,]<-jobPar
  }
  
  weightVect[i]<-llhd_t[[1]]
}

# Weight 
weights<-exp(weightVect-max(weightVect))
weights<-weights/sum(weights)
reSampleInd<-sample(x=1:ens,size = ens,replace = TRUE,prob = weights)
# Resample
parMat<-parWeightMat[reSampleInd,]

# Save 
save(parMat,tempSched,tempMCMC,parWeightMat,weightVect,weights,reSampleInd,
     file=paste("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/PF_output/rsParameters_",cycle,".RData",sep=""))