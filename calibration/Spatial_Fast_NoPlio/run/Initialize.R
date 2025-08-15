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

setwd("~/work/LeeEtal-PSUICE-3D/R/")

#
temperVal<-list()
temperVal$cumulative<-0
temperVal$incremental<-0
save(temperVal,file=paste("../calibration/",path_dir,"/output/temperVal_0.RData",sep=""))

# Save Bhattacharrya Distance for Exact Case
ens=ens
meanvar<-0.5379547;sdvar<-0.1259628 #Values from the test runs
dat1<-rnorm(ens,mean=meanvar,sd=sdvar)
empirBattaBS<-vector("numeric")
breaks<-200
for(j in 1:1000){
  dat2<-rnorm(ens,mean=meanvar,sd=sdvar)
  empirBattaBS[j]<-battaDistance(dat.current=dat1,dat.previous=dat2,breaks=breaks)
  bdMCRange<-quantile(empirBattaBS,probs = c(0.025,0.5,0.975),na.rm = TRUE)
  }
save(bdMCRange,file=paste("../calibration/",path_dir,"/output/Empirical_BD.RData",sep=""))

##########################################################################################
# Generate the proposal covariance matrix for MCMC - Use previous data
load("../calibration/Spatial_Fast/output/masterTotalParticles.RData")
TotalParMat<-masterTotalParticles
uniqueID<-!duplicated(TotalParMat[,1])
TotalParMat<-TotalParMat[uniqueID,]
colnames(TotalParMat)<-parNames
TotalParMat<-t(apply(TotalParMat,1,transformLogBase,log=TRUE))
CovMat<-cov(TotalParMat)*((2.38^2)/ncol(TotalParMat)) 
save(CovMat,file=paste("../calibration/",path_dir,"/output/BeginCovMat_Tr.RData",sep=""))


#Reuse Oversampling From previous
##############################################
setwd("../calibration/Spatial_Fast/output")
fileDirLoad<-list.files(pattern = "PF_1_")

for(jobNum in 1:length(fileDirLoad)){
  if(jobNum%%200==0){print(jobNum)}
  file.copy(from=fileDirLoad[jobNum],
            to=paste("../../",path_dir,"/output/",fileDirLoad[jobNum],sep=""),overwrite = TRUE)
  load(paste("../../",path_dir,"/output/",fileDirLoad[jobNum],sep=""))
  if(length(llhd_t[[2]])==3){# Remove Pliocene
    llhd_t[[2]][[1]][1]<--1
    llhd_t[[2]][[2]][1,]<-rep(-1,3)
    foo<-logLlhd(llhd_t[[2]])
    llhd_t[[1]]<-foo[[1]] # Update Likelihood
    
  }
  save(jobPar,llhd_t,file=paste("../../",path_dir,"/output/",fileDirLoad[jobNum],sep=""))
}

