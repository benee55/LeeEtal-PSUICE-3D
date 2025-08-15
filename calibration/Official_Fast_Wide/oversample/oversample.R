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

src_name<-"mcmc_source_Tr.R"

####################################################################################################
setwd("~/work/LeeEtal-PSUICE-3D/R")
source('psuice3d.R')
source(paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_Wide/run/",src_name,sep=""))
####################################################################################
# Parallelize
library(snow);library(Rmpi);library(doParallel);library(foreach)
nprocs <- 2015
mp_type = "MPI" # PSOCK or MPI
cl <- parallel::makeCluster(nprocs, type=mp_type)
doParallel::registerDoParallel(cl)


#Initial Parameters
ens=18000 # Total number of particles
parMat<-apply(boundMat[c(1,3),],2,function(x,ens){runif(ens,min=x[1],max=x[2])},ens=ens)
parMat<-t(apply(parMat,1,transformLogBase,log=FALSE))
save(parMat,file="../calibration/Official_Fast_Wide/oversample/oversample.RData")
rm(list=setdiff(ls(), c("ens","src_name")))

# OVersample
foreach::foreach(jobNum=1:ens,
                   .packages=c('pscl','compiler')) %dopar% {
                     setwd("~/work/LeeEtal-PSUICE-3D/R")
                     source('~/work/LeeEtal-PSUICE-3D/R/psuice3d.R')
                     source(paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_Wide/run/",src_name,sep=""))
                     load("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_Wide/oversample/oversample.RData")
                     jobPar<-parMat[jobNum,]
                     llhd_t<-logLlhd_tempered(par=jobPar,
                                              temper=1, # we are tempering this by 1 to get the full likelihood
                                              runDir=paste("/glade/scratch/bslee/run_IS_", jobNum, sep=""))
                     # Save the file
                     save(jobPar,llhd_t,file=paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_Wide/oversample/PF_",1,"_",jobNum,".RData",sep=""))
}

setwd("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_Wide/oversample/")
##################################################################
combineIS<-function(cycle,ens,cumulTemp){
  fileDirLoad<-list.files(pattern = paste("PF_",cycle,sep=""))
  
  orderNum<-sapply(fileDirLoad,function(x) as.numeric(strsplit(x,split="_|[/.]")[[1]][3])) # Need to order it by numerical JobNum
  fileDirLoad<-fileDirLoad[order(orderNum)]
  
  ens<-length(fileDirLoad)
  weightVect<-vector("numeric")
  resultsList<-list()
  # Load Files
  for(i in 1:length(fileDirLoad)){
    load(fileDirLoad[i])
    resultsList[[i]]<-llhd_t[[2]]
    if(i==1){
      k<-length(jobPar)
      parWeightMat<-matrix(NA,nrow=ens,ncol=k)
      parWeightMat[1,]<-jobPar
      contributionMat<-matrix(NA,nrow=ens,ncol=12)
      if(length(llhd_t[[2]])==1){
        contributionMat[i,]<-NA
      }else{
        contributionMat[i,]<-c(llhd_t[[2]][[2]][1:3,3], #Plio,LIG and LGM SLE
                               llhd_t[[2]][[2]][4,], # Modern - Vol, Area, SLE
                               llhd_t[[2]][[2]][5:10,3]) #2100-2500 SLE
      }
      
      
      
    }else{
      parWeightMat[i,]<-jobPar
      if(length(llhd_t[[2]])==1){
        contributionMat[i,]<-NA
      }else{
        contributionMat[i,]<-c(llhd_t[[2]][[2]][1:3,3],
                               llhd_t[[2]][[2]][4,],
                               llhd_t[[2]][[2]][5:10,3])
        
      }
      
      
    }
    
    weightVect[i]<-llhd_t[[1]]
  }
  
  #Optimize
  optimList<-optimizeWeights(weightVect=weightVect,cumulTemp=cumulTemp,ens=ens)
  temperVal<-list();
  temperVal$cumulative<-cumulTemp+optimList[[1]]
  temperVal$incremental<-optimList[[1]]
  save(temperVal,file=paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_Wide/oversample/temperVal_",cycle,".RData",sep=""))
  weights<-optimList[[2]]$weights
  # Weight 
  reSampleInd<-sample(x=1:ens,size = ens,replace = TRUE,prob = weights)
  # Resample
  parMat<-parWeightMat[reSampleInd,]
  SLRMat<-contributionMat
  contributionMat<-contributionMat[reSampleInd,]
  initResultsList<-list(weightVect[reSampleInd],resultsList[reSampleInd])
  #Transformed COntribution Mat
  FinalcontributionMat<-matrix(NA,nrow=ens,ncol=10)
  sle<-57.554
  FinalcontributionMat[,1]<-sle-contributionMat[,1] # Pliocene
  FinalcontributionMat[,2]<-sle-contributionMat[,2] # LIG
  FinalcontributionMat[,3]<-contributionMat[,6]-contributionMat[,3] # LGM Future
  FinalcontributionMat[,4]<-contributionMat[,4]/1e+15 #Modern Volume
  FinalcontributionMat[,5]<-contributionMat[,5]/1e+12 # Modern Grounded Area
  FinalcontributionMat[,6]<-contributionMat[,6]-contributionMat[,8] #SLR 2100
  FinalcontributionMat[,7]<-contributionMat[,6]-contributionMat[,9] #SLR 2200
  FinalcontributionMat[,8]<-contributionMat[,6]-contributionMat[,10] #SLR 2300
  FinalcontributionMat[,9]<-contributionMat[,6]-contributionMat[,11] #SLR 2400
  FinalcontributionMat[,10]<-contributionMat[,6]-contributionMat[,12] #SLR 2500
  
  # Save final files
  tempSched=NA
  tempMCMC=NA
  save(parMat,tempSched,tempMCMC,parWeightMat,weightVect,weights,reSampleInd,
       SLRMat,contributionMat,SLRMat,initResultsList,FinalcontributionMat,optimList,
       file=paste("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_Wide/oversample/rsParameters_",cycle,".RData",sep=""))
}
##################################################################
combineIS(cycle=1,ens=2015,cumulTemp=0)