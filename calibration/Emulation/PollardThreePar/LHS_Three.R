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

typSamp<-"Factorial"

parPollard <- c(OCFACMULT =     1.0,    # [.3, 1, 3]
                OCFACMULTASE =  1.0,    # [1, 3, 10]
                CALVNICK =      1.0,    # [.5, 1, 2]
                CRHSHELF =      1.0e-5, # [1.e-7, 1.e-5, 1.e-4]
                TAUASTH =    3000.0,    # [1000, 3000, 5000]
                CALVLIQ =     100.0,    # [0, 100, 150]
                CLIFFVMAX =    12.0e3,  # [0.e3, 3.e3, 12.e3]
                FACEMELTRATE = 10.0,    # [3, 10, 30]
                ENHANCESHEET =  1.0,    # [.1, 1, 10]
                ENHANCESHELF =  0.3,    # [.03, .3, 3]
                crhfac =        1.0     # [.01, 1., 100.]
                )

source("../calibration/Official/run/mcmc_source_Tr.R")
# Generate LHS sample

n.lhs<-nprocs <- 512
set.seed(2018)
modPar<-c(1,6,7)
if(typSamp=="Factorial"){
  foo<-apply(boundMat[,modPar],2,function(x){seq(x[1],x[3],length.out = 8)})
  lhs.quant<-expand.grid(foo[,1],foo[,2],foo[,3])
  parameters.lhs<-matrix(parPollard,nrow=n.lhs,ncol=length(parNames),byrow = TRUE)
  for(i in 1:length(modPar)){
    if(i==1){
      parameters.lhs[,modPar[i]]<-(1*10)^(lhs.quant[,i])    
    }else{
      parameters.lhs[,modPar[i]]<-lhs.quant[,i]
    }
    
  }
}

if(typSamp=="LHS"){
lhs.quant<-maximinLHS(n=n.lhs, k=3, dup=1)

parameters.lhs<-matrix(parPollard,nrow=n.lhs,ncol=length(parNames),byrow = TRUE)
for(i in 1:length(modPar)){
  lhs.quant[,i]<-qunif(lhs.quant[,i], boundMat[1,modPar[i]], boundMat[3,modPar[i]])
  if(i==1){
    parameters.lhs[,modPar[i]]<-(1*10)^(lhs.quant[,i])    
  }else{
    parameters.lhs[,modPar[i]]<-lhs.quant[,i]
  }

  }
}
# Add Pollard Parameters
parameters.lhs<-rbind(parameters.lhs,parPollard)
colnames(parameters.lhs)<-parNames
summary(parameters.lhs)
library(snow);library(Rmpi);library(doParallel);library(foreach)
# #Parallel Settings
mp_type = "MPI" # PSOCK or MPI
cl <- parallel::makeCluster(nprocs+1, type=mp_type)
doParallel::registerDoParallel(cl)

# Obtain more samples
resultsLHS<- foreach::foreach(jobNum=1:(nprocs+1),
                 .packages=c('pscl','compiler')) %dopar% {
                   setwd("~/work/LeeEtal-PSUICE-3D/R")
                   source('psuice3d.R')
                   source("../calibration/Official/run/mcmc_source_Tr.R")
                   # LHS
                   psu3dRun(par=parameters.lhs[jobNum,], runDir=paste("/glade/scratch/bslee/run_LHS_", jobNum, sep=""))
                 }

# 
if(typSamp=="LHS"){
  save(parameters.lhs, resultsLHS ,file="../calibration/Emulation/PollardThreePar/LHSResults.RData")
}

  if(typSamp=="Factorial"){
save(parameters.lhs, resultsLHS ,file="../calibration/Emulation/PollardThreePar/LHSResults_Factorial.RData")
  }