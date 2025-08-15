# # Copyright (C) 2018 Ben S. Lee
# email: skl5261@psu.edu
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
# LHS.R
rm(list=ls())

# Latin Hypercube Design
# Load Model 
setwd("~/work/LeeEtal-PSUICE-3D/R/")
source('psuice3d.R')
library(msm);library(invgamma);library(lhs);library(pscl);library(compiler)
#loadIceModels() # Load the fortran models
# Parameter Names
parNames<-c( "OCFACMULT",
             "OCFACMULTASE",
             "CALVNICK",
             "CRHSHELF",
             "TAUASTH",
             "CALVLIQ",
             "CLIFFVMAX",
             "FACEMELTRATE",
             "ENHANCESHEET",
             "ENHANCESHELF",
             "crhfac",
             "VarPSU")

boundMat<-matrix(c(.3, 1, 3, #
                   1, 3, 10, #
                   .5, 1, 2, #
                   1.e-7, 1.e-5, 1.e-4,#
                   1000, 3000, 5000,#
                   0, 100, 150,#
                   0.e3, 3.e3, 12.e3,#
                   3, 10, 30,#
                   .1, 1, 10,#
                   .03, .3, 3,#
                   .01, 1., 100),#
                 nrow=3,ncol=length(parNames)-1,byrow = FALSE)
rownames(boundMat)<-c("lower","expert","upper")  
colnames(boundMat)<-parNames[-12]

# Functions

#1. Run the Models
psu3dRun<-function(par,runDir){
  
  # Pliocene
  plio   <- runIceModel(param = c(
    OCFACMULT =     par[1],    # [.3, 1, 3]
    OCFACMULTASE =  par[2],    # [1, 3, 10]
    CALVNICK =      par[3],    # [.5, 1, 2]
    CRHSHELF =      par[4], # [1.e-7, 1.e-5, 1.e-4]
    TAUASTH =    par[5],    # [1000, 3000, 5000]
    CALVLIQ =     par[6],    # [0, 100, 150]
    CLIFFVMAX =    par[7],  # [0.e3, 3.e3, 12.e3]
    FACEMELTRATE = par[8],    # [3, 10, 30]
    ENHANCESHEET =  par[9],    # [.1, 1, 10]
    ENHANCESHELF =  par[10],    # [.03, .3, 3]
    crhfac =        par[11]     # [.01, 1., 100.]
  ),
  runDir=runDir,
  PACKAGE='plio')
  
  # Last Interglacial Age
  lig    <- runIceModel(param = c(
    OCFACMULT =     par[1],    # [.3, 1, 3]
    OCFACMULTASE =  par[2],    # [1, 3, 10]
    CALVNICK =      par[3],    # [.5, 1, 2]
    CRHSHELF =      par[4], # [1.e-7, 1.e-5, 1.e-4]
    TAUASTH =    par[5],    # [1000, 3000, 5000]
    CALVLIQ =     par[6],    # [0, 100, 150]
    CLIFFVMAX =    par[7],  # [0.e3, 3.e3, 12.e3]
    FACEMELTRATE = par[8],    # [3, 10, 30]
    ENHANCESHEET =  par[9],    # [.1, 1, 10]
    ENHANCESHELF =  par[10],    # [.03, .3, 3]
    crhfac =        par[11]     # [.01, 1., 100.]
  ),
  runDir=runDir,
  PACKAGE='lig')
  
  #LGM and Future
  lgmfut <- runIceModel(param = c(
    OCFACMULT =     par[1],    # [.3, 1, 3]
    OCFACMULTASE =  par[2],    # [1, 3, 10]
    CALVNICK =      par[3],    # [.5, 1, 2]
    CRHSHELF =      par[4], # [1.e-7, 1.e-5, 1.e-4]
    TAUASTH =    par[5],    # [1000, 3000, 5000]
    CALVLIQ =     par[6],    # [0, 100, 150]
    CLIFFVMAX =    par[7],  # [0.e3, 3.e3, 12.e3]
    FACEMELTRATE = par[8],    # [3, 10, 30]
    ENHANCESHEET =  par[9],    # [.1, 1, 10]
    ENHANCESHELF =  par[10],    # [.03, .3, 3]
    crhfac =        par[11]     # [.01, 1., 100.]
  ),
  runDir=runDir,
  PACKAGE='lgmfut')
  
  results<-list()
  if (is.null(lgmfut) || is.null(lig) || is.null(plio))
  {
    # likelihood is zero  
    results[[1]]<-rep(-1,3)
  }else{
  

  results[[1]]<-c(plio[[16]],lig[[16]],lgmfut[[16]])
  results[[2]]<-rbind(plio[[2]],
                      lig[[3]],
                      lgmfut[[4]],
                      lgmfut[[5]],
                      lgmfut[[6]],
                      lgmfut[[7]],
                      lgmfut[[8]],
                      lgmfut[[9]],
                      lgmfut[[10]],
                      lgmfut[[11]])
  }
  return(results)
  
}

#######################################################################################################
# Draw LHS sample
n.lhs = 1000
parameters.lhs <- randomLHS(n.lhs, length(parNames)-1)# Fix varPSU parameter
parameters.lhs<-maximinLHS(n=n.lhs, k=length(parNames)-1, dup=1)# Fix varPSU parameter


# Transform unif(0,1) to the parameter bounds
for (i in 1:(length(parNames)-1)) {
  parameters.lhs[,i] <- qunif(parameters.lhs[,i], boundMat[1,i], boundMat[3,i])
}
parameters.lhs<-cbind(parameters.lhs,1)
colnames(parameters.lhs)<-parNames

# Start Parallelization for this
library(snow)
library(doParallel)
library(foreach)
nprocs <- 35
mp_type = "PSOCK" # PSOCK or MPI
cl <- parallel::makeCluster(nprocs, type=mp_type)
doParallel::registerDoParallel(cl)
# Run Latin Hypercube
lpost.lhs<-foreach::foreach(ens.member=1:n.lhs,
                            .packages=c('msm','invgamma','pscl','compiler','parallel')) %dopar% {
                              
                              psu3dRun(par=parameters.lhs[ens.member,],runDir=paste("../runbenTest", ens.member, sep=""))
                            }

save(lpost.lhs,parameters.lhs,file=paste("../calibration/MPITest/TestRun_results_n",n.lhs,".RData",sep=""))


