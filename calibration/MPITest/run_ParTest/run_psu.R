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
# Preliminary processing standard for all runs
setwd("~/work/LeeEtal-PSUICE-3D/R/")
source('psuice3d.R')
library(msm);library(invgamma);library(lhs);library(pscl);library(compiler)
library(snow);library(Rmpi);library(doParallel);library(foreach)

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
             "crhfac")

# >       rwrap_param(1) = 1.      ! OCFACMULT     [1.e-.5, 1.e0, 1.e.5]
# >       rwrap_param(2) = 1.      ! OCFACMULTASE  [1.e0, 1.e.5, 1.e1]
# >       rwrap_param(3) = 1.      ! CALVNICK      [0, 1, 2]
# >       rwrap_param(4) = 1.e-5   ! CRHSHELF      [1.e-7, 1.e-5.5, 1.e-4]
# >       rwrap_param(5) = 3000.   ! TAUASTH       [1000, 3000, 5000]
# >       rwrap_param(6) = 100.    ! CALVLIQ       [0, 100, 200]
# >       rwrap_param(7) = 12.e3   ! CLIFFVMAX     [0, 6000, 12000]
# >       rwrap_param(8) = 10.     ! FACEMELTRATE  [0, 10, 20] 
# >       rwrap_param(9) = 1.      ! ENHANCESHEET  [1.e-1, 1.e0, 1.e1]
# >       rwrap_param(10)= .3      ! ENHANCESHELF  [.3e-1, .3e0, .3e1]
# >       rwrap_param(11)= 1.      ! crhfac        [1.e-2, 1.e0, 1.e2]

logPars<-parNames[c(1,2,4,9,10,11)]

boundMat<-TrueBoundMat<-matrix(c(#OCFACMULT
                                 -0.5, 0, 0.5, 
                                 #OCFACMULTASE
                                 0, 0.5, 1, 
                                 #CALVNICK
                                 0, 1, 2, 
                                 #CRHSHELF
                                 -7, -5.5, -4,
                                 #TAUASTH
                                 1000, 3000, 5000,
                                 #CALVLIQ
                                 0, 100, 200,
                                 #CLIFFVMAX
                                 0, 6000, 12000,
                                 #FACEMELTRATE
                                 0, 10, 20,
                                 #ENHANCESHEET
                                 -1, 0, 1,
                                 #ENHANCESHELF
                                 -1,0,1,
                                 #crhfac
                                 -2, 0, 2),
                                 nrow=3,ncol=length(parNames),byrow = FALSE)
rownames(TrueBoundMat)<-rownames(boundMat)<-c("lower","expert","upper")  
colnames(TrueBoundMat)<-colnames(boundMat)<-parNames

# boundMat<-OrigBoundMat<-matrix(c(.3, 1, 3, #
#                    1, 3, 10, #
#                    .5, 1, 2, #
#                    1.e-7, 1.e-5, 1.e-4,#
#                    1000, 3000, 5000,#
#                    0, 100, 150,#
#                    0.e3, 3.e3, 12.e3,#
#                    3, 10, 30,#
#                    .1, 1, 10,#
#                    .03, .3, 3,#
#                    .01, 1., 100),#
#                  nrow=3,ncol=length(parNames),byrow = FALSE)


TrueBoundMat[,logPars[which(logPars!="ENHANCESHELF")]]<-(1*10)^(boundMat[,logPars[which(logPars!="ENHANCESHELF")]])
TrueBoundMat[,logPars[which(logPars=="ENHANCESHELF")]]<- (0.3*10)^(boundMat[,logPars[which(logPars=="ENHANCESHELF")]])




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

parPollard<-c(OCFACMULT =     1.0,    # [.3, 1, 3]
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
