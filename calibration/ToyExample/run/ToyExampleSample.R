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


#1. Run the Models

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
    results[[4]]<-lgmfut$obs_mask
    
  }
  
  return (results)
}

# Use Midpoints
trueParameter<-c(OCFACMULT =     10^0,    # [-0.5 , 0 , 0.5] Log_10
              OCFACMULTASE =  10^0.5,    # [0 , 0.5 , 1] Log_10
              CALVNICK =      1.0,    # [0 , 1 , 2] 
              CRHSHELF =      10^(-5.5), # [-7 , -5.5 , -4] Log_10
              TAUASTH =    3000.0,    # [1000 , 3000 , 5000]
              CALVLIQ =     100.0,    # [0 , 100 , 200]
              CLIFFVMAX =    6000.0,  # [0 , 6000 , 12000]
              FACEMELTRATE = 10.0,    # [0 , 10 , 20]
              ENHANCESHEET =  10^0,    # [-1 , 0 , 1] Log_10
              ENHANCESHELF =  0.3*10^0,    # [-1 , 0 , 1] Log_10/0.3
              crhfac =        10^0     # [-2 , 0 , 2]
)

llhdPollard <-psu3dRun(par=trueParameter,runDir="/glade/scratch/bslee/run_ToySample/")


outputToResults<-function(x){
  names(x[[1]]) <- c("plio", "lig", "mod")
  colnames(x[[2]]) <- c("total", "grounded", "sle")
  rownames(x[[2]]) <- c("plio", "lig", "lgm", "mod", "obs", as.character(seq(2100, 2500, by=100)))
  sle<-57.554
  output<-c(sle-x[[2]]["plio", "sle"],
            
            sle-x[[2]]["lig",  "sle"],
            
            x[[2]]["mod", "sle"]
            - x[[2]]["lgm", "sle"],
            
            x[[2]]["mod", "total"]/1e+15,
            
            x[[2]]["mod", "grounded"]/1e+12,
            
            x[[2]]["mod", "sle"]
            - x[[2]]["2100", "sle"],
            
            x[[2]]["mod", "sle"]
            - x[[2]]["2200", "sle"],
            
            x[[2]]["mod", "sle"]
            - x[[2]]["2300", "sle"],
            
            x[[2]]["mod", "sle"]
            - x[[2]]["2400", "sle"],
            
            x[[2]]["mod", "sle"]
            - x[[2]]["2500", "sle"])
  
  return(output)
}

toySample<-outputToResults(llhdPollard)
names(toySample)<-c("plio","lig","lgm","modTotVol","modTotArea",
                    "proj2100","proj2200","proj2300","proj2400","proj2500")
save(trueParameter, llhdPollard ,toySample,file="~/work/LeeEtal-PSUICE-3D/calibration/ToyExample/output/ToyResults.RData")
