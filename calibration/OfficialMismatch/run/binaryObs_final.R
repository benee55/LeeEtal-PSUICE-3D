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
# Run at Pollard's settings
setwd("~/work/LeeEtal-PSUICE-3D/R")
source('psuice3d.R')
load("~/work/LeeEtal-PSUICE-3D/calibration/Official/output/mhParameters_6.RData")
source("../calibration/OfficialMismatch/run/mcmc_source.R")

# Parallelize
library(snow);library(Rmpi);library(doParallel);library(foreach)
nprocs <- 1007
mp_type = "MPI" # PSOCK or MPI
cl <- parallel::makeCluster(nprocs, type=mp_type)
doParallel::registerDoParallel(cl)

resultsBin<-foreach::foreach(jobNum=1:nprocs,
                 .packages=c('pscl','compiler')) %dopar% {
                   setwd("~/work/LeeEtal-PSUICE-3D/R")
                   source('psuice3d.R')
                   ################################################################################
                   psu3dRun(par=parMat[jobNum,], runDir=paste("/glade/scratch/bslee/run_bin_", jobNum, sep=""))
                 }

save(resultsBin,file="../calibration/OfficialMismatch/output/binObs_final.RData")
