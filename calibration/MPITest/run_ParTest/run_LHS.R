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
# add pass in arguments
# Latin Hypercube Design
# Load Model 
source("run_psu.R")

#######################################################################################################
# Draw LHS sample
n.lhs = 1000
load("../calibration/MPITest/run_ParTest/LHS_Sample.RData")

# #Parallel Settings
nprocs <- n.lhs/2
mp_type = "MPI" # PSOCK or MPI
cl <- parallel::makeCluster(nprocs, type=mp_type)
doParallel::registerDoParallel(cl)
foreach::foreach(jobNum=1:n.lhs,
                 .packages=c('pscl','compiler')) %dopar% {
                   source('psuice3d.R')
                   lpost.lhs<-psu3dRun(par=parameters.lhs[jobNum,],runDir=paste("/glade/scratch/bslee/run_LHS_",jobNum, sep=""))
                   # Save the file
                   save(lpost.lhs,parameters.lhs,jobNum,file=paste("../calibration/MPITest/output_ParTest/Results_",jobNum,"_n",n.lhs,"_LHS.RData",sep="")) }




################################
setwd("../calibration/MPITest/run_ParTest")
source("LHS_process.R")





