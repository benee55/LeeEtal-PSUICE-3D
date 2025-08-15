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
args = commandArgs()
jobNum=as.numeric(args[which(args=="--args")+1])
print(jobNum)
# Load Model 
setwd("~/work/LeeEtal-PSUICE-3D/R/")
source('psuice3d.R')
source("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/run_posterior/mcmc_source.R")

# Add best setting for timing
load("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/run_posterior/lpostVal.RData")

# MCMC
niter.mcmc = 5
par.init<-c(boundMat[2,],1)
step.mcmc =c((boundMat[3,]-boundMat[1,])*.0000001,0.1)

print("Start MCMC")
set.seed(rnorm(1,0,jobNum))

amcmc.out = mcmcManual(iter=niter.mcmc,
                       init=par.init,
                       propCov=diag(step.mcmc),
                       obs.targets=obs.targets, 
                       runDir=paste("/glade/scratch/bslee/run_MCMC", jobNum, sep=""),
                       obs.err=obs.err,
                       obs.err.modern=obs.err.modern,
                       abs.range=abs.range,
                       var.prior=var.prior,
                       boundMat=boundMat)

print("End MCMC - Acceptance Rate:")



save(amcmc.out,file=paste("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/mcmc_output/MCMCTest_",jobNum,".RData",sep=""))

