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
cycle=2

# Load Model 
setwd("~/work/LeeEtal-PSUICE-3D/R/")
source('psuice3d.R')
source("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/run_PF/mcmc_source.R")
load(paste("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/PF_output/rsParameters_",cycle,".RData",sep=""))

# Covariance Matrix
CovMat<-cov(parMat)*((2.38^2)/ncol(parMat)) # Optimal proposal from Rosenthal et al. (2008)
# MCMC
niter.mcmc = 50
par.init<-parMat[jobNum,]
MCMCtemperVal<-tempMCMC[cycle]

print("Start MCMC")
set.seed(jobNum*1234)
amcmc.out<-mcmcManual_tempered(iter=niter.mcmc,
                                         init=par.init,
                                         propCov=CovMat,
                                         obs.targets=obs.targets, 
                                         runDir=paste("/glade/scratch/bslee/run_MCMC_", jobNum, sep=""),
                                         jobNum=jobNum,
                                         obs.err=obs.err,
                                         obs.err.modern=obs.err.modern,
                                         abs.range=abs.range,
                                         var.prior=var.prior,
                                         boundMat=boundMat,
                                         temper=MCMCtemperVal)


print("End MCMC - Acceptance Rate:")



save(amcmc.out,tempSched,tempMCMC,CovMat,
     file=paste("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/PF_output/MCMC_",cycle,"_",jobNum,".RData",sep=""))

