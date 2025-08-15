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
load(paste("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/PF_output/mhParameters_",(cycle-1),".RData",sep=""))

# Weighting
jobPar<-parMat[jobNum,]
temperVal<-tempSched[cycle]
llhd_t<-logLlhd_tempered(par=jobPar,
                         obs.targets=obs.targets,
                         obs.err=obs.err,
                         obs.err.modern=obs.err.modern,
                         abs.range=abs.range,
                         temper=temperVal,
                         runDir=paste("/glade/scratch/bslee/run_IS_", jobNum, sep=""),
                         boundMat=boundMat)

# Save the file
save(jobPar,llhd_t,temperVal,tempSched,tempMCMC,
     file=paste("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/PF_output/PF_",cycle,"_",jobNum,".RData",sep=""))