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

# Load Model 
setwd("~/work/LeeEtal-PSUICE-3D/R/")
source('psuice3d.R')
source("~/work/LeeEtal-PSUICE-3D/calibration/MPITest/run_PF/mcmc_source.R")

#Initial Parameters
ens<-100
parMat<-cbind(apply(boundMat[c(1,3),],2,function(x,ens){runif(ens,min=x[1],max=x[2])},ens=ens),
              rinvgamma(n=ens,shape = var.prior[1],scale=var.prior[2])
)

#Likelihood Schedule
tempSched<-c(0.4,0.3,0.1,0.05,0.05,rep(0.1/10,10))
tempMCMC<-cumsum(tempSched)
save(parMat,tempSched,tempMCMC,file="~/work/LeeEtal-PSUICE-3D/calibration/MPITest/PF_output/InitialParameters.RData")


