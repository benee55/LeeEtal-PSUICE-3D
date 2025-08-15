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

src_name<-"mcmc_source_Tr.R"

####################################################################################################
setwd("~/work/LeeEtal-PSUICE-3D/R")
source('psuice3d.R')
source(paste("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast_Wide/run/",src_name,sep=""))
####################################################################################
# Parallelize
library(snow);library(Rmpi);library(doParallel);library(foreach)
nprocs <- 2016
mp_type = "MPI" # PSOCK or MPI
cl <- parallel::makeCluster(nprocs, type=mp_type)
doParallel::registerDoParallel(cl)


#Initial Parameters
ens=nprocs # Total number of particles
parMat<-apply(boundMat[c(1,3),],2,function(x,ens){runif(ens,min=x[1],max=x[2])},ens=ens)
parMat<-t(apply(parMat,1,transformLogBase,log=FALSE))
save(parMat,file="../calibration/Spatial_Fast_Wide/oversample/oversample.RData")
rm(list=setdiff(ls(), c("ens","src_name")))

# OVersample
foreach::foreach(jobNum=1:ens,
                   .packages=c('pscl','compiler')) %dopar% {
                     pt<-proc.time()
                     setwd("~/work/LeeEtal-PSUICE-3D/R")
                     source('~/work/LeeEtal-PSUICE-3D/R/psuice3d.R')
                     source(paste("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast_Wide/run/",src_name,sep=""))
                     load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast_Wide/oversample/oversample.RData")
                     jobPar<-parMat[jobNum,]
                     llhd_t<-logLlhd_tempered(par=jobPar,
                                              temper=1, # we are tempering this by 1 to get the full likelihood
                                              runDir=paste("/glade/scratch/bslee/run_IS_", jobNum, sep=""))
                     # Save the file
                     pt<-proc.time()-pt
                     save(jobPar,llhd_t,pt,
                          file=paste("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast_Wide/oversample/PF_",1,"_",jobNum,".RData",sep=""))
}
