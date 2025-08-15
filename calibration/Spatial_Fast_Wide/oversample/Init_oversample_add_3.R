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
load("../calibration/Spatial_Fast_Wide/oversample/oversample_Add_2.RData")
OrigParMat<-parMat

ens=2015*30 # Total number of particles
parMat<-apply(boundMat[c(1,3),],2,function(x,ens){runif(ens,min=x[1],max=x[2])},ens=ens)
parMat<-t(apply(parMat,1,transformLogBase,log=FALSE))
parMat<-rbind(OrigParMat,parMat)
save(parMat,file="../calibration/Spatial_Fast_Wide/oversample/oversample_Add_3.RData")