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
# parameters.lhs <- randomLHS(n.lhs, length(parNames))# Fix varPSU parameter
set.seed(2018)
parameters.lhs<-maximinLHS(n=n.lhs, k=length(parNames), dup=1)# Fix varPSU parameter
# Transform unif(0,1) to the parameter bounds
for (i in 1:(length(parNames))) {parameters.lhs[,i] <- qunif(parameters.lhs[,i], boundMat[1,i], boundMat[3,i])}
colnames(parameters.lhs)<-parNames

parameters.lhs[,logPars[which(logPars!="ENHANCESHELF")]]<-(1*10)^(parameters.lhs[,logPars[which(logPars!="ENHANCESHELF")]])
parameters.lhs[,logPars[which(logPars=="ENHANCESHELF")]]<- (0.3*10)^(parameters.lhs[,logPars[which(logPars=="ENHANCESHELF")]])

save(parameters.lhs,file="../calibration/MPITest/run_ParTest/LHS_Sample.RData")


