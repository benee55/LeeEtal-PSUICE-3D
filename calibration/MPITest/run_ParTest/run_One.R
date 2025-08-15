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
args = commandArgs()
jobNum=as.numeric(args[which(args=="--args")+1])
print(jobNum)
source("run_psu.R")
#######################################################################################################
# Draw LHS sample
n.OAT = 100
parameters.OAT<-matrix(parPollard,nrow=n.OAT,ncol=length(parPollard),byrow = TRUE)
parameters.OAT[,jobNum]<-(seq(boundMat[1,jobNum],boundMat[3,jobNum],length.out = n.OAT))
colnames(parameters.OAT)<-parNames

if(parNames[jobNum]=="ENHANCESHELF"){
  parameters.OAT[,jobNum]<- (0.3*10)^(parameters.OAT[,jobNum])
}else if(parNames[jobNum]%in%logPars & parNames[jobNum]!="ENHANCESHELF"){
  parameters.OAT[,jobNum]<- (1*10)^(parameters.OAT[,jobNum])
}else{
  parameters.OAT[,jobNum]<-parameters.OAT[,jobNum]
}

# #Parallel Settings
nprocs <- 71
mp_type = "MPI" # PSOCK or MPI
cl <- parallel::makeCluster(nprocs, type=mp_type)
doParallel::registerDoParallel(cl)

 foreach::foreach(testNum=1:n.OAT,
                  .packages=c('pscl','compiler')) %dopar% {
                    source('~/work/LeeEtal-PSUICE-3D/R/psuice3d.R')
                    lpost.lhs<-psu3dRun(par=parameters.OAT[testNum,],runDir=paste("/glade/scratch/bslee/run_LHS_",testNum,"_",jobNum, sep=""))
                    # Save the file
                    save(lpost.lhs,parameters.OAT,testNum,jobNum,
file=paste("../calibration/MPITest/output_ParTest/Results_par",jobNum,"_job",testNum,"_OAT.RData",sep="")) }
# 
# 
# 







