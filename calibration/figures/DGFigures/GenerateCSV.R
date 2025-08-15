rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/figures/DGFigures/")
source("../../Official/run/mcmc_source.R")
load("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/mhParameters_2.RData")
load("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/output/contribution_2.RData")
FinalContributionList<-list()
FinalContributionList[[2]]<-FinalcontributionMat #Particle
load("~/work/LeeEtal-PSUICE-3D/calibration/Emulation/PollardThreePar/projections_LHS_Three_Factorial_Edwards.RData") # 3 parameter emulation
FinalContributionList[[1]]<-ProjMat
ProjectionEmulation<-FinalContributionList[[1]][,c(1,2,3,4,5,6,7,8,9,10)]
ProjectionsParticle<-FinalContributionList[[2]][,c(1,2,3,4,5,6,7,8,9,10)]
colnames(ProjectionEmulation)<-colnames(ProjectionsParticle)<-c("Pliocene" , "LIG" , "LGM" , "ModVol" ,
                                                                "ModArea" , "Year2100" , "Year2200" , 
                                                                "Year2300" , "Year2400" , "Year2500")
write.csv(ProjectionEmulation, file = "EmulationHistoricalProjections.csv",row.names=FALSE)
write.csv(ProjectionsParticle, file = "ParticleHistoricalProjections.csv",row.names=FALSE)
