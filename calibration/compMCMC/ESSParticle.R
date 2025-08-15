# ESS 
rm(list=ls())
setwd("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast/")
source("run/mcmc_source_Tr.R")
load("output/mhParameters_2.RData")
foo<-exp(initResultsList[[1]]-max(initResultsList[[1]]))
weights<-foo/sum(foo)

ESS<-sum(1/sum((weights^2)))
ESS
#1533.17

# Function Value
fullToESS(fullWeight=initResultsList[[1]],
          tempSeq=1,showESS=FALSE)
