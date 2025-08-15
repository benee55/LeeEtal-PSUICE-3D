# table for Appendix
rm(list=ls())
library("xtable")
load("~/work/LeeEtal-PSUICE-3D/calibration/figures/cvmpse3.RData")
finalCVMPSE<-cv.mspe
load("~/work/LeeEtal-PSUICE-3D/calibration/figures/cvmpse11.RData")
finalCVMPSE<-t(rbind(finalCVMPSE,cv.mspe))
colnames(finalCVMPSE)<-c("3 Parameter Emulator","11 Parameter Emulator")
rownames(finalCVMPSE)<-c("Pliocene", "Last Interglacial","Last Glacial Maximum","Modern SLE",
                         "Modern Volume", "Modern Grounded Area",
                         "Year 2100","Year 2200","Year 2300","Year 2400","Year 2500")
finalCVMPSE<-finalCVMPSE[-6,]
print(xtable(finalCVMPSE,digits = 2))
