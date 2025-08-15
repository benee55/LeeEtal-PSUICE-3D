rm(list=ls())
load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/pollardResults.RData")


pdf(file="~/work/LeeEtal-PSUICE-3D/calibration/figures/Comp_Perimenter.pdf",
    height=8.5,width = 11)
par(mfrow=c(1,1),mar=c(2,2,2,2))
image(llhdPollard[[4]],xlab="",ylab="",col=c("white","skyblue"))
legend("bottomleft",legend=c("Ice","No Ice"),pch=c(17,17),col=c("black","red"),cex=3,bty="n")
dev.off()
