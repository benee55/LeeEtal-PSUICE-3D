rm(list=ls())
load("~/work/LeeEtal-PSUICE-3D/calibration/Spatial_Fast/output/pollardResults.RData")

iceInd<-c(2886, 2605, 2397, 2255, 1978, 2404, 1920, 3459,  817, 1532)
XMat<-expand.grid(seq(0,1,length.out = 70),
                  seq(0,1,length.out = 70))

pdf(file="~/work/LeeEtal-PSUICE-3D/calibration/figures/Appendix_SpatialPoints.pdf",
    height=8.5,width = 11)
image(llhdPollard[[4]],xlab="",ylab="")
points(x=XMat[iceInd,1],
       y=XMat[iceInd,2],pch=16,cex=2,col="blue")
legend("topleft",legend="Spatial Locations with Ice Presence",pch=16,col="blue",cex=1.75,bty="n")
dev.off()
