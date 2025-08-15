setwd("~/work/LeeEtal-PSUICE-3D/calibration/Official_Fast_Wide/pollardSpatial/")
load("spatialGridResults.RData")

rangeCALVLIQ<-log(unique(parameters.lhs[,6]),10)
rangeCLIFFVMAX<-log(unique(parameters.lhs[,7])/6,10)
revrangeCLIFFVMAX<-rev(rangeCLIFFVMAX)
revInd<-c(91:100,81:90,71:80,61:70,51:60,41:50,31:40,21:30,11:20,1:10)
pdf(file="Spatial_Calvliq_Cliffvmax.pdf",height = 8.5,width=11)
par(mfrow=c(11,11),mar=c(0,0,0,0))


for(k in 1:10){
  plot.new();legend("center",legend=round(revrangeCLIFFVMAX[k],digits=2))
  for(i in ((k-1)*10+1):(k*10)){
    image(resultsLHS[[revInd[i]]][[3]],xaxt= "n", yaxt= "n")  
  }
}


plot(x=-10:10,y=-10:10,typ="l",xlim=c(-1,1),ylim=c(-1,1))
text(x=.5,y=-.5,labels = "CALVLIQ")
text(x=-.35,y=.5,labels = "CLIFFVMAX")
for(j in 1:10){
  plot.new();legend("center",legend=round(rangeCALVLIQ[j],digits=2))
}


dev.off()

