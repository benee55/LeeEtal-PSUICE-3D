parNames<-c( "OCFACMULT",
             "OCFACMULTASE",
             "CALVNICK",
             "CRHSHELF",
             "AUASTH",
             "ALVLIQ",
             "CLIFFVMAX",
             "FACEMELTRATE",
             "ENHANCESHEET",
             "ENHANCESHELF",
             "crhfac")
windows<-matrix(c(5,30,3,8,-20,-4,25.5,28.5,10.8,13.8),nrow=2,ncol=5,byrow = FALSE)
sle=57.554
parVect<-vector("numeric")
dirHeader<-c("OAT_Speed1LIG0/","OAT_Speed10LIG0/","OAT_Speed0LIG0/")

for(kk in 1:11){
resultsObsList<-list(); 

for(h in 1:10){resultsObsList[[h]]<-matrix(NA,nrow=100,ncol=3)}
for(i in 1:3){
  for(j in 1:100){
  load(paste(dirHeader[i],"Results_par",kk,"_job",j,"_OAT.RData",sep=""))
  if(length(lpost.lhs)==2){
    resultsObsList[[1]][j,i]<-sle-lpost.lhs[[2]][1,3]
    resultsObsList[[2]][j,i]<-sle-lpost.lhs[[2]][2,3]
    resultsObsList[[3]][j,i]<-lpost.lhs[[2]][4,3]-lpost.lhs[[2]][3,3]
    resultsObsList[[4]][j,i]<-lpost.lhs[[2]][4,1]/1e+15
    resultsObsList[[5]][j,i]<-lpost.lhs[[2]][4,2]/1e+12
    resultsObsList[[6]][j,i]<-lpost.lhs[[2]][4,3]-lpost.lhs[[2]][6,3]
    resultsObsList[[7]][j,i]<-lpost.lhs[[2]][4,3]-lpost.lhs[[2]][7,3]
    resultsObsList[[8]][j,i]<-lpost.lhs[[2]][4,3]-lpost.lhs[[2]][8,3]
    resultsObsList[[9]][j,i]<-lpost.lhs[[2]][4,3]-lpost.lhs[[2]][9,3]
    resultsObsList[[10]][j,i]<-lpost.lhs[[2]][4,3]-lpost.lhs[[2]][10,3]
  }else{
    resultsObsList[[1]][j,i]<-NA
    resultsObsList[[2]][j,i]<-NA
    resultsObsList[[3]][j,i]<-NA
    resultsObsList[[4]][j,i]<-NA
    resultsObsList[[5]][j,i]<-NA
    resultsObsList[[6]][j,i]<-NA
    resultsObsList[[7]][j,i]<-NA
    resultsObsList[[8]][j,i]<-NA
    resultsObsList[[9]][j,i]<-NA
    resultsObsList[[10]][j,i]<-NA
  } 
  
} 
}
parList<-parameters.OAT[,kk]
save(resultsObsList,
     parList,
     file=paste("ModelOutput_Par",kk,".RData",sep=""))

}



