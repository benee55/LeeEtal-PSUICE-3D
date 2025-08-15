
######################################################
# Start of the Empirical Bhattacharyya Distance
ens=1000
meanvar<-0.6533959;sdvar<-0.1799912
dat1<-rnorm(ens,mean=meanvar,sd=sdvar)
empirBattaBS<-vector("numeric")
breaks<-1000
for(j in 1:1000){
  if(j%%100==0){print(j)}
  dat2<-rnorm(ens,mean=meanvar,sd=sdvar)
  penEnd<-quantile(dat1,probs = c(0.025,0.975),na.rm = TRUE)
  partition<-c(-Inf,seq(penEnd[1],penEnd[2],length.out = breaks-2),Inf)
  partitionTable<-rbind(partition[-length(partition)],partition[-1])
  empirBattaBS[j]<--log(sum(apply(partitionTable,2,countTable,
                                  dat1=dat1,
                                  dat2=dat2)))
}
bdMCRange<-quantile(empirBattaBS,probs = c(0.025,0.5,0.975),na.rm = TRUE)
bdMCRange
# 2.5%      50%    97.5% 
# 1.611833 1.999692 2.537972 
# For 1k ensemble and 1k breaks
# 2.5%       50%     97.5% 
# 0.4136902 0.4513370 0.4921025
plot(density(empirBattaBS))
abline(v=bdMCRange,col="red",lwd=2)
######################################################

penEnd<-quantile(parList[[k]][,1],probs = c(0.025,0.975),na.rm = TRUE)
partition<-c(-Inf,seq(penEnd[1],penEnd[2],length.out = breaks-2),Inf)
partitionTable<-rbind(partition[-length(partition)],partition[-1])

sampBD[k]<--log(sum(apply(partitionTable,2,countTable,
                          dat1=parList[[k]][,1],
                          dat2=parList[[k-1]][,1])))

print(paste("BD=",sampBD[k]))

if(sampBD[k]<bdMC & tempMCMC[k-1]>=0.9){
  countBD<-countBD+1
}else{
  countBD<-0
}
print(paste("Cycles under threshold=",countBD))
if(countBD>=2){
  print("end algorithm")
  break
}

