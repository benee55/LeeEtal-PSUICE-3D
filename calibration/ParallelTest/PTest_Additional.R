args = as.numeric(commandArgs(trailingOnly=TRUE))
print(args)
stage<-args[4]
meanVal<-args[1]
sdVal<-args[3]
nprocs <- args[2]

#Load Previous Data
if(!file.exists(paste("Data_",meanVal,"_stage",(stage-1),".RData",sep=""))){
  stop("Job finished previously")
}else{
  load(paste("Data_",meanVal,"_stage",(stage-1),".RData",sep=""))  
}


# Condition for Stopping
if(ncol(dat)<(nprocs*2)){
  print("Continue to add samples")
}else{
  stop("Samples Reached")
}


# Parallelize
library(snow);library(Rmpi);library(doParallel);library(foreach)


mp_type = "MPI" # PSOCK or MPI
cl <- parallel::makeCluster(nprocs, type=mp_type)
doParallel::registerDoParallel(cl)

# Function
datnew<-foreach::foreach(jobNum=1:nprocs,.combine = 'cbind') %dopar% {
  rnorm(1000,mean=meanVal,sd=sdVal)
}

dat<-cbind(dat,datnew)
save(dat,file=paste("Data_",meanVal,"_stage",stage,".RData",sep=""))
