args = as.numeric(commandArgs(trailingOnly=TRUE))
print(args)
meanVal<-args[1]
sdVal<-args[3]

# Parallelize
library(snow);library(Rmpi);library(doParallel);library(foreach)

nprocs <- args[2]
mp_type = "MPI" # PSOCK or MPI
cl <- parallel::makeCluster(nprocs, type=mp_type)
doParallel::registerDoParallel(cl)

# Function
dat<-foreach::foreach(jobNum=1:nprocs,.combine = 'cbind') %dopar% {
    rnorm(1000,mean=meanVal,sd=sdVal)
}

save(dat,file=paste("Data_",meanVal,"_stage1.RData",sep=""))
