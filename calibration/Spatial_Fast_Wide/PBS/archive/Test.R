# Arguments
args = as.numeric(commandArgs(trailingOnly=TRUE))
print(args)

pt<-proc.time()
for(k in 1:10){
  Sys.sleep(0.5)
}
pt<-proc.time()-pt
print(pt[3])