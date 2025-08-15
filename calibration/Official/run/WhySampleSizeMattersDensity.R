# Why Density Plots are dependent n sample Size
################################################################################
# Density Comparisons
meanVal<-0;sdVal<-1
par(mfrow=c(2,2),mar=c(2,2,2,2))
dat<-sapply(1:500,function(x){rnorm(100,meanVal,sdVal)})
plot(density(dat[,1]),ylim=c(0,0.5))
apply(rbind(1:ncol(dat),dat),2,function(x)lines(density(x[-1]),col=x[1]))
foo<-apply(dat,2,hpd)
apply(foo[-2,],1,function(x) (abline(v=x,col="red")))
hpd((foo[3,]-foo[1,]))[3]-hpd((foo[3,]-foo[1,]))[1]
