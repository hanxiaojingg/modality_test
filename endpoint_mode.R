#d=0.6
d=0.5
n=200
z=runif(n)
x=rexp(n,3)
#x=rgamma(n,shape=1,rate=1)
x[z<0.7]=rgamma(sum(z<0.7),shape = 3*d+1, rate = 3)
hist(x,breaks=30,freq=FALSE)
xp=seq(0,max(x), length.out=1000)
lines(xp,0.3*dexp(xp,3)+0.7*dgamma(xp,3*d+1,3))




d=1
n=200
z=runif(n)
x=rexp(n,1)
x[z<0.7]=rgamma(sum(z<0.7),shape = d+1, rate = 1)
ncores = max(1, detectCores() - 1)
registerDoParallel(ncores)
ans=bmodetest(x, lower=0,parallel = TRUE)
hist(x,breaks=30,freq=FALSE)
lines(ans$xp,ans$fhat1,col=2)
lines(ans$xp,ans$fhat2,col=3,lty=2)
ans$lam1
ans$lam2
ans$pvalue
stopImplicitCluster()


### try fixed lambdas for the three normal mixture
### see what combination gets better test size and
### fixed same lambdas (lambda should be less than or equal to 100)
### fixed different lambdas
### 