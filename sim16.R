library(doParallel)
library(doRNG)
library(dplyr)
library(tidyr)
library(ggplot2)

n = 800
d = 2
nloop = 5

settings = data.frame(
  method = c("A", "B", "C", "D"),
  nk = round(c(6,12,18,6)*n^(1/7)),
  K = c(8,8,8,20)
)

settings
xp = seq(-45,45,length.out=9001)
dx = xp[2]-xp[1]

ftrue = 0.4*dnorm(xp,0,1) +
  0.4*dnorm(xp,d,1) +
  0.2*dnorm(xp,0,9)

cl = makeCluster(3)
registerDoParallel(cl)
start_time = Sys.time()
sim16 = foreach(
  r = 1:nloop,
  .packages = c("splines2","quadprog"),
  .options.RNG = 1234
) %dorng% {
  
  # Generate N3 sample
  z = runif(n)
  x = rnorm(n)
  x[z<0.4] = rnorm(sum(z<0.4),d,1)
  x[z>0.8] = rnorm(sum(z>0.8),0,9)
  
  # Same CV folds across methods
  seed = sample.int(1e8,1)
  out = lapply(1:nrow(settings), function(j){
    set.seed(seed)
    ans = bmodetest(
      x,
      nknots = settings$nk[j],
      K = settings$K[j],
      eps = 0,
      cv = TRUE,
      B=1,
      parallel = FALSE
    )
    # Interpolate onto common evaluation grid
    fhat = approx(
      x = ans$xp,
      y = ans$fhat1,
      xout = xp,
      yleft = 0,
      yright = 0
    )$y
    list(
      r = r,
      method = settings$method[j],
      nk = settings$nk[j],
      K = settings$K[j],
      lam0 = ans$lam0,
      nkn = length(ans$kn),
      maxgap = max(diff(ans$kn)),
      ISE = sum((fhat-ftrue)^2)*dx,
      IAE = sum(abs(fhat-ftrue))*dx,
      fhat = fhat
    )
  })
  out
}

stopCluster(cl)
registerDoSEQ()
end_time = Sys.time()
print(difftime(end_time, start_time, units = "mins"))


res16 = do.call(rbind,lapply(sim16,function(rep){
  do.call(rbind,lapply(rep,function(a){
    data.frame(
      r = a$r,
      method = a$method,
      nk = a$nk,
      K = a$K,
      lam0 = a$lam0,
      nkn = a$nkn,
      maxgap = a$maxgap,
      ISE = a$ISE,
      IAE = a$IAE
    )
  }))
}))

res16 %>%
  group_by(method,nk,K) %>%
  summarise(
    nsim = n(),
    mean_nkn = mean(nkn),
    mean_maxgap = mean(maxgap),
    median_lam0 = median(lam0),
    MISE = mean(ISE),
    MIAE = mean(IAE),
    .groups = "drop"
  )

fmat = lapply(1:nrow(settings),function(j){
  
  do.call(rbind,lapply(sim16,function(rep){
    rep[[j]]$fhat
  }))
})

names(fmat) = settings$method
bias_var = do.call(rbind,lapply(names(fmat),function(m){
  
  fm = fmat[[m]]
  
  mean_f = colMeans(fm)
  bias = mean_f-ftrue
  
  # Empirical variance with denominator nloop
  variance = colMeans(
    sweep(fm,2,mean_f,"-")^2
  )
  
  data.frame(
    method = m,
    ISB = sum(bias^2)*dx,
    IV = sum(variance)*dx,
    MISE = sum(bias^2+variance)*dx
  )
}))

bias_var
plot16 = do.call(rbind,lapply(names(fmat),function(m){
  
  data.frame(
    x = xp,
    method = m,
    mean_f = colMeans(fmat[[m]]),
    bias = colMeans(fmat[[m]])-ftrue
  )
}))

true_df = data.frame(
  x = xp,
  ftrue = ftrue
)

ggplot(plot16,aes(x,mean_f,color=method)) +
  geom_line(linewidth=0.8) +
  geom_line(
    data=true_df,
    aes(x=x,y=ftrue),
    inherit.aes=FALSE,
    color="black",
    linewidth=1
  ) +
  coord_cartesian(xlim=c(-5,7)) +
  labs(x="x",y="Density") +
  theme_bw()
ggplot(plot16,aes(x,bias,color=method)) +
  geom_line(linewidth=0.8) +
  geom_hline(yintercept=0,linetype=2) +
  coord_cartesian(xlim=c(-5,7)) +
  labs(x="x",y="Pointwise bias") +
  theme_bw()
ggplot(plot16,aes(x,bias,color=method)) +
  geom_line(linewidth=0.8) +
  geom_hline(yintercept=0,linetype=2) +
  coord_cartesian(xlim=c(-30,30)) +
  labs(x="x",y="Pointwise bias") +
  theme_bw()
ggplot(res16,aes(factor(method),log10(lam0))) +
  geom_boxplot() +
  labs(x="Method",y=expression(log[10](lambda[0]))) +
  theme_bw()
