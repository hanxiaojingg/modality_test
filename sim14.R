library(doParallel)
library(doRNG)
library(dplyr)

n = 800
B = 400
nloop = 500
#C_set = c(0.001, 0.003, 0.01, 0.1, 1, 10, 100)
C_set = c(0.001, 0.003, 0.01)

dist = "N3"
d = 2

cl = makeCluster(9)
registerDoParallel(cl)
t1 <- Sys.time()
sim14 = foreach(
  r = 1:nloop,
  .combine = rbind,
  .packages = c("splines2", "quadprog"),
  .options.RNG = 1234
) %dorng% {
  
  # Generate observed sample
  z = runif(n)
  x = rnorm(n)
  x[z < 0.4] = rnorm(sum(z < 0.4), d, 1)
  x[z > 0.8] = rnorm(sum(z > 0.8), 0, 9)
  
  # Same CV folds and bootstrap uniforms across C
  seed = sample.int(1e8, 1)
  
  out = lapply(C_set, function(C){
    
    set.seed(seed)
    
    ans = bmodetest(
      x,
      B = B,
      C = C,
      eps = 0,
      nknots = round(6*n^(1/7)),
      cv = TRUE,
      K = 8,
      parallel = FALSE
    )
    
    data.frame(
      r = r,
      seed = seed,
      n = n,
      dist = dist,
      d = d,
      C = C,
      K = 8,
      eps = 0,
      B = B,
      nkn = length(ans$kn),
      lam0 = ans$lam0,
      lam1 = ans$lam1,
      lam2 = ans$lam2,
      loss1 = ans$loss1,
      loss2 = ans$loss2,
      pen1 = ans$pen1,
      pen2 = ans$pen2,
      loss_diff = ans$loss_diff,
      pen_diff = ans$pen_diff,
      statistic = ans$statistic,
      crit95 = if(length(ans$tb)>0){
        as.numeric(quantile(ans$tb, 0.95))
      }else{
        NA_real_
      },
      pvalue = ans$pvalue
    )
  })
  
  do.call(rbind, out)
}
elapsed <- difftime(Sys.time(), t1, units="hours")
parallel::stopCluster(cl)
foreach::registerDoSEQ()
elapsed
#saveRDS(sim14, "sim14_N3_d2_n800.rds")
#write.csv(sim14, "sim14_N3_d2_n800.csv",row.names = FALSE)

sim14_summary = sim14 %>%
  group_by(n, dist, d, C) %>%
  summarise(
    nsim = n(),
    prej = mean(pvalue < 0.05),
    se = sqrt(prej*(1-prej)/nsim),
    
    median_lam0 = median(lam0),
    median_lam1 = median(lam1),
    median_lam2 = median(lam2),
    
    mean_loss_diff = mean(loss_diff),
    mean_pen_diff = mean(pen_diff),
    
    median_loss_diff = median(loss_diff),
    median_pen_diff = median(pen_diff),
    
    median_stat = median(statistic),
    median_crit95 = median(crit95, na.rm = TRUE),
    median_diff95 = median(statistic-crit95,
                           na.rm = TRUE),
    
    median_pvalue = median(pvalue),
    prop_unimodal = mean(pvalue == 2),
    
    .groups = "drop"
  )

print(sim14_summary, width = Inf)

sim14 %>%
  group_by(r) %>%
  summarise(
    n_lam0 = n_distinct(lam0),
    n_kn = n_distinct(nkn),
    .groups = "drop"
  ) %>%
  summarise(
    same_lam0 = all(n_lam0 == 1),
    same_kn = all(n_kn == 1)
  )

all.equal(sim14$lam1, sim14$lam2)

all.equal(sim14$lam1/sim14$lam0, sim14$C)

all.equal(
  sim14$statistic,
  sim14$loss_diff + sim14$pen_diff
)

