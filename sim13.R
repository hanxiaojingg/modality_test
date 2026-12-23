####### sim study 13 #######



dN3 <- function(x, d = 2){
  
  0.4*dnorm(x, 0, 1) +
    0.4*dnorm(x, d, 1) +
    0.2*dnorm(x, 0, 9)
}

pN3 <- function(x, d = 2){
  
  0.4*pnorm(x, 0, 1) +
    0.4*pnorm(x, d, 1) +
    0.2*pnorm(x, 0, 9)
}

r <- interesting$r[1]

x <- sim12[[r]]$x

n <- length(x)
nknots <- round(6*n^(1/7))

set.seed(123)

ansA <- bmodetest(
  x, B=400,
  lam1=1000, lam2=1000,
  lam0=NULL,
  eps=0, nknots=nknots,
  cv=FALSE, parallel=FALSE
)

set.seed(123)

ansB <- bmodetest(
  x, B=400,
  lam1=1000, lam2=1000,
  lam0=100,
  eps=0, nknots=nknots,
  cv=FALSE, parallel=FALSE
)

set.seed(123)

ansC <- bmodetest(
  x, B=400,
  lam1=1000, lam2=1000,
  lam0=1,
  eps=0, nknots=nknots,
  cv=FALSE, parallel=FALSE
)

set.seed(123)

ansD <- bmodetest(
  x, B=400,
  lam1=1000, lam2=1000,
  oracle_cdf=pN3,
  eps=0, nknots=nknots,
  cv=FALSE, parallel=FALSE
)
c(
  A = ansA$statistic,
  B = ansB$statistic,
  C = ansC$statistic,
  D = ansD$statistic
)
all.equal(ansA$fhat1, ansB$fhat1)
all.equal(ansA$fhat1, ansD$fhat1)

all.equal(ansA$fhat2, ansB$fhat2)
all.equal(ansA$fhat2, ansD$fhat2)

all.equal(ansA$kn, ansD$kn)
c(
  A = ansA$pvalue,
  B = ansB$pvalue,
  C = ansC$pvalue,
  D = ansD$pvalue
)
library(dplyr)
library(ggplot2)

boot_df <- bind_rows(
  data.frame(method="A", tb=ansA$tb),
  data.frame(method="B", tb=ansB$tb),
  data.frame(method="C", tb=ansC$tb),
  data.frame(method="D", tb=ansD$tb)
)

ggplot(boot_df, aes(x=tb, color=method)) +
  stat_ecdf(linewidth=1) +
  geom_vline(
    xintercept=ansA$statistic,
    linetype=2
  ) +
  coord_cartesian(xlim=c(0, NA)) +
  labs(
    x="Bootstrap statistic",
    y="Empirical CDF",
    color="Method"
  ) +
  theme_bw()




library(foreach)
library(doParallel)
library(doRNG)
library(dplyr)

nsim <- 300
B <- 400
alpha <- 0.05
n <- 800
nknots <- round(6*n^(1/7))
lam_test <- 1000
method_names <- c(
  "A: lam0=1000",
  "B: lam0=100",
  "C: lam0=1",
  "D: Oracle"
)
lam0_values <- c(1000, 100, 1, NA_real_)
ncores <- max(1, parallel::detectCores()-1)
cl <- parallel::makeCluster(ncores)
registerDoParallel(cl)
t1 <- Sys.time()
sim13 <- foreach(
  r = seq_len(nsim),
  .combine = "rbind",
  .packages = c("splines2", "quadprog"),
  .options.RNG = 1234
) %dorng% {
  # Reuse observed sample from Study 12
  x <- sim12[[r]]$x
  # Common random numbers across methods
  boot_seed <- sample.int(1e8, 1)
  do.call(rbind, lapply(seq_along(method_names), function(j){
    set.seed(boot_seed)
    ans <- bmodetest(
      x,
      B = B,
      lam1 = lam_test,
      lam2 = lam_test,
      lam0 = if(j == 4) NULL else lam0_values[j],
      oracle_cdf = if(j == 4) pN3 else NULL,
      eps = 0,
      nknots = nknots,
      cv = FALSE,
      parallel = FALSE
    )
    tb <- ans$tb
    crit95 <- if(length(tb) > 0){
      as.numeric(quantile(tb, 0.95))
    }else{
      NA_real_
    }
    prop_unimodal <- if(length(tb) > 0){
      mean(tb == -1000)
    }else{
      NA_real_
    }
    data.frame(
      r = r,
      n = length(x),
      dist = "N3",
      d = 2,
      method = method_names[j],
      lam1 = ans$lam1,
      lam2 = ans$lam2,
      lam0 = lam0_values[j],
      statistic = ans$statistic,
      crit95 = crit95,
      diff95 = ans$statistic - crit95,
      prop_unimodal = prop_unimodal,
      pvalue = ans$pvalue,
      reject = as.numeric(ans$pvalue < alpha)
    )
  }))
}
elapsed <- difftime(
  Sys.time(), t1, units="hours"
)
parallel::stopCluster(cl)
foreach::registerDoSEQ()
elapsed
saveRDS(sim13, "sim13_bootstrap_density.rds")
write.csv(
  sim13,
  "sim13_bootstrap_density.csv",
  row.names=FALSE
)
sim13_summary <- sim13 %>%
  group_by(method) %>%
  summarise(
    nsim = n(),
    prej = mean(reject),
    se = sqrt(prej*(1-prej)/nsim),
    median_stat = median(statistic),
    median_crit95 = median(crit95, na.rm=TRUE),
    median_diff95 = median(diff95, na.rm=TRUE),
    median_pvalue = median(pvalue),
    nboot = sum(!is.na(crit95)),
    mean_prop_unimodal =
      mean(prop_unimodal, na.rm=TRUE),
    .groups = "drop"
  )

sim13_summary

stat_check <- sim13 %>%
  group_by(r) %>%
  summarise(
    stat_range = max(statistic) - min(statistic),
    .groups = "drop"
  )

max(stat_check$stat_range)

stopifnot(max(stat_check$stat_range) < 1e-10)

baseline_check <- sim13 %>%
  filter(method == "A: lam0=1000") %>%
  select(r, statistic13=statistic) %>%
  left_join(
    sim12_result %>%
      filter(lam == 1000) %>%
      select(r, statistic12=statistic),
    by="r"
  )

all.equal(
  baseline_check$statistic13,
  baseline_check$statistic12
)

ggplot(sim13_summary, aes(x=method, y=prej)) +
  geom_col(width=0.6) +
  geom_errorbar(
    aes(
      ymin=pmax(0, prej-1.96*se),
      ymax=pmin(1, prej+1.96*se)
    ),
    width=0.15
  ) +
  geom_hline(
    yintercept=0.05,
    color="red",
    linetype=2
  ) +
  labs(
    x="Bootstrap sampling density",
    y="Empirical test size"
  ) +
  theme_bw()
ggplot(sim13, aes(x=method, y=crit95)) +
  geom_boxplot(outlier.size=0.5) +
  labs(
    x="Bootstrap sampling density",
    y="Bootstrap 95th percentile"
  ) +
  theme_bw()
ggplot(sim13, aes(x=method, y=diff95)) +
  geom_boxplot(outlier.size=0.5) +
  geom_hline(
    yintercept=0,
    color="red",
    linetype=2
  ) +
  labs(
    x="Bootstrap sampling density",
    y="Observed statistic minus critical value"
  ) +
  theme_bw()
library(tidyr)

paired13 <- sim13 %>%
  select(r, method, reject) %>%
  pivot_wider(
    names_from=method,
    values_from=reject
  )

paired_summary <- bind_rows(
  lapply(method_names[-1], function(m){
    
    a <- paired13[[method_names[1]]]
    b <- paired13[[m]]
    
    delta <- b - a
    
    data.frame(
      method = m,
      
      corrected = sum(a == 1 & b == 0),
      new_rejections = sum(a == 0 & b == 1),
      
      size_diff = mean(delta),
      paired_se = sd(delta)/sqrt(length(delta))
    )
  })
)

paired_summary




############test on K

n <- 800
d <- 2
nsim <- 400
B <- 400
eps <- 0
nknots <- round(6*n^(1/7))
K_values <- c(8,16,20)

ncores <- max(1, parallel::detectCores()-1)
cl <- parallel::makeCluster(ncores)
registerDoParallel(cl)

t1 <- Sys.time()
sim131 <- foreach(
  r = seq_len(nsim),
  .packages = c("splines2", "quadprog"),
  .options.RNG = 1234
) %dorng% {
  # Generate N3 under the null
  z <- runif(n)
  x <- rnorm(n, 0, 1)
  x[z < 0.4] <- rnorm(sum(z < 0.4), d, 1)
  x[z > 0.8] <- rnorm(sum(z > 0.8), 0, 9)
  boot_seed <- sample.int(1e8, 1)
  fits <- lapply(K_values, function(K){
    set.seed(boot_seed)
    ans <- bmodetest(
      x,
      B = B,
      eps = eps,
      nknots = nknots,
      K = K,
      cv = TRUE,
      parallel = FALSE
    )
    list(
      K = K,
      xp = ans$xp,
      fhat1 = ans$fhat1,
      fhat2 = ans$fhat2,
      loss1 = ans$loss1,
      loss2 = ans$loss2, 
      pen1 = ans$pen1,
      pen2 = ans$pen2,
      kn = ans$kn,
      nknots = length(ans$kn),
      crit = ans$crit,
      statistic = ans$statistic,
      tb = ans$tb,
      pvalue = ans$pvalue
    )
  })
  names(fits) <- as.character(K_values)
  list(
    r = r,
    x = x,
    fits = fits
  )
}
elapsed <- difftime(Sys.time(), t1, units="hours")
parallel::stopCluster(cl)
foreach::registerDoSEQ()
elapsed

#saveRDS(sim12, "sim12_N3_fixed_lambda.rds")
sim131_result <- bind_rows(lapply(sim131, function(res){
  bind_rows(lapply(res$fits, function(fit){
    data.frame(
      r = res$r,
      K = fit$K,
      loss1 = fit$loss1,
      loss2 = fit$loss2, 
      pen1 = fit$pen1,
      pen2 = fit$pen2,
      nknots = fit$nknots,
      crit1 = fit$crit[1],
      crit2 = fit$crit[2],
      statistic = fit$statistic,
      pvalue = fit$pvalue,
      reject = as.numeric(fit$pvalue < 0.05)
    )
  }))
}))
sim131_summary <- sim131_result %>%
  group_by(K) %>%
  summarise(
    nsim = n(),
    prej = mean(reject),
    mean_nkn = mean(nknots),
    mean_stat = mean(statistic),
    median_stat = median(statistic),
    median_pvalue = median(pvalue),
    .groups = "drop"
  )

sim131_summary

sim15_diag <- sim131 %>%
  mutate(
    loss_diff = loss1 - loss2,
    pen_diff = pen1 - pen2,
    stat_check = loss_diff + pen_diff,
    reject = pvalue < 0.05
  )
max(abs(sim15_diag$statistic - sim15_diag$stat_check))
sim15_diag %>%
  group_by(K) %>%
  summarise(
    prej = mean(reject),
    mean_loss_diff = mean(loss_diff),
    mean_pen_diff = mean(pen_diff),
    median_loss_diff = median(loss_diff),
    median_pen_diff = median(pen_diff),
    prop_pen_positive = mean(pen_diff > 0),
    .groups = "drop"
  )
sim15_diag %>%
  group_by(K, reject) %>%
  summarise(
    nsim = n(),
    median_loss_diff = median(loss_diff),
    median_pen_diff = median(pen_diff),
    median_stat = median(statistic),
    .groups = "drop"
  )
sim15_diag %>%
  pivot_longer(
    cols = c(loss_diff, pen_diff),
    names_to = "component",
    values_to = "value"
  ) %>%
  ggplot(aes(x = factor(K), y = value)) +
  geom_boxplot(outlier.size = 0.5) +
  facet_wrap(~component, scales = "free_y") +
  geom_hline(yintercept = 0, linetype = 2) +
  labs(x = "K", y = "Contribution to statistic") +
  theme_bw()