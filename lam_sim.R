library(foreach)
library(doParallel)
library(doRNG)
library(dplyr)
library(tidyr)

######lambda sim
nsim <- 1000
n <- 800
B <- 400
alpha <- 0.05
eps <- 0
nknots <- round(6*n^(1/7))
C_values <- c(NA_real_, 0.1, 0.2)
method_names <- ifelse(is.na(C_values),"Restricted CV",paste0("C=", C_values))
scenarios <- data.frame(
  dist = c("N2", "N2", "N3", "N3","X2", "X2", "CL"),
  d = c(2.4, 3.5, 2, 3.5, 15, 20, NA),
  type = c("Size", "Power", "Size", "Power","Size", "Power", "Power")
)

generate_data <- function(n, dist, d){
  z <- runif(n)
  if(dist == "N2"){
    x <- rnorm(n) + d*(z < 0.4)
  }else if(dist == "N3"){
    x <- rnorm(n,0,1)
    x[z<0.4] <- rnorm(sum(z<0.4),d,1)
    x[z>0.8] <- rnorm(sum(z>0.8),0,9)
  }else if(dist == "X2"){
    x <- rchisq(n, df=5)
    x[z < 0.5] <- rchisq(sum(z < 0.5), df=d)
  }else if(dist == "CL"){
    x <- benchden::rberdev(n, dnum=23)
  }else{
    stop("Unknown distribution")
  }
  return(x)
}
scenarios=scenarios[c(1,3,5),]
ncores <- max(1, parallel::detectCores() - 1)
cl <- parallel::makeCluster(ncores)
registerDoParallel(cl)
t1 <- Sys.time()
sim_result <- foreach(
  r = seq_len(nsim),
  .combine = "rbind",
  .packages = c("splines2", "quadprog","benchden"),
  .options.RNG = 1234
) %dorng% {
  do.call(rbind, lapply(seq_len(nrow(scenarios)), function(j){
    dist <- scenarios$dist[j]
    d <- scenarios$d[j]
    type <- scenarios$type[j]
    x <- generate_data(n, dist, d)
    # Same CV folds and initial bootstrap RNG
    # across all methods for this sample
    fit_seed <- sample.int(1e8, 1)
    do.call(rbind, lapply(seq_along(C_values), function(k){
      C <- C_values[k]
      set.seed(fit_seed)
      ans <- bmodetest(
        x,
        lower = if(dist == "X2") 0 else NULL,
        B = B,
        C = if(is.na(C)) NULL else C,
        eps = eps,
        nknots = nknots,
        cv = TRUE,
        parallel = FALSE
      )
      stopifnot(ans$lam2 < ans$lam1)
      data.frame(
        r = r,
        n = n,
        dist = dist,
        d = d,
        type = type,
        method = method_names[k],
        C = C,
        lam1 = ans$lam1,
        lam2 = ans$lam2,
        lam_ratio = ans$lam2/ans$lam1,
        crit1 = ans$crit[1],
        crit2 = ans$crit[2],
        statistic = ans$statistic,
        pvalue = ans$pvalue,
        reject = as.numeric(ans$pvalue < alpha)
      )
    }))
  }))
}
elapsed <- difftime(Sys.time(), t1, units="hours")
parallel::stopCluster(cl)
foreach::registerDoSEQ()

elapsed

sim_summary <- sim_result %>%
  group_by(n, dist, d, type, method) %>%
  summarise(
    nsim = n(),
    prej = mean(reject),
    se = sqrt(prej*(1-prej)/nsim),
    median_lam1 = median(lam1),
    median_lam2 = median(lam2),
    median_ratio = median(lam_ratio),
    .groups = "drop"
  )

sim_summary

power_table <- sim_summary %>%
  mutate(
    method = factor(method, levels=method_names)
  ) %>%
  select(n, dist, d, type, method, prej) %>%
  pivot_wider(
    names_from = method,
    values_from = prej
  ) %>%
  mutate(across(all_of(method_names), ~round(.x, 3)))

power_table

lambda_check <- sim_result %>%
  group_by(r, n, dist, d) %>%
  summarise(
    n_unique_lam1 = n_distinct(lam1),
    .groups = "drop"
  )

all(lambda_check$n_unique_lam1 == 1)



#####cv for lam2 first
nsim <- 500
n <- 800
B <- 400
alpha <- 0.05
eps <- 0
nknots <- round(6*n^(1/7))
C_values <- c(NA_real_, 10, 50)
C_values <- NA_real_
method_names <- ifelse(is.na(C_values),"Restricted CV",paste0("C=", C_values))
scenarios <- data.frame(
  dist = c("N2", "N2", "N3", "N3","X2", "X2", "CL"),
  d = c(2.4, 3.5, 2, 3.5, 15, 20, NA),
  type = c("Size", "Power", "Size", "Power","Size", "Power", "Power")
)

generate_data <- function(n, dist, d){
  z <- runif(n)
  if(dist == "N2"){
    x <- rnorm(n) + d*(z < 0.4)
  }else if(dist == "N3"){
    x <- rnorm(n,0,1)
    x[z<0.4] <- rnorm(sum(z<0.4),d,1)
    x[z>0.8] <- rnorm(sum(z>0.8),0,9)
  }else if(dist == "X2"){
    x <- rchisq(n, df=5)
    x[z < 0.5] <- rchisq(sum(z < 0.5), df=d)
  }else if(dist == "CL"){
    x <- benchden::rberdev(n, dnum=23)
  }else{
    stop("Unknown distribution")
  }
  return(x)
}
#scenarios=scenarios[c(1,3,5),]
ncores <- max(1, parallel::detectCores() - 1)
cl <- parallel::makeCluster(ncores)
registerDoParallel(cl)
t1 <- Sys.time()
sim_result <- foreach(
  r = seq_len(nsim),
  .combine = "rbind",
  .packages = c("splines2", "quadprog","benchden"),
  .options.RNG = 1234
) %dorng% {
  do.call(rbind, lapply(seq_len(nrow(scenarios)), function(j){
    dist <- scenarios$dist[j]
    d <- scenarios$d[j]
    type <- scenarios$type[j]
    x <- generate_data(n, dist, d)
    # Same CV folds and initial bootstrap RNG
    # across all methods for this sample
    fit_seed <- sample.int(1e8, 1)
    do.call(rbind, lapply(seq_along(C_values), function(k){
      C <- C_values[k]
      set.seed(fit_seed)
      ans <- bmodetest(
        x,
        lower = if(dist == "X2") 0 else NULL,
        B = B,
        C = if(is.na(C)) NULL else C,
        eps = eps,
        nknots = nknots,
        cv = TRUE,
        parallel = FALSE
      )
      #stopifnot(ans$lam2 < ans$lam1)
      data.frame(
        r = r,
        n = n,
        dist = dist,
        d = d,
        type = type,
        method = method_names[k],
        C = C,
        lam1 = ans$lam1,
        lam2 = ans$lam2,
        lam_ratio = ans$lam2/ans$lam1,
        crit1 = ans$crit[1],
        crit2 = ans$crit[2],
        statistic = ans$statistic,
        pvalue = ans$pvalue,
        reject = as.numeric(ans$pvalue < alpha)
      )
    }))
  }))
}
elapsed <- difftime(Sys.time(), t1, units="hours")
parallel::stopCluster(cl)
foreach::registerDoSEQ()

elapsed

sim_summary <- sim_result %>%
  group_by(n, dist, d, type, method) %>%
  summarise(
    nsim = n(),
    prej = mean(reject),
    se = sqrt(prej*(1-prej)/nsim),
    median_lam1 = median(lam1),
    median_lam2 = median(lam2),
    median_ratio = median(lam_ratio),
    .groups = "drop"
  )

sim_summary

power_table <- sim_summary %>%
  mutate(
    method = factor(method, levels=method_names)
  ) %>%
  select(n, dist, d, type, method, prej) %>%
  pivot_wider(
    names_from = method,
    values_from = prej
  ) %>%
  mutate(across(all_of(method_names), ~round(.x, 3)))

power_table

lambda_check <- sim_result %>%
  group_by(r, n, dist, d) %>%
  summarise(
    n_unique_lam2 = n_distinct(lam2),
    .groups = "drop"
  )

all(lambda_check$n_unique_lam2 == 1)

n3lam=sim_result%>%filter(dist=="N3")

table(n3lam[n3lam$reject==0,'lam1'],n3lam[n3lam$reject==0,'lam2'])

pp=sim_result%>%filter(type=="Power")
sum(pp$lam2>100)



##### two cv lambdas
nsim <- 500
n <- 200
B <- 400
alpha <- 0.05
eps <- 0
nknots <- round(6*n^(1/7))
scenarios <- data.frame(
  dist = c("N2", "N2", "N3", "N3","X2", "X2", "CL"),
  d = c(2.4, 3.5, 2, 3.5, 15, 20, NA),
  #d = c(2.4, 3, 2, 3, 15, 20, NA),
  type = c("Size", "Power", "Size", "Power","Size", "Power", "Power")
)

generate_data <- function(n, dist, d){
  z <- runif(n)
  if(dist == "N2"){
    x <- rnorm(n) + d*(z < 0.4)
  }else if(dist == "N3"){
    x <- rnorm(n,0,1)
    x[z<0.4] <- rnorm(sum(z<0.4),d,1)
    x[z>0.8] <- rnorm(sum(z>0.8),0,9)
  }else if(dist == "X2"){
    x <- rchisq(n, df=5)
    x[z < 0.5] <- rchisq(sum(z < 0.5), df=d)
  }else if(dist == "CL"){
    x <- benchden::rberdev(n, dnum=23)
  }else{
    stop("Unknown distribution")
  }
  return(x)
}
#scenarios=scenarios[c(1,3,5),]
ncores <- max(1, parallel::detectCores() - 1)
cl <- parallel::makeCluster(ncores)
registerDoParallel(cl)
t1 <- Sys.time()
sim_result <- foreach(
  r = seq_len(nsim),
  .combine = "rbind",
  .packages = c("splines2", "quadprog","benchden"),
  .options.RNG = 1234
) %dorng% {
  do.call(rbind, lapply(seq_len(nrow(scenarios)), function(j){
    dist <- scenarios$dist[j]
    d <- scenarios$d[j]
    type <- scenarios$type[j]
    x <- generate_data(n, dist, d)
    # Same CV folds and initial bootstrap RNG
    # across all methods for this sample
    fit_seed <- sample.int(1e8, 1)
    do.call(rbind, lapply(seq_along(C_values), function(k){
      set.seed(fit_seed)
      ans <- bmodetest(
        x,
        lower = if(dist == "X2") 0 else NULL,
        B = B,
        eps = eps,
        nknots = nknots,
        cv = TRUE,
        parallel = FALSE
      )
      #stopifnot(ans$lam2 < ans$lam1)
      data.frame(
        r = r,
        n = n,
        dist = dist,
        d = d,
        type = type,
        lam1 = ans$lam1,
        lam2 = ans$lam2,
        lam_ratio = ans$lam2/ans$lam1,
        crit1 = ans$crit[1],
        crit2 = ans$crit[2],
        statistic = ans$statistic,
        pvalue = ans$pvalue,
        reject = as.numeric(ans$pvalue < alpha)
      )
    }))
  }))
}
elapsed <- difftime(Sys.time(), t1, units="hours")
parallel::stopCluster(cl)
foreach::registerDoSEQ()

elapsed

sim_summary <- sim_result %>%
  group_by(n, dist, d, type) %>%
  summarise(
    nsim = n(),
    prej = mean(reject),
    median_lam1 = median(lam1),
    median_lam2 = median(lam2),
    median_ratio = median(lam_ratio),
    lam1_greater_100 = mean(lam1>100),
    lam2_greater_100 = mean(lam2>100),
    lam1_greater_than_lam2 = mean(lam1>lam2),
    .groups = "drop"
  )

sim_summary

power_table <- sim_summary %>%
  select(n, dist, d, type, prej) %>%
  pivot_wider(
    names_from = method,
    values_from = prej
  ) %>%
  mutate(across(all_of(method_names), ~round(.x, 3)))

power_table



n <- 800
d <- 2
nsim <- 300
B <- 400
eps <- 0
nknots <- round(6*n^(1/7))
lam_values <- c(1, 100, 200, 300, 500, 1000, 10000)

ncores <- max(1, parallel::detectCores()-1)
cl <- parallel::makeCluster(ncores)
registerDoParallel(cl)

t1 <- Sys.time()
sim12 <- foreach(
  r = seq_len(nsim),
  .packages = c("splines2", "quadprog"),
  .export = c("bmodetest", "umfit", "bmfit", "modet"),
  .options.RNG = 1234
) %dorng% {
  # Generate N3 under the null
  z <- runif(n)
  x <- rnorm(n, 0, 1)
  x[z < 0.4] <- rnorm(sum(z < 0.4), d, 1)
  x[z > 0.8] <- rnorm(sum(z > 0.8), 0, 9)
  boot_seed <- sample.int(1e8, 1)
  fits <- lapply(lam_values, function(lam){
    set.seed(boot_seed)
    ans <- bmodetest(
      x,
      B = B,
      lam1 = lam,
      lam2 = lam,
      eps = eps,
      nknots = nknots,
      cv = FALSE,
      parallel = FALSE
    )
    list(
      lam = lam,
      xp = ans$xp,
      fhat1 = ans$fhat1,
      fhat2 = ans$fhat2,
      loss1 = ans$loss1,
      loss2 = ans$loss2, 
      pen1 = ans$pen1,
      pen2 = ans$pen2,
      kn = ans$kn,
      crit = ans$crit,
      statistic = ans$statistic,
      tb = ans$tb,
      pvalue = ans$pvalue
    )
  })
  names(fits) <- as.character(lam_values)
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
sim12_result <- bind_rows(lapply(sim12, function(res){
  bind_rows(lapply(res$fits, function(fit){
    data.frame(
      r = res$r,
      lam = fit$lam,
      crit1 = fit$crit[1],
      crit2 = fit$crit[2],
      statistic = fit$statistic,
      pvalue = fit$pvalue,
      reject = as.numeric(fit$pvalue < 0.05)
    )
  }))
}))
sim12_summary <- sim12_result %>%
  group_by(lam) %>%
  summarise(
    nsim = n(),
    prej = mean(reject),
    mean_stat = mean(statistic),
    median_stat = median(statistic),
    median_pvalue = median(pvalue),
    .groups = "drop"
  )

sim12_summary

dN3 <- function(x, d = 2){
  0.4*dnorm(x, 0, 1) +
    0.4*dnorm(x, d, 1) +
    0.2*dnorm(x, 0, 9)
  
}
plot_sim12 <- function(r, xlim = NULL){
  res <- sim12[[r]]
  oldpar <- par(mfrow=c(2, 4), mar=c(3, 3, 3, 1))
  on.exit(par(oldpar))
  for(fit in res$fits){
    xp <- fit$xp
    ftrue <- dN3(xp, d=2)
    ylim <- c(0, max(ftrue, fit$fhat1, fit$fhat2))
    plot(
      xp, ftrue,
      type = "l",
      lwd = 2,
      col = "black",
      ylim = ylim,
      xlim = if(is.null(xlim)) range(xp) else xlim,
      xlab = "x",
      ylab = "Density",
      main = paste0(
        "lambda=", fit$lam,
        "\np=", round(fit$pvalue, 3)
      )
    )
    lines(xp, fit$fhat1, col="blue", lwd=2)
    lines(xp, fit$fhat2, col="red", lwd=2)
    rug(fit$kn, col="darkgreen")
    legend(
      "topright",
      legend=c("True", "Unimodal", "Bimodal"),
      col=c("black", "blue", "red"),
      lty=1,
      cex=0.7,
      bty="n"
    )
  }
}
plot_sim12(1)
# Zoom into the central region
plot_sim12(1, xlim=c(-5, 7))
# Examine another sample
plot_sim12(10)

pvalue_wide <- sim12_result %>%
  select(r, lam, pvalue) %>%
  pivot_wider(
    names_from = lam,
    values_from = pvalue,
    names_prefix = "lam"
  )

interesting <- pvalue_wide %>%
  filter(
    lam100 >= 0.05,
    lam1000 < 0.05
  )

interesting




sim12_boot <- bind_rows(lapply(sim12, function(res){
  
  bind_rows(lapply(res$fits, function(fit){
    
    tb <- fit$tb
    
    crit95 <- if(length(tb) > 0){
      as.numeric(quantile(tb, 0.95))
    }else{
      NA_real_
    }
    
    data.frame(
      r = res$r,
      lam = fit$lam,
      statistic = fit$statistic,
      crit95 = crit95,
      diff95 = fit$statistic - crit95,
      prop_unimodal = if(length(tb) > 0){
        mean(tb == -1000)
      }else{
        NA_real_
      },
      pvalue = fit$pvalue
    )
  }))
}))
sim12_boot_summary <- sim12_boot %>%
  group_by(lam) %>%
  summarise(
    nboot = sum(!is.na(crit95)),
    mean_stat = mean(statistic),
    median_stat = median(statistic),
    median_crit95 = median(crit95, na.rm=TRUE),
    median_diff95 = median(diff95, na.rm=TRUE),
    mean_prop_unimodal = mean(prop_unimodal, na.rm=TRUE),
    .groups = "drop"
  )

sim12_boot_summary
library(ggplot2)

ggplot(sim12_boot, aes(x=factor(lam))) +
  geom_boxplot(
    aes(y=diff95),
    outlier.size=0.5
  ) +
  geom_hline(
    yintercept=0,
    linetype=2,
    color="red"
  ) +
  labs(
    x="Lambda",
    y="Observed statistic minus bootstrap critical value"
  ) +
  theme_bw()

sim12_ise <- bind_rows(lapply(sim12, function(res){
  
  bind_rows(lapply(res$fits, function(fit){
    
    xp <- fit$xp
    ftrue <- dN3(xp, d=2)
    dx <- diff(xp)[1]
    
    data.frame(
      r = res$r,
      lam = fit$lam,
      
      ise1 = sum((fit$fhat1 - ftrue)^2)*dx,
      ise2 = sum((fit$fhat2 - ftrue)^2)*dx,
      
      iae1 = sum(abs(fit$fhat1 - ftrue))*dx,
      iae2 = sum(abs(fit$fhat2 - ftrue))*dx,
      
      pvalue = fit$pvalue
    )
  }))
}))
sim12_ise %>%
  group_by(lam) %>%
  summarise(
    mean_ise1 = mean(ise1),
    mean_ise2 = mean(ise2),
    mean_iae1 = mean(iae1),
    mean_iae2 = mean(iae2),
    .groups = "drop"
  )
ggplot(sim12_ise, aes(x=factor(lam), y=ise1)) +
  geom_boxplot() +
  labs(
    x="Lambda",
    y="ISE of estimated unimodal density"
  ) +
  theme_bw()

xp_common <- seq(-40, 40, length.out=8001)
dx <- diff(xp_common)[1]

ftrue <- dN3(xp_common, d=2)

bias_var <- bind_rows(lapply(lam_values, function(lam){
  
  fmat <- sapply(sim12, function(res){
    
    fit <- res$fits[[as.character(lam)]]
    
    approx(
      x = fit$xp,
      y = as.numeric(fit$fhat1),
      xout = xp_common,
      yleft = 0,
      yright = 0
    )$y
  })
  
  fmean <- rowMeans(fmat)
  
  bias <- fmean - ftrue
  
  variance <- rowMeans((fmat - fmean)^2)
  
  data.frame(
    lam = lam,
    int_bias2 = sum(bias^2)*dx,
    int_var = sum(variance)*dx,
    mise = sum(bias^2 + variance)*dx
  )
}))

bias_var

bias_var %>%
  pivot_longer(
    cols = c(int_bias2, int_var),
    names_to = "component",
    values_to = "value"
  ) %>%
  ggplot(aes(x=factor(lam),
             y=value,
             fill=component)) +
  geom_col() +
  labs(
    x="Lambda",
    y="MISE decomposition",
    fill="Component"
  ) +
  theme_bw()


lam_plot <- c(1, 100, 300, 1000, 10000)

mean_fits <- bind_rows(lapply(lam_plot, function(lam){
  
  fmat <- sapply(sim12, function(res){
    
    fit <- res$fits[[as.character(lam)]]
    
    approx(
      x = fit$xp,
      y = as.numeric(fit$fhat1),
      xout = xp_common,
      yleft = 0,
      yright = 0
    )$y
  })
  
  fmean <- rowMeans(fmat)
  ftrue <- dN3(xp_common, d=2)
  
  data.frame(
    x = xp_common,
    lam = lam,
    fmean = fmean,
    ftrue = ftrue,
    bias = fmean - ftrue
  )
}))

ggplot(mean_fits, aes(x=x)) +
  geom_line(
    aes(y=ftrue),
    color="black",
    linewidth=1
  ) +
  geom_line(
    aes(y=fmean, color=factor(lam)),
    linewidth=0.8
  ) +
  coord_cartesian(xlim=c(-5, 7)) +
  labs(
    y="Density",
    color="Lambda"
  ) +
  theme_bw()
ggplot(mean_fits, aes(
  x=x,
  y=bias,
  color=factor(lam)
)) +
  geom_line(linewidth=0.8) +
  geom_hline(yintercept=0, linetype=2) +
  coord_cartesian(xlim=c(-5, 7)) +
  labs(
    y="Pointwise bias",
    color="Lambda"
  ) +
  theme_bw()


