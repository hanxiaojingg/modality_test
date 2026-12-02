library(foreach)
library(doParallel)
library(doRNG)
library(multimode)

nsim <- 1000
n <- 800
B <- 400
alpha <- 0.05

nknots <- round(6 * n^(1/7))
d_values <- c(0,2,2.4,3,3.3,3.6,4)
eps_values <- c(0, 0.01, 0.02)
other_methods <- c("SI", "HY", "FM", "HH", "CH", "ACR")

# Set up parallel computing
ncores <- max(1, parallel::detectCores() - 1)
cl <- parallel::makeCluster(ncores)
doParallel::registerDoParallel(cl)

t1 <- Sys.time()

sim_result <- foreach(
  r = seq_len(nsim),
  .combine = "rbind",
  .packages = c("splines2", "quadprog", "multimode"),
  .options.RNG = 1234
) %dorng% {
  
  # Generate x once for each replication
  z <- runif(n)
  # x <- rnorm(n, 0, 9)
  # x[z < 0.4] <- rnorm(sum(z < 0.4), 0, 1)
  # x[z > 0.6] <- rnorm(sum(z > 0.6), 3.5, 1)
  x <- rnorm(n, 0, 1)
  x[z < 0.4] <- rnorm(sum(z < 0.4), d, 1)  
  # Alternative distribution: chi-square mixture
  # x <- rchisq(n, 5)
  # x[z > 0.5] <- rchisq(sum(z > 0.5), 15)
  
  # 1. Our two methods
  p_ours <- sapply(eps_values, function(eps) {
    ans <- bmodetest(
      x,
      B = B,
      cv = TRUE,
      parallel = FALSE,
      eps = eps,
      epsrate = 1/7,
      nknots = nknots
    )
    ans$pvalue
  })
  
  # 2. Competing methods
  p_others <- sapply(other_methods, function(m) {
    ans <- multimode::modetest(
      x,
      method = m,
      B = B
    )
    ans$p.value
  })
  
  # 3. Combine all results
  pvalues <- c(p_ours, p_others)
  
  data.frame(
    r = r,
    method = c("Our0", "Our0.01", "Our0.02", other_methods),
    pvalue = as.numeric(pvalues),
    reject = as.numeric(pvalues < alpha)
  )
}

elapsed <- as.numeric(
  difftime(Sys.time(), t1, units = "secs")
)

# Close parallel cluster
parallel::stopCluster(cl)
foreach::registerDoSEQ()

# Empirical rejection rates
power_by_method <- aggregate(
  reject ~ method,
  data = sim_result,
  FUN = mean
)

names(power_by_method)[2] <- "power"
power_by_method
elapsed/3600







# Monte Carlo standard errors and confidence intervals
power_by_method$se <- with(
  power_by_method,
  sqrt(power * (1 - power) / nsim)
)

power_by_method$ci_lower <- with(
  power_by_method,
  power - 2 * se
)

power_by_method$ci_upper <- with(
  power_by_method,
  power + 2 * se
)

# Keep the original method order
power_by_method <- power_by_method[
  match(c("Our1", "Our2", other_methods),
        power_by_method$method),
]

rownames(power_by_method) <- NULL

print(power_by_method)
print(elapsed)

# Save individual simulation results
saveRDS(
  sim_result,
  file = paste0("sim_comparison_n", n, ".rds")
)




######## two normal ##########
library(foreach)
library(doParallel)
library(doRNG)
library(multimode)

nsim <- 1000
n <- 800
B <- 400
alpha <- 0.05

nknots <- round(6 * n^(1/7))
d_values <- c(2, 2.4, 3, 3.5, 4)
d_values <- c(2, 2.4, 3)
eps_values <- c(0, 0.01, 0.02)
other_methods <- c("SI", "HY", "FM", "HH", "CH", "ACR")

method_names <- c(
  paste0("Our", eps_values),
  other_methods
)

# Set up parallel computing
ncores <- max(1, parallel::detectCores() - 1)
cl <- parallel::makeCluster(ncores)
doParallel::registerDoParallel(cl)

t1 <- Sys.time()

sim_result <- foreach(
  r = seq_len(nsim),
  .combine = "rbind",
  .packages = c("splines2", "quadprog", "multimode"),
  .options.RNG = 1234
) %dorng% {
  
  # Generate underlying sample once per replication
  z <- runif(n)
  x0 <- rnorm(n, 0, 1)
  
  # Loop over different d values
  do.call(rbind, lapply(d_values, function(d) {
    
    # Generate normal mixture
    x <- x0 + d * (z < 0.4)
    
    # 1. Our methods with different epsilon values
    p_ours <- sapply(eps_values, function(eps) {
      ans <- bmodetest(
        x,
        B = B,
        cv = TRUE,
        parallel = FALSE,
        eps = eps,
        epsrate = 1/7,
        nknots = nknots
      )
      ans$pvalue
    })
    
    # 2. Competing methods
    p_others <- sapply(other_methods, function(m) {
      ans <- multimode::modetest(
        x,
        method = m,
        B = B
      )
      ans$p.value
    })
    
    # 3. Combine all results
    pvalues <- c(p_ours, p_others)
    
    data.frame(
      r = r,
      d = d,
      method = method_names,
      pvalue = as.numeric(pvalues),
      reject = as.numeric(pvalues < alpha)
    )
  }))
}

elapsed <- as.numeric(
  difftime(Sys.time(), t1, units = "secs")
)

# Close parallel cluster
parallel::stopCluster(cl)
foreach::registerDoSEQ()

# Total computation time in hours
elapsed / 3600


# library(dplyr)
# library(tidyr)

power_table <- sim_result %>%
  group_by(method, d) %>%
  summarise(
    power = mean(reject),
    .groups = "drop"
  ) %>%
  mutate(
    method = factor(method, levels = method_names)
  ) %>%
  arrange(method, d) %>%
  pivot_wider(
    names_from = d,
    values_from = power,
    names_prefix = "d="
  )

print(power_table)
two_normal_800=power_table


######## three normal ##########
library(foreach)
library(doParallel)
library(doRNG)
library(multimode)

nsim <- 700
n <- 200
B <- 400
alpha <- 0.05

nknots <- round(6 * n^(1/7))
d_values <- c(2, 2.5, 3.5)
#d_values <- c(2, 2.5, 3)
eps_values <- c(0, 0.01, 0.02)
other_methods <- c("SI", "HY", "FM", "HH", "CH", "ACR")

method_names <- c(
  paste0("Our", eps_values),
  other_methods
)

# Set up parallel computing
ncores <- max(1, parallel::detectCores() - 1)
cl <- parallel::makeCluster(ncores)
doParallel::registerDoParallel(cl)

t1 <- Sys.time()

sim_result <- foreach(
  r = seq_len(nsim),
  .combine = "rbind",
  .packages = c("splines2", "quadprog", "multimode"),
  .options.RNG = 1234
) %dorng% {
  
  # Generate underlying sample once per replication
  z <- runif(n)
  x0 <- rnorm(n, 0, 1)
  x0[z<0.2] <- rnorm(sum(z<0.2), 0, 9)
  
  # Loop over different d values
  do.call(rbind, lapply(d_values, function(d) {
    
    # Generate normal mixture
    x <- x0 + d * (z > 0.6)
    
    # 1. Our methods with different epsilon values
    p_ours <- sapply(eps_values, function(eps) {
      ans <- bmodetest(
        x,
        B = B,
        cv = TRUE,
        parallel = FALSE,
        eps = eps,
        epsrate = 1/7,
        nknots = nknots
      )
      ans$pvalue
    })
    
    # 2. Competing methods
    p_others <- sapply(other_methods, function(m) {
      ans <- multimode::modetest(
        x,
        method = m,
        B = B
      )
      ans$p.value
    })
    
    # 3. Combine all results
    pvalues <- c(p_ours, p_others)
    
    data.frame(
      r = r,
      d = d,
      method = method_names,
      pvalue = as.numeric(pvalues),
      reject = as.numeric(pvalues < alpha)
    )
  }))
}

elapsed <- as.numeric(
  difftime(Sys.time(), t1, units = "secs")
)

# Close parallel cluster
parallel::stopCluster(cl)
foreach::registerDoSEQ()

# Total computation time in hours
elapsed / 3600

three_normal_200_700 <- sim_result %>%
  group_by(method, d) %>%
  summarise(
    power = mean(reject),
    .groups = "drop"
  ) %>%
  mutate(
    method = factor(method, levels = method_names)
  ) %>%
  arrange(method, d) %>%
  pivot_wider(
    names_from = d,
    values_from = power,
    names_prefix = "d="
  )

three_normal_200 = round(three_normal_200_100[,-1]*100/800+three_normal_200_700[,-1]*700/800,2)
####### two chi ########
nsim <- 100
n <- 800
B <- 400
alpha <- 0.05

nknots <- round(6 * n^(1/7))
#d_values <- c(15, 20, 25)
d_values <- c(15,17,19)
eps_values <- c(0, 0.01, 0.02)
other_methods <- c("SI", "HY", "FM", "HH", "CH", "ACR")

method_names <- c(
  paste0("Our", eps_values),
  other_methods
)

# Set up parallel computing
ncores <- max(1, parallel::detectCores() - 1)
cl <- parallel::makeCluster(ncores)
doParallel::registerDoParallel(cl)

t1 <- Sys.time()

sim_result <- foreach(
  r = seq_len(nsim),
  .combine = "rbind",
  .packages = c("splines2", "quadprog", "multimode"),
  .options.RNG = 1234
) %dorng% {
  
  # Generate underlying sample once per replication
  z <- runif(n)
  x0 <- rchisq(n, 5)
  
  # Loop over different d values
  do.call(rbind, lapply(d_values, function(d) {
    
    # Generate normal mixture
    x <- c(x0[z<0.5], rchisq(sum(z>=0.5), d))
    
    # 1. Our methods with different epsilon values
    p_ours <- sapply(eps_values, function(eps) {
      ans <- bmodetest(
        x,
        lower = 0,
        B = B,
        cv = TRUE,
        parallel = FALSE,
        eps = eps,
        epsrate = 1/7,
        nknots = nknots
      )
      ans$pvalue
    })
    
    # 2. Competing methods
    p_others <- sapply(other_methods, function(m) {
      ans <- multimode::modetest(
        x,
        method = m,
        B = B
      )
      ans$p.value
    })
    
    # 3. Combine all results
    pvalues <- c(p_ours, p_others)
    
    data.frame(
      r = r,
      d = d,
      method = method_names,
      pvalue = as.numeric(pvalues),
      reject = as.numeric(pvalues < alpha)
    )
  }))
}

elapsed <- as.numeric(
  difftime(Sys.time(), t1, units = "secs")
)

# Close parallel cluster
parallel::stopCluster(cl)
foreach::registerDoSEQ()

# Total computation time in hours
elapsed / 3600

two_chi_800_200 <- sim_result %>%
  group_by(method, d) %>%
  summarise(
    power = mean(reject),
    .groups = "drop"
  ) %>%
  mutate(
    method = factor(method, levels = method_names)
  ) %>%
  arrange(method, d) %>%
  pivot_wider(
    names_from = d,
    values_from = power,
    names_prefix = "d="
  )


####### endpoint mode ########
# exponential and gamma mixture 0.5exp(1)+0.5gamma(d+1,1)
# exponential and truncated normal exp(1)
# two chisq 0.5chisq(2)+0.5chisq(d+2)

library(foreach)
library(doParallel)
library(doRNG)
library(multimode)

nsim <- 1000
n <- 800
B <- 400
alpha <- 0.05

nknots <- round(6 * n^(1/7))
d_values <- c(15, 20, 24, 28)
d_values <- c(15,17,19)
eps_values <- c(0, 0.01, 0.02)
other_methods <- c("SI", "HY", "FM", "HH", "CH", "ACR")

method_names <- c(
  paste0("Our", eps_values),
  other_methods
)

# Set up parallel computing
ncores <- max(1, parallel::detectCores() - 1)
cl <- parallel::makeCluster(ncores)
doParallel::registerDoParallel(cl)

t1 <- Sys.time()

sim_result <- foreach(
  r = seq_len(nsim),
  .combine = "rbind",
  .packages = c("splines2", "quadprog", "multimode"),
  .options.RNG = 1234
) %dorng% {
  
  # Generate underlying sample once per replication
  z <- runif(n)
  x0 <- rexp(n,1)
  
  # Loop over different d values
  do.call(rbind, lapply(d_values, function(d) {
    
    # Generate normal mixture
    x <- c(x0[z<0.5], rgamma(sum(z>=0.5), shape = d+1, rate = 1))
    
    # 1. Our methods with different epsilon values
    p_ours <- sapply(eps_values, function(eps) {
      ans <- bmodetest(
        x,
        lower = 0,
        B = B,
        cv = TRUE,
        parallel = FALSE,
        eps = eps,
        epsrate = 1/7,
        nknots = nknots
      )
      ans$pvalue
    })
    
    # 2. Competing methods
    p_others <- sapply(other_methods, function(m) {
      ans <- multimode::modetest(
        x,
        method = m,
        B = B
      )
      ans$p.value
    })
    
    # 3. Combine all results
    pvalues <- c(p_ours, p_others)
    
    data.frame(
      r = r,
      d = d,
      method = method_names,
      pvalue = as.numeric(pvalues),
      reject = as.numeric(pvalues < alpha)
    )
  }))
}

elapsed <- as.numeric(
  difftime(Sys.time(), t1, units = "secs")
)

# Close parallel cluster
parallel::stopCluster(cl)
foreach::registerDoSEQ()

# Total computation time in hours
elapsed / 3600


#### bathtub shaped
#### heavy tail unimodal
#### heavy tail bimodal
#### claw
#### three mode
#### decreasing
#### decreasing at first with another mode

n=300
x=rberdev(n, dnum=23)
ans1=bmodetest(x,B=2,parallel = FALSE)
hist(x,breaks=30,freq = FALSE)
lines(ans1$xp,ans1$fhat1,col=2)
lines(ans1$xp,ans1$fhat2,col=3,lty=2)
ans1$lam
ans2=bmodetest(x,B=2,parallel = FALSE,cv=FALSE,lam=0.1)
hist(x,breaks=30,freq = FALSE)
lines(ans2$xp,ans2$fhat1,col=2)
lines(ans2$xp,ans2$fhat2,col=3,lty=2)
ans2$lam
