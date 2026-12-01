library(foreach)
library(doParallel)
library(doRNG)
library(multimode)

nsim <- 1000
n <- 800
B <- 400
alpha <- 0.05

nknots <- round(6 * n^(1/7))

eps_values <- c(0, 0.01, 0.02, 0.05)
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
  x[z < 0.4] <- rnorm(sum(z < 0.4), 3.5, 1)  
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
    method = c("Our1", "Our2", "Our3", "Our4", other_methods),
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
