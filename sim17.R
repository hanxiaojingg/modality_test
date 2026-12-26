library(foreach)
library(doParallel)
library(doRNG)
library(splines2)
library(quadprog)

nsim <- 500
n <- 800
B <- 400
alpha <- 0.05
C_value <- NULL
nknots_values <- c(round(6 * n^(1/7)),round(8 * n^(1/7)))
K_values <- c(8, 10)
##use bmodetest14.R
# The original Study 14 function uses max scaling internally.
# If using the updated version, request max scaling explicitly.

ncores <- parallel::detectCores()
ncores <- if (is.na(ncores)) 1L else max(1L, ncores - 1L)

t1 <- Sys.time()
cl <- parallel::makeCluster(ncores)
doParallel::registerDoParallel(cl)

sim17_result <- foreach(
    r = seq_len(nsim),
    .combine = "rbind",
    .packages = c("splines2", "quadprog"),
    .options.RNG = 17001
  ) %dorng% {
    # N3 null: 0.4 N(0,1) + 0.4 N(2,1) + 0.2 N(0,81)
    z <- runif(n)
    x_n3 <- rnorm(n)
    x_n3[z<0.4]=rnorm(sum(z<0.4),2,1)
    x_n3[z>0.8]=rnorm(sum(z>0.8),0,9)
    out=lapply(1:length(nknots_values), function(j) {
        # Start A and D from the same seed within each sample.
        ans <- bmodetest(
          x = x_n3,
          B = B,
          cv = TRUE,
          parallel = FALSE,
          eps = 0,
          C = C_value,
          nknots = nknots_values[j],
          K = 8
        )
        data.frame(
          r = r,
          nknots = nknots_values[j],
          nkn = length(ans$kn),
          lam0 = ans$lam0,
          lam1 = ans$lam1,
          lam2 = ans$lam2,
          statistic = as.numeric(ans$statistic),
          pvalue = ans$pvalue,
          reject = as.integer(ans$pvalue < alpha)
        )
      })
      out
  }
stopCluster(cl)
registerDoSEQ()
elapsed <- Sys.time() - t1
elapsed


# Estimated size or power for each method
sim17_results = do.call(rbind, sim17_result)
sim17_summary <- do.call(rbind, lapply(
  split(sim17_results, sim17_results$nknots,drop=TRUE),
  function(z) {
    p <- mean(z$reject)
    data.frame(
      nknots = z$nknots[1],
      nsim = nrow(z),
      nreject = sum(z$reject),
      prej = p,
      se = sqrt(p * (1 - p) / nrow(z)),
      median_lam0 = median(z$lam0),
      median_lam1 = median(z$lam1),
      median_lam2 = median(z$lam2)
    )
  }
))
print(sim17_summary, digits = 4, row.names = FALSE)

# Paired comparison: how often did changing K change the decision?
paired <- merge(
  subset(sim17_result, method == "A", select = c(r, reject)),
  subset(sim17_result, method == "D", select = c(r, reject)),
  by = c("r"),
  suffixes = c("_A", "_D")
)

sim17_paired <- do.call(rbind, lapply(split(paired, paired$dist), function(z) {
  delta <- z$reject_D - z$reject_A
  data.frame(
    A_only_rejects = sum(delta == -1),
    D_only_rejects = sum(delta == 1),
    prej_D_minus_A = mean(delta),
    paired_se = sd(delta) / sqrt(nrow(z))
  )
}))


print(sim17_summary, digits = 4, row.names = FALSE)
print(sim17_paired, digits = 4, row.names = FALSE)
print(elapsed)





n = 800
B = 400
nloop = 500
K_values = c(8,10)

cl = makeCluster(9)
registerDoParallel(cl)
t1 <- Sys.time()
sim18 = foreach(
  r = 1:nloop,
  .combine = rbind,
  .packages = c("splines2", "quadprog"),
  .options.RNG = 1234
) %dorng% {
  z = runif(n)
  x = rnorm(n)
  x[z < 0.4] = rnorm(sum(z < 0.4), 2, 1)
  x[z > 0.8] = rnorm(sum(z > 0.8), 0, 9)
  
  # Same CV folds and bootstrap uniforms across C
  seed = sample.int(1e8, 1)
  
  out = lapply(K_values, function(K){
    
    set.seed(seed)
    
    ans = bmodetest(
      x,
      B = B,
      C = NULL,
      eps = 0,
      nknots = round(6*n^(1/7)),
      cv = TRUE,
      K = K,
      parallel = FALSE
    )
    data.frame(
      r = r,
      n = n,
      K = K,
      eps = 0,
      B = B,
      nkn = length(ans$kn),
      lam0 = ans$lam0,
      lam1 = ans$lam1,
      lam2 = ans$lam2,
      pvalue = ans$pvalue
    )
  })
  
  do.call(rbind, out)
}
elapsed <- difftime(Sys.time(), t1, units="hours")
parallel::stopCluster(cl)
foreach::registerDoSEQ()
elapsed

sim18_summary <- do.call(rbind, lapply(
  split(sim18, sim18$K,drop=TRUE),
  function(z) {
    p <- mean(z$pvalue<0.05)
    data.frame(
      K = z$K[1],
      nsim = nrow(z),
      nreject = sum(z$reject),
      prej = p,
      se = sqrt(p * (1 - p) / nrow(z)),
      median_lam0 = median(z$lam0),
      median_lam1 = median(z$lam1),
      median_lam2 = median(z$lam2)
    )
  }
))
print(sim18_summary, digits = 4, row.names = FALSE)
