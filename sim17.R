library(foreach)
library(doParallel)
library(doRNG)
library(splines2)
library(quadprog)

nsim <- 500
n <- 800
B <- 400
alpha <- 0.05
C_value <- 0.1
nknots <- round(6 * n^(1/7))
K_values <- c(A = 8, D = 20)

# The original Study 14 function uses max scaling internally.
# If using the updated version, request max scaling explicitly.
has_penalty_scale <- "penalty_scale" %in% names(formals(bmodetest))
stopifnot(all(c("C", "K", "nknots") %in% names(formals(bmodetest))))

ncores <- parallel::detectCores()
ncores <- if (is.na(ncores)) 1L else max(1L, ncores - 1L)

t1 <- Sys.time()
cl <- parallel::makeCluster(ncores)
doParallel::registerDoParallel(cl)

sim17_result <- tryCatch(
  foreach(
    r = seq_len(nsim),
    .combine = "rbind",
    .packages = c("splines2", "quadprog"),
    .export = c("bmodetest", "umfit", "bmfit", "modet"),
    .options.RNG = 17001
  ) %dorng% {
    
    # N3 null: 0.4 N(0,1) + 0.4 N(2,1) + 0.2 N(0,81)
    z <- runif(n)
    x_n3 <- rnorm(
      n,
      mean = ifelse(z >= 0.4 & z < 0.8, 2, 0),
      sd = ifelse(z >= 0.8, 9, 1)
    )
    
    # X2 alternative: 0.5 chi-square(5) + 0.5 chi-square(20)
    x_x2 <- rchisq(n, df = ifelse(runif(n) < 0.5, 5, 20))
    
    samples <- list(N3 = x_n3, X2 = x_x2)
    fit_seeds <- c(N3 = sample.int(.Machine$integer.max, 1),
                   X2 = sample.int(.Machine$integer.max, 1))
    
    do.call(rbind, lapply(names(samples), function(dist) {
      do.call(rbind, lapply(names(K_values), function(method) {
        
        # Start A and D from the same seed within each sample.
        set.seed(fit_seeds[[dist]])
        
        args <- list(
          x = samples[[dist]],
          B = B,
          cv = TRUE,
          parallel = FALSE,
          eps = 0,
          C = C_value,
          nknots = nknots,
          K = K_values[[method]]
        )
        if (has_penalty_scale) args$penalty_scale <- "max"
        
        ans <- do.call(bmodetest, args)
        
        # In Study 14, pvalue = 2 means automatic nonrejection.
        # These samples count in the rejection rate and have no critical value.
        auto_nonreject <- ans$pvalue == 2
        crit95 <- if (auto_nonreject) {
          NA_real_
        } else {
          unname(quantile(ans$tb, probs = 1 - alpha, type = 1))
        }
        
        data.frame(
          r = r,
          dist = dist,
          d = if (dist == "N3") 2 else 20,
          type = if (dist == "N3") "Size" else "Power",
          method = method,
          K = K_values[[method]],
          nkn = length(ans$kn),
          lam0 = ans$lam0,
          lam1 = ans$lam1,
          lam2 = ans$lam2,
          statistic = as.numeric(ans$statistic),
          crit95 = crit95,
          stat_minus_crit95 = as.numeric(ans$statistic) - crit95,
          pvalue = ans$pvalue,
          reject = as.integer(ans$pvalue < alpha),
          auto_nonreject = auto_nonreject,
          fit_seed = fit_seeds[[dist]]
        )
      }))
    }))
  },
  finally = {
    parallel::stopCluster(cl)
    foreach::registerDoSEQ()
  }
)

elapsed <- Sys.time() - t1

# Estimated size or power for each method
sim17_summary <- do.call(rbind, lapply(
  split(sim17_result, list(sim17_result$dist, sim17_result$method)),
  function(z) {
    p <- mean(z$reject)
    data.frame(
      dist = z$dist[1],
      type = z$type[1],
      method = z$method[1],
      K = z$K[1],
      nsim = nrow(z),
      nreject = sum(z$reject),
      prej = p,
      se = sqrt(p * (1 - p) / nrow(z)),
      median_lam0 = median(z$lam0),
      auto_nonreject_rate = mean(z$auto_nonreject)
    )
  }
))

# Paired comparison: how often did changing K change the decision?
paired <- merge(
  subset(sim17_result, method == "A", select = c(r, dist, reject)),
  subset(sim17_result, method == "D", select = c(r, dist, reject)),
  by = c("r", "dist"),
  suffixes = c("_A", "_D")
)

sim17_paired <- do.call(rbind, lapply(split(paired, paired$dist), function(z) {
  delta <- z$reject_D - z$reject_A
  data.frame(
    dist = z$dist[1],
    A_only_rejects = sum(delta == -1),
    D_only_rejects = sum(delta == 1),
    prej_D_minus_A = mean(delta),
    paired_se = sd(delta) / sqrt(nrow(z))
  )
}))

saveRDS(
  list(results = sim17_result, summary = sim17_summary,
       paired = sim17_paired, elapsed = elapsed),
  "study17_A_vs_D_C01_n800.rds"
)

print(sim17_summary, digits = 4, row.names = FALSE)
print(sim17_paired, digits = 4, row.names = FALSE)
print(elapsed)