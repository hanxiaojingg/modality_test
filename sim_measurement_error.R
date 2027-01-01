# Put deconmodetest_fixed_ratio.R in the working directory before sourcing.
library(foreach)
library(doParallel)
library(doRNG)
# source("deconmodetest_fixed_ratio.R")
# stopifnot(requireNamespace("multimode", quietly = TRUE),
#           requireNamespace("quadprog", quietly = TRUE))

n <- 600L                # Sample size in the original measurement error example
nsim <- 1000L            # Replications per error distribution and h
B <- 400L                # Bootstrap draws per test
alpha <- 0.05
seed <- 20261231L
h_values <- c(0.5, 1, 1.5, 2, 2.5)
settings <- expand.grid(h = h_values, error = c("Uniform", "Normal"),
                        stringsAsFactors = FALSE)
cores <- parallel::detectCores()
workers <- if (is.na(cores)) 1L else min(nsim, max(1L, cores - 1L))

# Return one row even if an individual test fails. Keep the message for diagnosis.
test_sample <- function(y, h, method, B) {
  tryCatch({
    lam1 <- lam2 <- NA_real_
    if (method == "Spline") {
      fit <- deconmodetest(y, h = h, B = B, C = 0.1, eps = 1, epsrate = 2/7,
                          parallel = FALSE)
      p <- fit$pvalue
      lam1 <- fit$lam1
      lam2 <- fit$lam2
    } else {
      p <- multimode::modetest(y, mod0 = 1, method = "ACR", B = B)$p.value
    }
    stopifnot(length(p) == 1L, is.finite(p), p >= 0, p <= 1)
    data.frame(method, pvalue = as.numeric(p), lam1, lam2, error_message = NA_character_)
  }, error = function(e) {
    data.frame(method, pvalue = NA_real_, lam1 = NA_real_, lam2 = NA_real_,
               error_message = conditionMessage(e))
  })
}

start_time <- Sys.time()
cl <- parallel::makeCluster(workers)
raw <- tryCatch({
  registerDoParallel(cl)
  foreach(r = seq_len(nsim), .combine = rbind,
          .export = c("deconmodetest", "test_sample"),
          .packages = c("quadprog", "multimode"), .options.RNG = seed) %dorng% {
    x <- rnorm(n, mean = 4 * rbinom(n, 1, 0.5), sd = 1)
    # Reuse each standardized error vector across h within its study.
    u <- runif(n, -1, 1)
    z <- rnorm(n)
    do.call(rbind, lapply(seq_len(nrow(settings)), function(i) {
      h <- settings$h[i]
      law <- settings$error[i]
      e <- if (law == "Uniform") h * u else (h / sqrt(3)) * z
      y <- x + e
      tests <- rbind(test_sample(y, h, "Spline", B), test_sample(y, h, "ACR", B))
      data.frame(replication = r, n = n, error = law, h = h, error_sd = h / sqrt(3),
                 tests, reject = tests$pvalue < alpha)
    }))
  }
}, finally = {
  parallel::stopCluster(cl)
  foreach::registerDoSEQ()
})
end_time <- Sys.time()

groups <- split(raw, list(raw$error, raw$h, raw$method), drop = TRUE)
summary_table <- do.call(rbind, lapply(groups, function(g) {
  valid <- !is.na(g$reject)
  completed <- sum(valid)
  rejected <- sum(g$reject[valid])
  rate <- if (completed > 0) rejected / completed else NA_real_
  data.frame(error = g$error[1], h = g$h[1], method = g$method[1],
             nsim = nrow(g), completed = completed, failed = sum(!valid),
             rejected = rejected, proportion_rejected = rate,
             mcse = if (completed > 0) sqrt(rate * (1 - rate) / completed) else NA_real_)
}))
summary_table <- summary_table[order(match(summary_table$error, c("Uniform", "Normal")),
                                      summary_table$h, match(summary_table$method, c("Spline","ACR"))), ]
rownames(summary_table) <- NULL
elapsed <- difftime(end_time, start_time, units = "hours")
result <- list(raw = raw, summary = summary_table, start_time = start_time,
               end_time = end_time, elapsed = elapsed, seed = seed, n = n, B = B,
               nsim = nsim, alpha = alpha, session = sessionInfo())
# outfile <- sprintf("measurement_error_n%d_nsim%d_B%d_seed%d.rds", n, nsim, B, seed)
# saveRDS(result, outfile)
print(summary_table, row.names = FALSE)
print(elapsed)
if (any(summary_table$failed > 0)) {
  warning("Some tests failed. Inspect subset(result$raw, !is.na(error_message)) before reporting rates.")
}




eps=1
error   h method nsim completed failed rejected proportion_rejected         mcse
Uniform 0.5 Spline 1000      1000      0     1000               1.000 0.0000000000
Uniform 0.5    ACR 1000      1000      0     1000               1.000 0.0000000000
Uniform 1.0 Spline 1000      1000      0      999               0.999 0.0009994999
Uniform 1.0    ACR 1000      1000      0      997               0.997 0.0017294508
Uniform 1.5 Spline 1000      1000      0      905               0.905 0.0092722705
Uniform 1.5    ACR 1000      1000      0      736               0.736 0.0139392970
Uniform 2.0 Spline 1000      1000      0      580               0.580 0.0156076904
Uniform 2.0    ACR 1000      1000      0       85               0.085 0.0088190136
Uniform 2.5 Spline 1000      1000      0      493               0.493 0.0158098387
Uniform 2.5    ACR 1000      1000      0       31               0.031 0.0054807846
Normal 0.5 Spline 1000      1000      0     1000               1.000 0.0000000000
Normal 0.5    ACR 1000      1000      0     1000               1.000 0.0000000000
Normal 1.0 Spline 1000      1000      0     1000               1.000 0.0000000000
Normal 1.0    ACR 1000      1000      0     1000               1.000 0.0000000000
Normal 1.5 Spline 1000      1000      0      975               0.975 0.0049371044
Normal 1.5    ACR 1000      1000      0      883               0.883 0.0101642019
Normal 2.0 Spline 1000      1000      0      661               0.661 0.0149692685
Normal 2.0    ACR 1000      1000      0      358               0.358 0.0151603430
Normal 2.5 Spline 1000      1000      0      129               0.129 0.0105999528
Normal 2.5    ACR 1000      1000      0      109               0.109 0.0098548973




n <- 600L
nsim <- 45
B <- 400L
h_values <- c(2, 2.5)
eps_values <- c(0.8, 1.4, 1.8)  # Raw multipliers; 0.8 is the current default
K_values <- c(14,16)
eps=1.4
epsrate <- 2/7
C <- 0.1
alpha <- 0.05
seed <- 20261231L
cores <- parallel::detectCores()
workers <- if (is.na(cores)) 1L else min(nsim, max(1L, cores - 1L))
start_time <- Sys.time()
cl <- parallel::makeCluster(workers)
raw <- tryCatch({
  registerDoParallel(cl)
  foreach(r = seq_len(nsim), .combine = rbind, .packages = "quadprog",
          .options.RNG = seed) %dorng% {
            x <- rnorm(n, mean = 4 * rbinom(n, 1L, 0.5), sd = 1)
            u <- runif(n, -1, 1)
            boot_seed <- sample.int(.Machine$integer.max, length(h_values))
            do.call(rbind, lapply(seq_along(h_values), function(j) {
              h <- h_values[j]
              y <- x + h * u
              do.call(rbind, lapply(K_values, function(K) {
                # Within each (replicate, h), reuse the bootstrap random numbers.
                # Each epsilon still samples from its own fitted null density.
                set.seed(boot_seed[j])
                fit <- tryCatch(
                  deconmodetest(y, h = h, B = B, eps = eps, epsrate = epsrate,K=K,
                                C = C, parallel = FALSE),
                  error = function(e) e
                )
                failed <- inherits(fit, "error")
                data.frame(
                  r = r, n = n, h = h, K=K,eps = eps, eps_actual = eps * n^(-epsrate),
                  lam1 = if (failed) NA_real_ else fit$lam1,
                  lam2 = if (failed) NA_real_ else fit$lam2,
                  statistic = if (failed) NA_real_ else fit$statistic,
                  two_modes = if (failed) NA else fit$two_modes,
                  pvalue = if (failed) NA_real_ else fit$pvalue,
                  error_message = if (failed) conditionMessage(fit) else NA_character_
                )
              }))
            }))
          }
}, finally = {
  parallel::stopCluster(cl)
  foreach::registerDoSEQ()
})
end_time <- Sys.time()
elapsed <- difftime(end_time, start_time, units = "hours")

raw$reject <- raw$pvalue < alpha
groups <- split(raw, list(raw$h, raw$K), drop = TRUE)
summary_table <- do.call(rbind, lapply(groups, function(g) {
  ok <- is.finite(g$pvalue)
  completed <- sum(ok)
  rejected <- sum(g$reject[ok])
  power <- if (completed > 0) rejected / completed else NA_real_
  data.frame(
    h = g$h[1], eps = g$eps[1], eps_actual = g$eps_actual[1],K=g$K[1],
    nsim = nrow(g), completed = completed, failed = sum(!ok), rejected = rejected,
    power = power, mcse = if (completed > 0) sqrt(power * (1 - power) / completed) else NA_real_,
    prop_two_modes = if (completed > 0) mean(g$two_modes[ok]) else NA_real_,
    median_lam1 = median(g$lam1[ok]), median_lam2 = median(g$lam2[ok])
  )
}))
summary_table <- summary_table[order(summary_table$h, summary_table$K), ]
rownames(summary_table) <- NULL
power_table <- with(summary_table, tapply(power, list(h = h, K=K), identity))
# outfile <- sprintf("uniform_eps_n%d_nsim%d_%s.rds", n, nsim, format(start_time, "%Y%m%d_%H%M%S"))
# saveRDS(list(raw = raw, summary = summary_table, power_table = power_table,
#              n = n, B = B, nsim = nsim, alpha = alpha, C = C, epsrate = epsrate,
#              seed = seed, start_time = start_time, end_time = end_time, elapsed = elapsed),
#         outfile)
print(round(power_table, 3))
print(summary_table, row.names = FALSE)
print(elapsed)

if (any(summary_table$failed > 0L)) warning("Inspect failures in raw$error_message before interpreting power.")
