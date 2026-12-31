# Put deconmodetest_fixed_ratio.R in the working directory before sourcing.
library(foreach)
library(doParallel)
library(doRNG)
source("deconmodetest_fixed_ratio.R")
stopifnot(requireNamespace("multimode", quietly = TRUE),
          requireNamespace("quadprog", quietly = TRUE))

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
      fit <- deconmodetest(y, h = h, B = B, C = 0.1, eps = 0.8, epsrate = 2/7,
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
outfile <- sprintf("measurement_error_n%d_nsim%d_B%d_seed%d.rds", n, nsim, B, seed)
saveRDS(result, outfile)
print(summary_table, row.names = FALSE)
print(elapsed)
if (any(summary_table$failed > 0)) {
  warning("Some tests failed. Inspect subset(result$raw, !is.na(error_message)) before reporting rates.")
}
