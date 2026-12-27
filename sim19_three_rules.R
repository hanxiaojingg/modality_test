# Put both scripts in the working directory, then source this file.
library(foreach)
library(doParallel)
library(doRNG)
source("modality_three_rules.R")

n <- 200L
nsim <- 800L
B <- 400L
alpha <- 0.05
seed <- 19001L
scenarios <- c("N2","N3", "X2","X22")  # For N3 only, use "N3".
eps_values <- c(0.5,0.6)     # For the initial six settings, use 0.
epsrate <- 2/7
C_value <- c(0.1)
K_tail <- 8L
settings <- expand.grid(
  knot_mult = 6,
 # rule = c("shared_bimodal", "restricted", "fixed_ratio"),
  rule = c("fixed_ratio"),
  C = C_value,
  eps = eps_values,
  stringsAsFactors = FALSE
)
settings$nknots <- round(settings$knot_mult * n^(1/7))
# For a follow-up, subset settings here to the rules and knot counts of interest.
stopifnot(all(scenarios %in% c("N2","N3", "X2","X22")), !anyDuplicated(scenarios))
cores <- parallel::detectCores()
workers <- if (is.na(cores)) 1L else max(1L, min(nsim, cores - 1L))
start_time <- Sys.time()
cl <- parallel::makeCluster(workers)
doParallel::registerDoParallel(cl)

results <- tryCatch({
  foreach(r = seq_len(nsim), .combine = rbind,
          .packages = c("splines2", "quadprog"),
   #       .export = c("bmodetest_rules", "study19_umfit", "study19_bmfit", "study19_modet"),
          .options.RNG = seed) %dorng% {
    # Draw the samples and seeds before fitting to keep settings paired.
    u <- runif(n)
    samples <- list(
      N2 = rnorm(n, mean = ifelse(u < 0.4, 2.4, 0), sd = 1),
      N3 = rnorm(n, mean = ifelse(u < 0.4, 2, 0), sd = ifelse(u > 0.8, 9, 1)),
      X2 = rchisq(n, df = ifelse(runif(n) < 0.5, 5, 20)),
      X22 = rchisq(n, df = ifelse(runif(n) < 0.5, 5, 15))
    )
    folds <- lapply(samples, function(x) sample(rep(1:10, length.out = n)))
    boot_seed <- setNames(sample.int(.Machine$integer.max, 4L), names(samples))
    do.call(rbind, lapply(scenarios, function(dist) {
      do.call(rbind, lapply(seq_len(nrow(settings)), function(j) {
        s <- settings[j, ]
        set.seed(boot_seed[[dist]])
        t0 <- Sys.time()
        a <- bmodetest_rules(samples[[dist]], rule = s$rule, C = s$C,
                             B = B, eps = s$eps, epsrate = epsrate,
                             nknots = s$nknots, K = K_tail, folds = folds[[dist]])
        fit_seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
        stopifnot(switch(s$rule,
          shared_bimodal = a$lam1 == a$lam2,
          restricted = a$lam2 < a$lam1,
          fixed_ratio = isTRUE(all.equal(a$lam2, s$C * a$lam1))))
        data.frame(
          r = r, dist = dist, type = if (dist == "X2") "Power" else "Size",
          n = n, 
          #d = if (dist == "N3") 2 else 20, 
          B = B, rule = s$rule,
          knot_mult = s$knot_mult, nknots = s$nknots, final_knots = length(a$kn),
          K = K_tail, eps = s$eps, epsrate = epsrate, eps_actual = s$eps / n^epsrate,
          C = if (s$rule == "fixed_ratio") s$C else NA_real_,
          lam0 = a$lam0, lam1 = a$lam1, lam2 = a$lam2, statistic = a$statistic,
          crit95 = if (length(a$tb)) unname(quantile(a$tb, 0.95, type = 1)) else NA_real_,
          loss1 = a$loss1, loss2 = a$loss2, pen1 = a$pen1, pen2 = a$pen2,
          pvalue = a$pvalue, auto_nonreject = a$pvalue == 2,
          reject = as.integer(a$pvalue < alpha), seconds = fit_seconds
        )
      }))
    }))
  }
}, finally = {
  parallel::stopCluster(cl)
  foreach::registerDoSEQ()
})

groups <- c("dist", "type", "rule", "knot_mult", "C", "eps", "eps_actual")
summary19 <- do.call(rbind, lapply(split(results, results[groups], drop = TRUE), function(z) {
  p <- mean(z$reject)
  data.frame(z[1, groups, drop = FALSE], nsim = nrow(z), nreject = sum(z$reject),
             prej = p, se = sqrt(p * (1 - p) / nrow(z)),
             median_lam1 = median(z$lam1), median_lam2 = median(z$lam2),
             mean_final_knots = mean(z$final_knots), mean_seconds = mean(z$seconds))
}))
rownames(summary19) <- NULL
end_time <- Sys.time()
elapsed <- end_time - start_time
elapsed
# output_file <- paste0("study19_", format(start_time, "%Y%m%d_%H%M%S"), ".rds")
# saveRDS(list(results = results, summary = summary19, settings = settings,
#              start_time = start_time, end_time = end_time, elapsed = elapsed,
#              seed = seed), output_file)
print(summary19, digits = 4, row.names = FALSE)
print(elapsed)
message("Saved ", output_file)
