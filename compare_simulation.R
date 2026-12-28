# Source this file from the directory containing modality_fixed_ratio.R.
# Sourcing defines the functions. To start ONE job later, for example:
# ans <- run_comparison("N2", 200)
# ans$table

library(foreach)
library(doParallel)
library(doRNG)

# Draft grids. Edit any one vector independently before the manuscript runs.
comparison_grids <- list(
  N2 = list(
    #"200" = c(1, 2, 2.2, 2.4, 2.6, 2.8, 3, 3.2, 3.4, 3.6, 3.8, 4, 4.5),
    "200" = c(2.2, 3.2, 3.4, 3.6, 3.8, 4, 4.5),
    "800" = c(1, 2.2, 2.4, 2.6, 2.8, 3, 3.2, 3.4)
  ),
  N3 = list(
    "200" = c(2.4, 2.6, 2.8),
    #"200" = c(1, 2, 2.2, 2.4, 2.6, 2.8, 3, 3.2, 3.4, 3.6, 4, 4.5, 5),
   # "800" = c(2)
    "800" = c(1, 1.7, 2.2, 2.4, 2.6 ,2.8, 3, 3.2, 3.5)
  ),
  X2 = list(
    "200" = c(10, 14, 15, 17, 19, 21, 23, 25, 27, 29, 31),
    "800" = c(14, 15, 16, 17, 18, 19, 20, 22, 24)
  ),
  EG = list(
    "200" = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1, 1.2, 2, 2.5, 3),
    "800" = c(0.2, 0.5, 0.6, 0.7, 1, 1.5, 2)
  )
)

draw_comparison_sample <- function(dist, n, d) {
  u <- runif(n)
  switch(dist,
         N2 = rnorm(n, mean = ifelse(u < 0.4, 0, d), sd = 1),
         N3 = rnorm(n, mean = ifelse(u < 0.4, d, 0), sd = ifelse(u > 0.8, 9, 1)),
         X2 = rchisq(n, df = ifelse(u < 0.5, 5, d)),
         # Gamma(shape=1, rate=3) is exactly exponential(rate=3).
         EG = rgamma(n, shape = ifelse(u < 0.3, 1, 3*d + 1), rate = 3)
  )
}


run_comparison <- function(dist, n, d_values = NULL, nsim = 1000L,
                           B = 400L, eps = 0.8, epsrate = 2/7, C = 0.1,
                           alpha = 0.05, seed = 26001L, workers = NULL,
                           known_lower = NULL, hy_interval = NULL,
                           out_dir = ".") {
  dist <- match.arg(dist, names(comparison_grids))
  stopifnot(length(n) == 1L, n %in% c(200L, 800L))
  if (is.null(d_values)) d_values <- comparison_grids[[dist]][[as.character(n)]]
  if (is.null(known_lower) && dist %in% c("EG","X2")) known_lower <- 0
  stopifnot(length(d_values) > 0L, all(is.finite(d_values)), !anyDuplicated(d_values),
            all(d_values >= 0), dist != "X2" || all(d_values > 0),
            nsim >= 1, nsim == as.integer(nsim), B >= 1, B == as.integer(B),
            alpha > 0, alpha < 1, is.null(known_lower) || identical(as.numeric(known_lower), 0),
            is.null(hy_interval) || (length(hy_interval) == 2L &&
                                       all(is.finite(hy_interval)) && hy_interval[1] < hy_interval[2]))
  packages <- c("multimode", "splines2", "quadprog", "foreach", "doParallel", "doRNG")
  versions <- vapply(packages, function(p) as.character(packageVersion(p)), character(1))
  our_methods <- paste0("Ours_eps",eps)
  eps_by_method <- setNames(eps, our_methods)
  methods <- c(our_methods, "SI", "HY", "FM", "HH", "CH", "ACR")
  jobs <- expand.grid(r = seq_len(nsim), d = d_values)
  job_seed <- seed + 10000L * match(dist, names(comparison_grids)) + n
  if (is.null(workers)) {
    cores <- parallel::detectCores()
    workers <- if (is.na(cores)) 1L else max(1L, cores - 1L)
  }
  workers <- min(workers, nrow(jobs))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  start <- Sys.time()
  cl <- parallel::makeCluster(workers)
  raw <- tryCatch({
    registerDoParallel(cl)
    foreach(i = seq_len(nrow(jobs)), .combine = rbind,
            .packages = c("splines2", "quadprog", "multimode"),
            .export = c("draw_comparison_sample", "bmodetest_fixed_ratio",
                        "ratio_umfit", "ratio_bmfit", "ratio_modet"),
            .options.RNG = job_seed) %dorng% {
              d <- jobs$d[i]
              x <- draw_comparison_sample(dist, n, d)
              interval <- if (is.null(hy_interval)) range(x) else hy_interval
              test_seeds <- sample.int(.Machine$integer.max, length(methods))
              do.call(rbind, lapply(seq_along(methods), function(j) {
                m <- methods[j]
                set.seed(test_seeds[j])
                warnings_seen <- character()
                t0 <- Sys.time()
                v <- tryCatch(withCallingHandlers({
                  if (m %in% our_methods) {
                    fit <- bmodetest_fixed_ratio(x, C = C, B = B, eps = eps_by_method[[m]],
                                                 epsrate = epsrate, K = 8, nknots = round(6*n^(1/7)),
                                                 lower = known_lower)
                    list(p = fit$pvalue, lam1 = fit$lam1, lam2 = fit$lam2)
                  } else {
                    args <- list(data = x, mod0 = 1, method = m, B = B)
                    if (m == "HY") {
                      args$lowsup <- interval[1]
                      args$uppsup <- interval[2]
                      args$alpha <- alpha
                    }
                    fit <- do.call(multimode::modetest, args)
                    list(p = as.numeric(fit$p.value), lam1 = NA_real_, lam2 = NA_real_)
                  }
                }, warning = function(w) {
                  warnings_seen <<- c(warnings_seen, conditionMessage(w))
                  invokeRestart("muffleWarning")
                }), error = function(e) list(p = NA_real_, lam1 = NA_real_,
                                             lam2 = NA_real_, error = conditionMessage(e)))
                auto <- isTRUE(m %in% our_methods && v$p == 2)
                ok <- length(v$p) == 1L && is.finite(v$p) && (auto || (v$p >= 0 && v$p <= 1))
                err <- if (!is.null(v$error)) v$error else if (!ok) "Invalid p-value" else NA_character_
                data.frame(dist = dist, n = n, d = d, r = jobs$r[i], method = m,
                           pvalue = if (ok) v$p else NA_real_, reject = if (ok) v$p < alpha else NA,
                           auto_nonreject = auto, lam1 = v$lam1, lam2 = v$lam2,
                           hy_lo = if (m == "HY") interval[1] else NA_real_,
                           hy_hi = if (m == "HY") interval[2] else NA_real_,
                           seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")),
                           warning = paste(unique(warnings_seen), collapse = " | "), error = err)
              }))
            }
  }, finally = {
    parallel::stopCluster(cl)
    foreach::registerDoSEQ()
  })
  summary <- do.call(rbind, lapply(split(raw, raw[c("method", "d")], drop = TRUE), function(z) {
    use <- !is.na(z$reject)
    k <- sum(use)
    p <- if (k) mean(z$reject[use]) else NA_real_
    data.frame(dist = dist, n = n, d = z$d[1], method = z$method[1],
               nsim = nrow(z), completed = k, failed = sum(!use), nreject = sum(z$reject[use]),
               prej = p, se = if (k) sqrt(p*(1-p)/k) else NA_real_)
  }))
  table <- matrix(NA_real_, length(methods), length(d_values),
                  dimnames = list(methods, paste0("d=", signif(d_values, 6))))
  table[cbind(match(summary$method, methods), match(summary$d, d_values))] <- summary$prej
  end <- Sys.time()
  result <- list(raw = raw, summary = summary, table = table, start = start, end = end,
                 elapsed = end-start, settings = list(dist = dist, n = n, d_values = d_values,
                                                      nsim = nsim, B = B, alpha = alpha, eps = eps, epsrate = epsrate, C = C, K = 8,
                                                      knot_multiplier = 6, known_lower = known_lower, hy_interval = hy_interval,
                                                      job_seed = job_seed, versions = versions, R_version = R.version.string))
  stem <- file.path(out_dir, paste("comparison", dist, n, format(start, "%Y%m%d_%H%M%S"), sep="_"))
  saveRDS(result, paste0(stem, ".rds"))
  #write.csv(table, paste0(stem, "_table.csv"))
  write.csv(summary, paste0(stem, "_summary.csv"), row.names = FALSE)
  print(round(table, 3))
  print(result$elapsed)
  if (any(summary$failed)) message("Check failed counts and raw$error before using rates.")
  invisible(result)
}

ans_N3_200_1 <- run_comparison("N3", 200, nsim=1000)

#eps=0.6
ans_N3_200_1 <- run_comparison("N3", 200, nsim=1000)
              d=1   d=2 d=2.2
Ours_eps0.6 0.015 0.021 0.037
SI          0.000 0.000 0.000
HY          0.385 0.406 0.401
FM          0.961 0.880 0.853
HH          0.000 0.001 0.003
CH          0.011 0.032 0.052
ACR         0.042 0.087 0.130
Time difference of 14.20114 hours
#eps=0.8
ans_N3_200_2 <- run_comparison("N3", 200, nsim=1000)
