library(doParallel)
library(doRNG)
library(dplyr)
library(tidyr)
library(ggplot2)

n = 800
d = 2
nloop = 500
settings = data.frame(
  method = c("A", "B", "C", "D"),
  nk = round(c(6,12,18,6)*n^(1/7)),
  K = c(8,8,8,20)
)
settings
xp = seq(-45,45,length.out=9001)
dx = xp[2]-xp[1]
ftrue = 0.4*dnorm(xp,0,1) +
  0.4*dnorm(xp,d,1) +
  0.2*dnorm(xp,0,9)
cl = makeCluster(9)
registerDoParallel(cl)
start_time = Sys.time()
sim16 = foreach(
  r = 1:nloop,
  .packages = c("splines2","quadprog"),
  .options.RNG = 1234
) %dorng% {
  # Generate N3 sample
  z = runif(n)
  x = rnorm(n)
  x[z<0.4] = rnorm(sum(z<0.4),d,1)
  x[z>0.8] = rnorm(sum(z>0.8),0,9)
  # Same CV folds across methods
  seed = sample.int(1e8,1)
  out = lapply(1:nrow(settings), function(j){
    set.seed(seed)
    ans = bmodetest(
      x,
      nknots = settings$nk[j],
      K = settings$K[j],
      eps = 0,
      cv = TRUE,
      B=1,
      parallel = FALSE
    )
    # Interpolate onto common evaluation grid
    fhat = approx(
      x = ans$xp,
      y = ans$fhat1,
      xout = xp,
      yleft = 0,
      yright = 0
    )$y
    list(
      r = r,
      method = settings$method[j],
      nk = settings$nk[j],
      K = settings$K[j],
      lam0 = ans$lam0,
      nkn = length(ans$kn),
      maxgap = max(diff(ans$kn)),
      ISE = sum((fhat-ftrue)^2)*dx,
      IAE = sum(abs(fhat-ftrue))*dx,
      fhat = fhat
    )
  })
  out
}
stopCluster(cl)
registerDoSEQ()
end_time = Sys.time()
print(difftime(end_time, start_time, units = "mins"))


res16 = do.call(rbind,lapply(sim16,function(rep){
  do.call(rbind,lapply(rep,function(a){
    data.frame(
      r = a$r,
      method = a$method,
      nk = a$nk,
      K = a$K,
      lam0 = a$lam0,
      nkn = a$nkn,
      maxgap = a$maxgap,
      ISE = a$ISE,
      IAE = a$IAE
    )
  }))
}))

res16 %>%
  group_by(method,nk,K) %>%
  summarise(
    nsim = n(),
    mean_nkn = mean(nkn),
    mean_maxgap = mean(maxgap),
    median_lam0 = median(lam0),
    MISE = mean(ISE),
    MIAE = mean(IAE),
    .groups = "drop"
  )

fmat = lapply(1:nrow(settings),function(j){
  
  do.call(rbind,lapply(sim16,function(rep){
    rep[[j]]$fhat
  }))
})

names(fmat) = settings$method
bias_var = do.call(rbind,lapply(names(fmat),function(m){
  
  fm = fmat[[m]]
  
  mean_f = colMeans(fm)
  bias = mean_f-ftrue
  
  # Empirical variance with denominator nloop
  variance = colMeans(
    sweep(fm,2,mean_f,"-")^2
  )
  
  data.frame(
    method = m,
    ISB = sum(bias^2)*dx,
    IV = sum(variance)*dx,
    MISE = sum(bias^2+variance)*dx
  )
}))

bias_var
plot16 = do.call(rbind,lapply(names(fmat),function(m){
  
  data.frame(
    x = xp,
    method = m,
    mean_f = colMeans(fmat[[m]]),
    bias = colMeans(fmat[[m]])-ftrue
  )
}))

true_df = data.frame(
  x = xp,
  ftrue = ftrue
)

ggplot(plot16,aes(x,mean_f,color=method)) +
  geom_line(linewidth=0.8) +
  geom_line(
    data=true_df,
    aes(x=x,y=ftrue),
    inherit.aes=FALSE,
    color="black",
    linewidth=1
  ) +
  coord_cartesian(xlim=c(-5,7)) +
  labs(x="x",y="Density") +
  theme_bw()
ggplot(plot16,aes(x,bias,color=method)) +
  geom_line(linewidth=0.8) +
  geom_hline(yintercept=0,linetype=2) +
  coord_cartesian(xlim=c(-5,7)) +
  labs(x="x",y="Pointwise bias") +
  theme_bw()
ggplot(plot16,aes(x,bias,color=method)) +
  geom_line(linewidth=0.8) +
  geom_hline(yintercept=0,linetype=2) +
  coord_cartesian(xlim=c(-30,30)) +
  labs(x="x",y="Pointwise bias") +
  theme_bw()
ggplot(res16,aes(factor(method),log10(lam0))) +
  geom_boxplot() +
  labs(x="Method",y=expression(log[10](lambda[0]))) +
  theme_bw()



library(foreach)
library(doParallel)
library(doRNG)
library(splines2)
library(quadprog)

# ------------------------------------------------------------
# Study 16: penalty scaling diagnostic for the N3 null
# ------------------------------------------------------------

n <- 800L
nsim <- 500L
d <- 2
seed <- 16001L

settings <- data.frame(
  method = c("A", "B", "C", "D"),
  nk = round(c(6, 12, 18, 6) * n^(1/7)),
  K = c(8L, 8L, 8L, 20L)
)

# The same integration grid is used for all samples and settings.
# All density errors are evaluated on the original data scale.
xp <- seq(-45, 45, length.out = 9001L)
dx <- xp[2L] - xp[1L]
integration_weights <- rep(dx, length(xp))
integration_weights[c(1L, length(xp))] <- dx / 2

ftrue <- 0.4 * dnorm(xp, mean = 0, sd = 1) +
  0.4 * dnorm(xp, mean = d, sd = 1) +
  0.2 * dnorm(xp, mean = 0, sd = 9)

stopifnot(
  exists("bmodetest", mode = "function"),
  "penalty_scale" %in% names(formals(bmodetest))
)

run_one_rep <- function(r) {
  # N3 = 0.4 N(0,1) + 0.4 N(d,1) + 0.2 N(0,81)
  u <- runif(n)
  component_mean <- ifelse(u >= 0.4 & u < 0.8, d, 0)
  component_sd <- ifelse(u >= 0.8, 9, 1)
  x <- rnorm(n, mean = component_mean, sd = component_sd)
  
  # bmodetest() randomly assigns folds internally. Resetting to
  # this seed before each fit gives A through D the same folds
  # in the supplied version of the function.
  fold_seed <- sample.int(.Machine$integer.max, 1L)
  
  rows <- lapply(seq_len(nrow(settings)), function(j) {
    set.seed(fold_seed)
    
    ans <- bmodetest(
      x = x,
      nknots = settings$nk[j],
      K = settings$K[j],
      eps = 0,
      cv = TRUE,
      C = 1,
      B = 1L,
      parallel = FALSE,
      penalty_scale = "max"
    )
    
    # In this version, C = 1 gives lam1 = lam0, so fhat1 is
    # the unimodal fit at the CV selected bootstrap lambda.
    info <- ans$penalty_info
    required <- c("divisor_max", "divisor_trace_H")
    
    if (!all(required %in% names(info))) {
      stop("bmodetest() must return ans$penalty_info with both divisors.")
    }
    
    lam0 <- as.numeric(ans$lam0)
    a_max <- unname(info["divisor_max"])
    a_trace <- unname(info["divisor_trace_H"])
    
    stopifnot(
      length(lam0) == 1L, is.finite(lam0), lam0 > 0,
      is.finite(a_max), a_max > 0,
      is.finite(a_trace), a_trace > 0
    )
    
    # ans$xp and ans$fhat1 are both on the original data scale.
    # The fitted density is zero outside its estimated support.
    fhat <- approx(
      x = as.numeric(ans$xp),
      y = as.numeric(ans$fhat1),
      xout = xp,
      yleft = 0,
      yright = 0
    )$y
    
    err <- fhat - ftrue
    
    data.frame(
      rep = r,
      method = settings$method[j],
      nk = settings$nk[j],
      K = settings$K[j],
      nkn = length(ans$kn),
      maxgap = max(diff(ans$kn)),
      lam0_max = lam0,
      divisor_max = a_max,
      divisor_trace_H = a_trace,
      lam0_trace_equiv = lam0 * a_trace / a_max,
      raw_multiplier = lam0 * n^(-1/7) / a_max,
      ISE = sum(integration_weights * err^2),
      IAE = sum(integration_weights * abs(err)),
      fold_seed = fold_seed
    )
  })
  
  do.call(rbind, rows)
}

# Check the actual function interface before launching 500 reps.
# Keep this replication as part of the final results.
t_start <- Sys.time()
set.seed(seed)
first_rep <- run_one_rep(1L)
print(first_rep[, c("method", "nk", "K", "lam0_max", "lam0_trace_equiv")])

available_cores <- parallel::detectCores()
if (is.na(available_cores)) available_cores <- 2L
ncores <- max(1L, min(available_cores - 1L, nsim - 1L))

# Explicitly export the fitting helpers present in your R session.
fit_functions <- intersect(
  c("bmodetest", "umfit", "bmfit", "modet"),
  ls(envir = .GlobalEnv)
)

cl <- parallel::makeCluster(ncores)
doParallel::registerDoParallel(cl)

remaining_reps <- tryCatch(
  {
    foreach(
      r = 2:nsim,
      .combine = rbind,
      .packages = c("splines2", "quadprog"),
      .export = unique(c(
        "run_one_rep", fit_functions, "settings", "n", "d",
        "xp", "ftrue", "integration_weights"
      )),
      .options.RNG = seed + 1L
    ) %dorng% {
      run_one_rep(r)
    }
  },
  finally = {
    parallel::stopCluster(cl)
    foreach::registerDoSEQ()
  }
)

res16_scale <- rbind(first_rep, remaining_reps)
row.names(res16_scale) <- NULL

summary16_scale <- do.call(rbind, lapply(
  split(res16_scale, res16_scale$method),
  function(z) {
    data.frame(
      method = z$method[1L],
      nk = z$nk[1L],
      K = z$K[1L],
      nsim = nrow(z),
      mean_nkn = mean(z$nkn),
      mean_maxgap = mean(z$maxgap),
      median_lam0_max = median(z$lam0_max),
      median_lam0_trace_equiv = median(z$lam0_trace_equiv),
      median_raw_multiplier = median(z$raw_multiplier),
      MISE = mean(z$ISE),
      MIAE = mean(z$IAE)
    )
  }
))
row.names(summary16_scale) <- NULL

elapsed <- Sys.time() - t_start

saveRDS(
  list(
    results = res16_scale,
    summary = summary16_scale,
    settings = settings,
    seed = seed,
    elapsed = elapsed
  ),
  file = "study16_N3_penalty_scaling.rds"
)

print(summary16_scale, digits = 4, row.names = FALSE)
print(elapsed)