### === fit_stan.R: one Stan model (M1-M7) for one condition and fold, from the original fit1.R to fit7.R ===
# Rscript fit_stan.R <tag> <fold> <m>
# Seed 233 throughout, as in the original scripts
# Saves stan_<tag>_f<fold>_m<m>.RData with
#   pred_train, draws_train                     posterior mean and draws (thinned to 1,000) of training predictions
#   pred_test_new, draws_test_new               test predictions with school effects drawn from N(0, T)
#   pred_test_obs, draws_test_obs               test predictions with the posterior effects of the student's own school
#   loo_obj, elpd_loo                           from all 4,000 draws (M1-M6)
#   fit_time, diagnostics
# For M7 it also saves result_<tag>_f<fold>_M7_new.RData and result_<tag>_f<fold>_M7_obs.RData
{
  rm(list = ls())
  library(rstan)
  library(loo)
  options(mc.cores = 4)
  rstan_options(auto_write = TRUE)
  source("s2_utils.R")
  source("s2_stan_models.R")
  arguments <- commandArgs(trailingOnly = TRUE)
  tag <- arguments[[1]]
  fold <- as.numeric(arguments[[2]])
  m <- as.numeric(arguments[[3]])
  seed <- 233
  set.seed(seed)
}

### === Data ===
dat <- new.env(); load(paste0("data_", tag, ".RData"), envir = dat)
fd <- prep_fold(as.list(dat), fold, seed)
J_train <- fd$stan_data$J_train

### === Initial values, as in the original scripts ===
init_fun <- if (m == 1) {
  function(chain_id) list(gamma0 = rnorm(1, 0, 0.1), gammas = rnorm(9, 0, 0.1),
                          u0 = rnorm(J_train, 0, 0.1), tau = abs(rnorm(1, 0.3, 0.05)),
                          sigma = abs(rnorm(1, 1, 0.1)))
} else if (m <= 6) {
  function(chain_id) list(gamma0 = rnorm(1, 0, 0.1), gammas = rnorm(9, 0, 0.1),
                          u_raw = matrix(rnorm(2 * J_train, 0, 0.1), nrow = 2),
                          tau = abs(rnorm(2, 0.3, 0.05)), L_u = diag(2),
                          sigma = abs(rnorm(1, 1, 0.1)))
} else "random"
ctrl <- if (m <= 6) list(adapt_delta = 0.85, max_treedepth = 11) else list(adapt_delta = 0.90, max_treedepth = 12)

### === Fit ===
t0 <- Sys.time()
mod <- stan_model(model_code = stan_models[[paste0("m", m)]])
fit <- sampling(mod, data = fd$stan_data, iter = 3000, chains = 4, warmup = 2000,
                control = ctrl, init = init_fun, seed = seed, refresh = 0)
fit_time <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

post <- rstan::extract(fit)
summ <- summary(fit, pars = c("gamma0", "gammas", "sigma"))$summary
diagnostics <- list(max_rhat = max(summ[, "Rhat"]), min_neff = min(summ[, "n_eff"]),
                    divergent = sum(get_divergent_iterations(fit)))

### === Posterior summaries ===
pred_train <- colMeans(post$y_pred_train)
draws_train <- thin_draws(post$y_pred_train)
pred_test_new <- colMeans(post$y_pred_test);     draws_test_new <- thin_draws(post$y_pred_test)
pred_test_obs <- colMeans(post$y_pred_test_obs); draws_test_obs <- thin_draws(post$y_pred_test_obs)

if (m <= 6) {
  loo_obj <- loo(post$log_lik_train, cores = 4)
  elpd_loo <- loo_obj$estimates["elpd_loo", "Estimate"]
} else { loo_obj <- NULL; elpd_loo <- NA }

save(pred_train, draws_train, pred_test_new, draws_test_new, pred_test_obs, draws_test_obs,
     loo_obj, elpd_loo, fit_time, diagnostics, tag, fold, m, seed, file = stan_file(tag, fold, m))

### === M7 result files, one per mode ===
if (m == 7) {
  for (mode in c("new", "obs")) {
    fd$mode <- mode
    pt <- get(paste0("pred_test_", mode)); dt_ <- get(paste0("draws_test_", mode))
    res <- method_result("M7", fd, pred_train, pt, draws_train, dt_, fit_time, extras = list(diagnostics = diagnostics))
    metrics <- res$metrics; student_test <- res$student_test; extras <- res$extras
    save(metrics, student_test, extras, file = result_file(tag, fold, "M7", mode))
  }
}
