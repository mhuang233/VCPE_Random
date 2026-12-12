### === fit_bsbhs.R: Bayesian stacking and hierarchical stacking, from the original bhs.R ===
# Rscript fit_bsbhs.R <tag> <fold> <mode>
# Needs stan_<tag>_f<fold>_m1.RData ... m6.RData and bhs_shrink.stan in the working directory
# Saves result_<tag>_f<fold>_BS_<mode>.RData and result_<tag>_f<fold>_BHS_<mode>.RData
{
  rm(list = ls())
  library(loo)
  library(rstan)
  options(mc.cores = 4)
  rstan_options(auto_write = TRUE)
  source("s2_utils.R")
  arguments <- commandArgs(trailingOnly = TRUE)
  tag <- arguments[[1]]
  fold <- as.numeric(arguments[[2]])
  mode <- arguments[[3]]
  seed <- 233
  set.seed(seed)
}

### === Data and candidate fits ===
dat <- new.env(); load(paste0("data_", tag, ".RData"), envir = dat)
fd <- prep_fold(as.list(dat), fold, seed); fd$mode <- mode
source("s2_candidates.R")
N_train <- length(fd$Y_train); N_test <- length(fd$Y_test)

### === BS: stacking weights from loo ===
t0 <- Sys.time()
stacking_weights <- as.vector(loo_model_weights(loo_objects, method = "stacking"))
res <- method_result("BS", fd,
                     as.vector(preds_train %*% stacking_weights), as.vector(preds_test %*% stacking_weights),
                     mix_draws(stacking_weights, draws_train), mix_draws(stacking_weights, draws_test),
                     as.numeric(difftime(Sys.time(), t0, units = "secs")),
                     extras = list(stacking_weights = stacking_weights, candidate_time = candidate_time))
metrics <- res$metrics; student_test <- res$student_test; extras <- res$extras
save(metrics, student_test, extras, file = result_file(tag, fold, "BS", mode))

### === BHS: hierarchical shrinkage priors, inits and stepsize as in bhs.R ===
t0 <- Sys.time()
X_train_sc <- scale(as.matrix(fd$X_train))
X_test_sc <- scale(as.matrix(fd$X_test), center = attr(X_train_sc, "scaled:center"), scale = attr(X_train_sc, "scaled:scale"))
P <- ncol(X_train_sc)
init_bhs <- function(chain_id) list(
  beta_raw = matrix(rnorm((K - 1) * P, 0, 0.1), nrow = K - 1, ncol = P),
  tau_global = abs(rnorm(1, 0.02, 0.005)), tau_model = abs(rnorm(K - 1, 0.05, 0.01)), tau_pred = abs(rnorm(P, 0.05, 0.01)))
bhs_fit <- sampling(stan_model("bhs_shrink.stan"),
                    data = list(N_train = N_train, N_test = N_test, K = K, P = P,
                                X_train = X_train_sc, X_test = X_test_sc, lpd_point = lpd_train),
                    iter = 2000, chains = 4, warmup = 1000,
                    control = list(adapt_delta = 0.99, max_treedepth = 15, stepsize = 0.001),
                    init = init_bhs, seed = seed, refresh = 0)
w_test_draws <- rstan::extract(bhs_fit, pars = "weights_test")$weights_test
w_train_draws <- rstan::extract(bhs_fit, pars = "weights_train")$weights_train
w_train <- apply(w_train_draws, c(2, 3), mean)
w_test <- apply(w_test_draws, c(2, 3), mean)
bhs_pred_train <- rowSums(preds_train * w_train)
bhs_pred_test <- rowSums(preds_test * w_test)

# Predictive draws: mixture over candidates with the posterior mean student-specific weights
bhs_draws_train <- mix_draws_varying(w_train, draws_train)
bhs_draws_test <- mix_draws_varying(w_test, draws_test)
bhs_time <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

summ <- summary(bhs_fit, pars = c("tau_global", "tau_model", "tau_pred"))$summary
res <- method_result("BHS", fd, bhs_pred_train, bhs_pred_test, bhs_draws_train, bhs_draws_test, bhs_time,
                     extras = list(w_test_mean = w_test, w_train_mean = w_train, candidate_time = candidate_time,
                                   diagnostics = list(max_rhat = max(summ[, "Rhat"]), min_neff = min(summ[, "n_eff"]),
                                                      divergent = sum(get_divergent_iterations(bhs_fit)))))
metrics <- res$metrics; student_test <- res$student_test; extras <- res$extras
save(metrics, student_test, extras, file = result_file(tag, fold, "BHS", mode))
