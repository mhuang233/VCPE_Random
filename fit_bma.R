### === fit_bma.R: BMA, selected single model, and fixed-effects comparator ===
# Rscript fit_bma.R <tag> <fold> <mode>
# Needs stan_<tag>_f<fold>_m1.RData ... m6.RData in the working directory
# Saves result_<tag>_f<fold>_BMA_<mode>.RData, _Selected_<mode>.RData, and _FE_both.RData (FE does not use the candidates)
{
  rm(list = ls())
  library(loo)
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

### === BMA: pseudo-BMA weights from ELPD-LOO ===
t0 <- Sys.time()
bma_weights <- exp(elpd - max(elpd)); bma_weights <- bma_weights / sum(bma_weights)
res <- method_result("BMA", fd,
                     as.vector(preds_train %*% bma_weights), as.vector(preds_test %*% bma_weights),
                     mix_draws(bma_weights, draws_train), mix_draws(bma_weights, draws_test),
                     as.numeric(difftime(Sys.time(), t0, units = "secs")),
                     extras = list(bma_weights = bma_weights, elpd_loo = elpd, candidate_time = candidate_time))
metrics <- res$metrics; student_test <- res$student_test; extras <- res$extras
save(metrics, student_test, extras, file = result_file(tag, fold, "BMA", mode))

### === Selected: single candidate with the highest ELPD-LOO ===
t0 <- Sys.time()
best_m <- which.max(elpd)
res <- method_result("Selected", fd, preds_train[, best_m], preds_test[, best_m],
                     draws_train[[best_m]], draws_test[[best_m]],
                     as.numeric(difftime(Sys.time(), t0, units = "secs")),
                     extras = list(best_m = best_m, elpd_loo = elpd, candidate_time = candidate_time))
metrics <- res$metrics; student_test <- res$student_test; extras <- res$extras
save(metrics, student_test, extras, file = result_file(tag, fold, "Selected", mode))

### === FE: fixed-effects regression with school dummies; identical in both modes, written once ===
if (mode == "obs") {
  fd$mode <- "both"
  t0 <- Sys.time()
  fe_train <- data.frame(y = fd$Y_train, fd$X_train, school = fd$school_train)
  fe_test <- data.frame(fd$X_test, school = fd$school_test)
  fit_fe <- lm(y ~ ., data = fe_train)
  pi_train <- predict(fit_fe, newdata = fe_train, interval = "prediction", se.fit = TRUE)
  pi_test <- predict(fit_fe, newdata = fe_test, interval = "prediction", se.fit = TRUE)
  fe_time <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  sd_pred_test <- sqrt(pi_test$se.fit^2 + pi_test$residual.scale^2)
  p_below <- if (!is.null(fd$threshold)) pnorm((fd$threshold - pi_test$fit[, "fit"]) / sd_pred_test) else NA
  metrics <- metrics_row("FE", fd, pi_train$fit[, "fit"], pi_test$fit[, "fit"],
                         pi_train$fit[, "lwr"], pi_train$fit[, "upr"], pi_test$fit[, "lwr"], pi_test$fit[, "upr"], fe_time)
  student_test <- student_table("FE", fd, pi_test$fit[, "fit"], pi_test$fit[, "lwr"], pi_test$fit[, "upr"], p_below = p_below)
  extras <- list(sigma_hat = pi_test$residual.scale, n_coef = length(coef(fit_fe)))
  save(metrics, student_test, extras, file = result_file(tag, fold, "FE", "both"))
}
