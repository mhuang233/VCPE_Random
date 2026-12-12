### === fit_solobart.R: soloBART for one condition and fold, from the original solobart.R ===
# Rscript fit_solobart.R <tag> <fold>
# Does not use the candidates, so it is written once with mode "both"
# Saves result_<tag>_f<fold>_soloBART_both.RData
{
  rm(list = ls())
  library(BART)
  source("s2_utils.R")
  arguments <- commandArgs(trailingOnly = TRUE)
  tag <- arguments[[1]]
  fold <- as.numeric(arguments[[2]])
  seed <- 233
  set.seed(seed)
}

### === Data ===
dat <- new.env(); load(paste0("data_", tag, ".RData"), envir = dat)
fd <- prep_fold(as.list(dat), fold, seed)
xv <- paste0("x", 1:9)

### === Fit: raw predictors plus school factor, ntree 200 as in solobart.R ===
t0 <- Sys.time()
fit <- wbart(x.train = data.frame(fd$df_train[, xv], school = fd$school_train), y.train = fd$Y_train,
             x.test = data.frame(fd$df_test[, xv], school = fd$school_test),
             sparse = TRUE, ntree = 200, ndpost = 1000, nskip = 1000, keepevery = 1, printevery = 500)
fit_time <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

### === Posterior predictive draws ===
nd <- nrow(fit$yhat.train)
sigma_post <- tail(as.numeric(fit$sigma), nd)
draws_train <- fit$yhat.train + sigma_post * matrix(rnorm(nd * length(fd$Y_train)), nd)
draws_test <- fit$yhat.test + sigma_post * matrix(rnorm(nd * length(fd$Y_test)), nd)

### === Save ===
res <- method_result("soloBART", fd, fit$yhat.train.mean, fit$yhat.test.mean, draws_train, draws_test, fit_time,
                     extras = list(varcount_mean = colMeans(fit$varcount)))
metrics <- res$metrics; student_test <- res$student_test; extras <- res$extras
save(metrics, student_test, extras, file = result_file(tag, fold, "soloBART", "both"))
