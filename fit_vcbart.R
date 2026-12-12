### === fit_vcbart.R: VCBART ensemble for one condition, fold, and prediction mode ===
# Rscript fit_vcbart.R <tag> <fold> <mode>
# Needs stan_<tag>_f<fold>_m1.RData ... m6.RData in the working directory
# Settings: nd 1000, burn 1000, M_vec 200 (BART default of Chipman et al., 2010; the submitted version used 75), nest_v_option 3, sigquant 0.95, nu 5
# sigest is the residual SD of a linear model of y on the candidate predictions and predictors
# Saves result_<tag>_f<fold>_VCBART_<mode>.RData; extras holds the weight functions
{
  rm(list = ls())
  library(flexBART)
  source("s2_utils.R")
  arguments <- commandArgs(trailingOnly = TRUE)
  tag <- arguments[[1]]
  fold <- as.numeric(arguments[[2]])
  mode <- arguments[[3]]
  seed <- 233
  set.seed(seed)
}

### === Data and candidate predictions ===
dat <- new.env(); load(paste0("data_", tag, ".RData"), envir = dat)
fd <- prep_fold(as.list(dat), fold, seed); fd$mode <- mode
source("s2_candidates.R")

model_names <- paste0("M", 1:6)
train_df <- data.frame(y = fd$Y_train, preds_train, fd$X_train, school_id = fd$school_train)
test_df <- data.frame(y = fd$Y_test, preds_test, fd$X_test, school_id = fd$school_test)
colnames(train_df)[2:7] <- colnames(test_df)[2:7] <- model_names

### === Formula: adaptive intercept plus one varying coefficient per candidate ===
bart_context <- paste("bart(", paste(c(paste0("x", 1:9), "school_id"), collapse = " + "), ")")
formula_vcbart <- as.formula(paste("y ~", bart_context, "+",
                                   paste(paste(model_names, "*", bart_context), collapse = " + ")))

### === Fit ===
t0 <- Sys.time()
lm_init <- lm(y ~ ., data = train_df[, c("y", model_names, paste0("x", 1:9))])
custom_sigest <- summary(lm_init)$sigma
fit <- flexBART(formula = formula_vcbart, train_data = train_df, test_data = test_df,
                nd = 1000, burn = 1000, M_vec = 200,
                nest_v = TRUE, nest_v_option = 3, nest_c = TRUE,
                initialize_sigma = TRUE, sigest = custom_sigest,
                sigquant = 0.95, nu = 5, verbose = FALSE)
fit_time <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

### === Posterior predictive draws ===
nd <- nrow(fit$yhat.train)
sigma_post <- tail(as.numeric(fit$sigma), nd)
draws_train_vc <- fit$yhat.train + sigma_post * matrix(rnorm(nd * length(fd$Y_train)), nd)
draws_test_vc <- fit$yhat.test + sigma_post * matrix(rnorm(nd * length(fd$Y_test)), nd)

### === Weight functions ===
summarize_beta <- function(b) {
  if (length(dim(b)) == 3) list(mean = apply(b, c(2, 3), mean),
                                lo = apply(b, c(2, 3), quantile, 0.025),
                                hi = apply(b, c(2, 3), quantile, 0.975)) else b
}
beta_names <- grep("beta", names(fit), value = TRUE)
weights <- lapply(setNames(beta_names, beta_names), function(nm) summarize_beta(fit[[nm]]))

### === Save ===
res <- method_result("VCBART", fd, fit$yhat.train.mean, fit$yhat.test.mean, draws_train_vc, draws_test_vc, fit_time,
                     extras = list(weights = weights, fit_names = names(fit), sigest = custom_sigest,
                                   sigma_post_mean = mean(sigma_post), candidate_time = candidate_time,
                                   test_X = fd$df_test[, c("childid", "schoolid_map", paste0("x", 1:9))]))
metrics <- res$metrics; student_test <- res$student_test; extras <- res$extras
save(metrics, student_test, extras, file = result_file(tag, fold, "VCBART", mode))
