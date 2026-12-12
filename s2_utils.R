### === s2_utils.R: shared helpers for all BJMSP revision jobs ===
# Sourced by fit_stan.R, fit_bma.R, fit_vcbart.R, fit_solobart.R
# Modes: new = test school effects drawn from N(0, T); obs = posterior effects of the student's own school; both = method does not depend on candidates
# Every job saves one result file with the same three objects:
#   metrics       one row per method: RMSE, SMSE, coverage, run time
#   student_test  one row per test student per method: prediction, 95% interval, P(y < threshold)
#   extras        method-specific objects

### === Fold preparation ===
# Standardizes X with training means and SDs; standardizes y inside stan_data only
prep_fold <- function(dat, fold, seed) {
  df_train <- dat$df[dat$train_index[[fold]], ]
  df_test <- dat$df[dat$test_index[[fold]], ]
  train_schools <- sort(unique(df_train$schoolid_map))
  test_schools <- sort(unique(df_test$schoolid_map))
  df_train$school_stan <- match(df_train$schoolid_map, train_schools)
  df_test$school_stan <- match(df_test$schoolid_map, test_schools)
  df_test$school_stan_train <- match(df_test$schoolid_map, train_schools)   # training index of each test student's school

  avg_y <- mean(df_train$y)
  sd_y <- sd(df_train$y)
  xv <- paste0("x", 1:9)
  X_train_raw <- as.matrix(df_train[, xv])
  X_test_raw <- as.matrix(df_test[, xv])
  X_means <- colMeans(X_train_raw)
  X_sds <- apply(X_train_raw, 2, sd)
  X_sds[X_sds < 1e-10] <- 1
  X_train <- scale(X_train_raw, center = X_means, scale = X_sds)
  X_test <- scale(X_test_raw, center = X_means, scale = X_sds)
  all_schools <- sort(unique(c(df_train$schoolid_map, df_test$schoolid_map)))

  list(
    df_train = df_train, df_test = df_test,
    Y_train = df_train$y, Y_test = df_test$y,
    X_train = as.data.frame(X_train), X_test = as.data.frame(X_test),
    school_train = factor(df_train$schoolid_map, levels = all_schools),
    school_test = factor(df_test$schoolid_map, levels = all_schools),
    stan_data = list(
      N_train = nrow(df_train), J_train = length(train_schools),
      std_y_train = (df_train$y - avg_y) / sd_y, avg_y = avg_y, sd_y = sd_y,
      X_train = X_train, school_train = df_train$school_stan,
      N_test = nrow(df_test), J_test = length(test_schools),
      X_test = X_test, school_test = df_test$school_stan, school_test_train = df_test$school_stan_train),
    threshold = dat$threshold, tag = dat$tag, fold = fold, seed = seed, mode = "both")
}

### === Draw helpers ===
# thin_draws keeps n_keep equally spaced rows so every method rests on the same number of draws
thin_draws <- function(draws, n_keep = 1000) {
  if (nrow(draws) <= n_keep) return(draws)
  draws[round(seq(1, nrow(draws), length.out = n_keep)), , drop = FALSE]
}
qlo <- function(draws) apply(draws, 2, quantile, probs = 0.025)
qhi <- function(draws) apply(draws, 2, quantile, probs = 0.975)
# Draws from a model average are a mixture: each posterior draw comes from one candidate chosen with probability w
# Averaging the candidates' draws instead shrinks the predictive variance to sum_k w_k^2 Var_k
mix_draws <- function(w, draw_list) {
  nd <- nrow(draw_list[[1]]); n <- ncol(draw_list[[1]])
  k <- sample(length(w), nd, replace = TRUE, prob = w)
  out <- matrix(NA_real_, nd, n)
  for (kk in unique(k)) out[k == kk, ] <- draw_list[[kk]][k == kk, , drop = FALSE]
  out
}
# Student-specific weights: w_mat is n x K, one row per column of the draw matrices
mix_draws_varying <- function(w_mat, draw_list) {
  nd <- nrow(draw_list[[1]]); n <- ncol(draw_list[[1]]); K <- length(draw_list)
  out <- matrix(NA_real_, nd, n)
  for (j in seq_len(n)) {
    k <- sample(K, nd, replace = TRUE, prob = w_mat[j, ])
    for (kk in unique(k)) out[k == kk, j] <- draw_list[[kk]][k == kk, j]
  }
  out
}

### === Metrics ===
# Same definitions as the submitted version: SMSE uses training variance for both sets
metrics_row <- function(method, fd, pred_train, pred_test, lo_train, hi_train, lo_test, hi_test, time_run) {
  Y_train <- fd$Y_train; Y_test <- fd$Y_test
  train_var <- var(Y_train)
  data.frame(
    tag = fd$tag, fold = fd$fold, mode = fd$mode, method = method,
    in_rmse = sqrt(mean((Y_train - pred_train)^2)),
    out_rmse = sqrt(mean((Y_test - pred_test)^2)),
    in_smse = mean((Y_train - pred_train)^2) / train_var,
    out_smse = mean((Y_test - pred_test)^2) / train_var,
    in_coverage = mean(Y_train >= lo_train & Y_train <= hi_train),
    out_coverage = mean(Y_test >= lo_test & Y_test <= hi_test),
    time_run = time_run, stringsAsFactors = FALSE)
}

### === Student-level test table ===
# draws_test: posterior predictive draws (rows) by test student (columns); NULL for FE
student_table <- function(method, fd, pred_test, lo_test, hi_test, draws_test = NULL, p_below = NULL) {
  thr <- fd$threshold
  if (is.null(p_below)) {
    p_below <- if (!is.null(thr) && !is.null(draws_test)) colMeans(draws_test < thr) else NA_real_
  }
  out <- data.frame(
    tag = fd$tag, fold = fd$fold, mode = fd$mode, method = method,
    childid = fd$df_test$childid, schoolid_map = fd$df_test$schoolid_map,
    y = fd$Y_test, pred = pred_test, lo = lo_test, hi = hi_test, p_below = p_below,
    fd$df_test[, paste0("x", 1:9)], stringsAsFactors = FALSE)
  if ("y_mean_true" %in% names(fd$df_test)) out$y_mean_true <- fd$df_test$y_mean_true
  out
}

### === Result from one method ===
method_result <- function(method, fd, pred_train, pred_test, draws_train, draws_test, time_run, extras = list()) {
  lo_tr <- qlo(draws_train); hi_tr <- qhi(draws_train)
  lo_te <- qlo(draws_test); hi_te <- qhi(draws_test)
  list(
    metrics = metrics_row(method, fd, pred_train, pred_test, lo_tr, hi_tr, lo_te, hi_te, time_run),
    student_test = student_table(method, fd, pred_test, lo_te, hi_te, draws_test),
    extras = extras)
}

### === File names ===
stan_file <- function(tag, fold, m) sprintf("stan_%s_f%d_m%d.RData", tag, fold, m)
result_file <- function(tag, fold, method, mode) sprintf("result_%s_f%d_%s_%s.RData", tag, fold, method, mode)
