### === gen_data.R: dgp for six simulation conditions plus the empirical fold split ===
# Rscript gen_data.R <base_seed>
# Writes data_<tag>.RData, one per condition, each holding
#   df           childid, schoolid_map, y, x1-x9 (sim adds y_fix, y_ran, err, y_mean_true, u0j-u9j)
#   train_index  list of 10 training row sets
#   test_index   list of 10 test row sets
#   tag, threshold, snr_summary
{
  rm(list = ls())
  library(MASS)
  library(tidyverse)
  arguments <- commandArgs(trailingOnly = TRUE)
  base_seed <- as.numeric(arguments[[1]])
  sigma_set <- if (length(arguments) >= 2) as.numeric(strsplit(arguments[[2]], ",")[[1]]) else c(0.1, 10, 50, 100)
  write_emp <- length(arguments) < 2
  load("inputs.RData")
}

### === Design ===
design <- expand.grid(icc = c(0.10, 0.20, 0.30), sigma = sigma_set)
design$tag <- sprintf("icc%s_sigma%s", design$icc, design$sigma)
threshold <- 420.07   # PISA 2018 mathematics proficiency Level 2 lower bound

### === Predictors ===
dt <- dt %>%
  mutate(x1 = escs, x2 = school_escs, x3 = school_bullying, x4 = school_immig,
         x5 = teachint, x6 = adaptivity, x7 = beingbullied, x8 = staffshort, x9 = immig_num,
         schoolid_map = match(schoolid, unique(schoolid)))
nj <- length(unique(dt$schoolid))

### === Fixed effects and random-effect covariance structure ===
gammas <- c(479.79, 24.96, 19.30, 4.69, 6.36, 9.25, 2.58, -1.29, 0.65, -2.10)
D_mat <- diag(c(1, sqrt(0.12), sqrt(0.45), sqrt(0.30), sqrt(0.20), sqrt(0.90)))
rho <- matrix(c(
   1.00, -0.15, -0.10,  0.05, -0.12, -0.08,
  -0.15,  1.00,  0.18, -0.20, -0.08,  0.10,
  -0.10,  0.18,  1.00, -0.15, -0.10,  0.05,
   0.05, -0.20, -0.15,  1.00,  0.40, -0.10,
  -0.12, -0.08, -0.10,  0.40,  1.00, -0.05,
  -0.08,  0.10,  0.05, -0.10, -0.05,  1.00), nrow = 6, byrow = TRUE)

### === Within-school 80/20 split, 10 folds ===
make_folds <- function(df, seed) {
  train_index <- list(); test_index <- list()
  for (fold in 1:10) {
    set.seed(seed + fold)
    tr <- c(); te <- c()
    for (school in 1:nj) {
      s <- sample(df$childid[df$schoolid_map == school])
      n <- length(s)
      if (n == 0) next
      if (n == 1) { tr <- c(tr, s); next }
      n_tr <- if (n == 2) 1 else min(max(1, round(n * 0.8)), n - 1)
      tr <- c(tr, s[1:n_tr]); te <- c(te, s[(n_tr + 1):n])
    }
    train_index[[fold]] <- which(df$childid %in% tr)
    test_index[[fold]] <- which(df$childid %in% te)
  }
  list(train_index = train_index, test_index = test_index)
}

### === Simulation conditions ===
for (i in seq_len(nrow(design))) {
  icc <- design$icc[i]; sigma <- design$sigma[i]; tag <- design$tag[i]
  set.seed(base_seed)
  tau00 <- (icc * sigma^2) / (1 - icc)
  T_mat <- tau00 * D_mat %*% rho %*% D_mat
  ujs <- mvrnorm(n = nj, mu = rep(0, 6), Sigma = T_mat)
  colnames(ujs) <- c("u0j", "u1j", "u5j", "u6j", "u7j", "u9j")

  df <- dt %>%
    left_join(data.frame(schoolid_map = 1:nj, ujs), by = "schoolid_map") %>%
    mutate(
      y_fix = gammas[1] + gammas[2] * x1 + gammas[3] * x2 + gammas[4] * x3 + gammas[5] * x4 +
        gammas[6] * x5 + gammas[7] * x6 + gammas[8] * x7 + gammas[9] * x8 + gammas[10] * x9,
      y_ran = u0j + u1j * x1 + u5j * x5 + u6j * x6 + u7j * x7 + u9j * x9,
      err = rnorm(n(), 0, sigma),
      y_mean_true = y_fix + y_ran,
      y = y_mean_true + err) %>%
    select(childid, schoolid_map, y, x1:x9, y_fix, y_ran, err, y_mean_true, u0j:u9j) %>%
    as.data.frame()

  snr_summary <- data.frame(
    tag = tag, icc = icc, sigma = sigma, tau00 = tau00,
    var_fixed = var(df$y_fix), var_random = var(df$y_ran), var_error = var(df$err), sd_y = sd(df$y),
    ratio_random_to_error = var(df$y_ran) / var(df$err),
    prop_var_error = var(df$err) / var(df$y))

  folds <- make_folds(df, base_seed)
  train_index <- folds$train_index; test_index <- folds$test_index
  save(df, train_index, test_index, tag, threshold, snr_summary, file = paste0("data_", tag, ".RData"))
}

### === Empirical data ===
if (!write_emp) quit(save = "no")
tag <- "emp"
df <- dt %>% mutate(y = pv1math) %>% select(childid, schoolid_map, y, x1:x9) %>% as.data.frame()
folds <- make_folds(df, base_seed)
train_index <- folds$train_index; test_index <- folds$test_index
snr_summary <- NULL
save(df, train_index, test_index, tag, threshold, snr_summary, file = "data_emp.RData")
