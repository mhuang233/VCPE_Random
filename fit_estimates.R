### === fit_estimates.R: M0 (null) and M1-M7 on the full PISA sample, for the parameter-estimate table ===
# Rscript fit_estimates.R
# Needs data_emp.RData and s2_stan_models.R in the working directory
# Fits every model once to all 3,647 students (no held-out fold), with the same Stan code,
# priors, iterations, and seed as fit_stan.R, and reports estimates on the PISA score scale
# with predictors standardized (one unit = one SD of the predictor in the full sample)
# Writes estimates_emp.csv, icc_emp.csv, tab_estimates_rows.tex and tab_estimates_note.tex (rows and note of the manuscript table)
{
  rm(list = ls())
  library(rstan)
  options(mc.cores = 4)
  rstan_options(auto_write = TRUE)
  source("s2_utils.R")
  source("s2_stan_models.R")
  seed <- 233
  set.seed(seed)
}

### === Null model for the unconditional ICC ===
stan_models$m0 <- "
data {
  int<lower=1> N_train;
  int<lower=1> J_train;
  vector[N_train] std_y_train;
  int<lower=1, upper=J_train> school_train[N_train];
}
parameters {
  real gamma0;
  vector[J_train] u0;
  real<lower=0> tau;
  real<lower=0> sigma;
}
model {
  gamma0 ~ normal(0, 1);
  tau ~ exponential(3);
  sigma ~ exponential(2);
  u0 ~ normal(0, tau);
  std_y_train ~ normal(gamma0 + u0[school_train], sigma);
}
"

### === Data: the full sample is the training set; a token test set keeps the Stan data block valid ===
dat <- new.env(); load("data_emp.RData", envir = dat)
dat <- as.list(dat)
dat$train_index <- list(seq_len(nrow(dat$df)))
dat$test_index <- list(1:10)
fd <- prep_fold(dat, 1, seed)
sd_y <- fd$stan_data$sd_y; avg_y <- fd$stan_data$avg_y
J <- fd$stan_data$J_train
slope_col <- c(NA, 1, 5, 6, 7, 9)              # predictor carrying the random slope in M2-M6
slope_name <- c("ESCS", "TEACHINT", "ADAPTIVITY", "BEINGBULLIED", "IMMIG")
pred_names <- c("ESCS", "SCHOOLESCS", "SCHOOLBULLYING", "SCHOOLIMMIG", "TEACHINT",
                "ADAPTIVITY", "BEINGBULLIED", "STAFFSHORT", "IMMIG")

### === Initial values and control, as in fit_stan.R ===
init_for <- function(m) {
  if (m == 0) return(function(chain_id) list(gamma0 = rnorm(1, 0, 0.1), u0 = rnorm(J, 0, 0.1),
                                            tau = abs(rnorm(1, 0.3, 0.05)), sigma = abs(rnorm(1, 1, 0.1))))
  if (m == 1) return(function(chain_id) list(gamma0 = rnorm(1, 0, 0.1), gammas = rnorm(9, 0, 0.1),
                                            u0 = rnorm(J, 0, 0.1), tau = abs(rnorm(1, 0.3, 0.05)),
                                            sigma = abs(rnorm(1, 1, 0.1))))
  if (m <= 6) return(function(chain_id) list(gamma0 = rnorm(1, 0, 0.1), gammas = rnorm(9, 0, 0.1),
                                            u_raw = matrix(rnorm(2 * J, 0, 0.1), nrow = 2),
                                            tau = abs(rnorm(2, 0.3, 0.05)), L_u = diag(2),
                                            sigma = abs(rnorm(1, 1, 0.1))))
  "random"
}
ctrl_for <- function(m) if (m <= 6) list(adapt_delta = 0.85, max_treedepth = 11) else list(adapt_delta = 0.90, max_treedepth = 12)

### === Fit M0-M7 and back-transform to the score scale ===
rows <- list(); icc <- list(); m7_note <- ""
for (m in 0:7) {
  cat("Fitting M", m, "\n")
  mod <- stan_model(model_code = stan_models[[paste0("m", m)]])
  fit <- sampling(mod, data = fd$stan_data, iter = 3000, chains = 4, warmup = 2000,
                  control = ctrl_for(m), init = init_for(m), seed = seed, refresh = 0)
  post <- rstan::extract(fit)
  summ <- summary(fit, pars = c("gamma0", "sigma", "tau"))$summary
  diag_m <- c(max_rhat = max(summ[, "Rhat"]), min_neff = min(summ[, "n_eff"]),
              divergent = sum(get_divergent_iterations(fit)))
  print(round(diag_m, 3))

  tau_post <- if (m <= 1) matrix(post$tau, ncol = 1) else post$tau
  omega0 <- sd_y * mean(tau_post[, 1])                     # SD of the school random intercept, score points
  sigma_m <- sd_y * mean(post$sigma)                         # residual SD, score points

  if (m == 0) {
    v_between <- (sd_y * tau_post[, 1])^2; v_within <- (sd_y * post$sigma)^2
    icc$unconditional <- mean(v_between / (v_between + v_within))
    icc$omega0_null <- omega0; icc$sigma_null <- sigma_m
    next
  }
  if (m == 1) {
    v_between <- (sd_y * tau_post[, 1])^2; v_within <- (sd_y * post$sigma)^2
    icc$conditional_m1 <- mean(v_between / (v_between + v_within))
  }

  gam <- c(avg_y + sd_y * mean(post$gamma0), sd_y * colMeans(post$gammas))
  omega_p <- NA; rho <- NA
  if (m >= 2 && m <= 6) {
    omega_p <- sd_y * mean(tau_post[, 2])
    L <- post$L_u                                            # draws x 2 x 2 Cholesky factors
    rho <- mean(sapply(seq_len(dim(L)[1]), function(d) { C <- L[d, , ] %*% t(L[d, , ]); C[1, 2] }))
  }
  if (m == 7) {
    omega_vec <- sd_y * colMeans(tau_post)[2:6]
    L <- post$L_u
    rho_vec <- sapply(2:6, function(k) mean(sapply(seq_len(dim(L)[1]), function(d) { C <- L[d, , ] %*% t(L[d, , ]); C[1, k] })))
    m7_note <- paste0("For M7 the random slope SDs are ",
                      paste(sprintf("%s %.2f", slope_name, omega_vec), collapse = ", "),
                      ", and the intercept--slope correlations are ",
                      paste(sprintf("%s $%.2f$", slope_name, rho_vec), collapse = ", "), ".")
    write.csv(data.frame(slope = slope_name, omega = omega_vec, rho = rho_vec), "estimates_emp_m7_slopes.csv", row.names = FALSE)
  }
  rows[[m]] <- data.frame(model = paste0("M", m), t(setNames(gam, c("gamma0", paste0("gamma", 1:9)))),
                          omega0 = omega0, omega_p = omega_p, rho_0p = rho, sigma = sigma_m,
                          max_rhat = diag_m["max_rhat"], min_neff = diag_m["min_neff"], divergent = diag_m["divergent"])
  rm(fit, post, mod); gc()                                    # free the draws before the next model
}
est <- do.call(rbind, rows)
write.csv(est, "estimates_emp.csv", row.names = FALSE)
write.csv(as.data.frame(icc), "icc_emp.csv", row.names = FALSE)
print(est); print(icc)

### === Table body for the manuscript ===
fmt <- function(x, d = 2) ifelse(is.na(x), "--", ifelse(x < 0, sprintf("$-$%.*f", d, abs(x)), sprintf("%.*f", d, x)))
body <- apply(est, 1, function(r) {
  r <- as.list(r); vals <- as.numeric(r[c("gamma0", paste0("gamma", 1:9), "omega0", "omega_p", "rho_0p", "sigma")])
  cells <- fmt(vals)
  if (r$model == "M7") cells[12:13] <- "see note"
  paste(c(r$model, cells), collapse = " & ")
})
note <- paste0("\\footnotesize{\\textit{Note.} Posterior means from fits to all 3,647 students. ",
               "Predictors are standardized, so each $\\gamma_p$ is the change in score per SD of predictor $p$. ",
               "$\\omega_0$ is the SD of the school random intercept $u_{0j}$, $\\omega_p$ is the SD of the random slope on the predictor added in that model, ",
               "$\\rho_{0p}$ is the correlation between random intercept and slope, and $\\sigma$ is the residual SD. ",
               "All nine fixed-effect predictors appear in every model. ", m7_note,
               sprintf(" The unconditional ICC from an intercept-only model is %.2f and the residual ICC from M1 is %.2f.}",
                       icc$unconditional, icc$conditional_m1))
writeLines(paste0(body, " \\\\"), "tab_estimates_rows.tex")   # rows of the manuscript table
writeLines(note, "tab_estimates_note.tex")                       # note of the manuscript table
