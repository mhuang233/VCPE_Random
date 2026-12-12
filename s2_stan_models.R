### === s2_stan_models.R: Stan code for M1-M7, from the original fit1.R to fit7.R ===
# Each model predicts test students two ways
#   new: school effects drawn from N(0, T), as in the original code
#   obs: posterior school effects of the student's own school

stan_models <- list()

stan_models$m1 <- "
data {
  int<lower=1> N_train;
  int<lower=1> J_train;
  vector[N_train] std_y_train;
  real avg_y;
  real sd_y;
  matrix[N_train, 9] X_train;
  int<lower=1, upper=J_train> school_train[N_train];
  
  int<lower=1> N_test;
  int<lower=1> J_test;
  matrix[N_test, 9] X_test;
  int<lower=1, upper=J_test> school_test[N_test];
  int<lower=1, upper=J_train> school_test_train[N_test];
}
parameters {
  real gamma0;
  vector[9] gammas;
  vector[J_train] u0;
  real<lower=0> tau;
  real<lower=0> sigma;
}
model {
  gamma0 ~ normal(0, 1);
  gammas ~ normal(0, 0.5);
  tau ~ exponential(3);
  sigma ~ exponential(2);
  u0 ~ normal(0, tau);
  
  {
    vector[N_train] mu_train;
    for (n in 1:N_train) {
      int j = school_train[n];
      mu_train[n] = gamma0 + X_train[n] * gammas + u0[j];
    }
    std_y_train ~ normal(mu_train, sigma);
  }
}
generated quantities {
  vector[N_train] y_pred_train;
  vector[N_train] log_lik_train;
  vector[N_test] y_pred_test;
  vector[N_test] log_lik_test;
  vector[N_test] y_pred_test_obs;
  vector[N_test] log_lik_test_obs;
  
  for (n in 1:N_train) {
    int j = school_train[n];
    real mu_train = gamma0 + X_train[n] * gammas + u0[j];
    y_pred_train[n] = avg_y + sd_y * normal_rng(mu_train, sigma);
    log_lik_train[n] = normal_lpdf(std_y_train[n] | mu_train, sigma);
  }
  
  {
    vector[J_test] u0_test;
    for (j in 1:J_test) {
      u0_test[j] = normal_rng(0, tau);
    }
    
    for (n in 1:N_test) {
      int j = school_test[n];
      real mu_test = gamma0 + X_test[n] * gammas + u0_test[j];
      y_pred_test[n] = avg_y + sd_y * normal_rng(mu_test, sigma);
      log_lik_test[n] = normal_lpdf((y_pred_test[n] - avg_y) / sd_y | mu_test, sigma);
    }
    for (n in 1:N_test) {
      int j = school_test_train[n];
      real mu_obs = gamma0 + X_test[n] * gammas + u0[j];
      y_pred_test_obs[n] = avg_y + sd_y * normal_rng(mu_obs, sigma);
      log_lik_test_obs[n] = normal_lpdf((y_pred_test_obs[n] - avg_y) / sd_y | mu_obs, sigma);
    }
  }
}
"

stan_models$m2 <- "
data {
  int<lower=1> N_train;
  int<lower=1> J_train;
  vector[N_train] std_y_train;
  real avg_y;
  real sd_y;
  matrix[N_train, 9] X_train;
  int<lower=1, upper=J_train> school_train[N_train];
  
  int<lower=1> N_test;
  int<lower=1> J_test;
  matrix[N_test, 9] X_test;
  int<lower=1, upper=J_test> school_test[N_test];
  int<lower=1, upper=J_train> school_test_train[N_test];
}
parameters {
  real gamma0;
  vector[9] gammas;
  matrix[2, J_train] u_raw;
  vector<lower=0>[2] tau;
  cholesky_factor_corr[2] L_u;
  real<lower=0> sigma;
}
transformed parameters {
  matrix[J_train, 2] u = (diag_pre_multiply(tau, L_u) * u_raw)';
}
model {
  gamma0 ~ normal(0, 1);
  gammas ~ normal(0, 0.5);
  tau ~ exponential(3);
  L_u ~ lkj_corr_cholesky(1);
  sigma ~ exponential(2);
  
  to_vector(u_raw) ~ std_normal();
  
  {
    vector[N_train] mu_train;
    for (n in 1:N_train) {
      int j = school_train[n];
      mu_train[n] = gamma0 + X_train[n] * gammas + u[j, 1] + u[j, 2] * X_train[n, 1];
    }
    std_y_train ~ normal(mu_train, sigma);
  }
}
generated quantities {
  vector[N_train] y_pred_train;
  vector[N_train] log_lik_train;
  vector[N_test] y_pred_test;
  vector[N_test] log_lik_test;
  vector[N_test] y_pred_test_obs;
  vector[N_test] log_lik_test_obs;
  
  for (n in 1:N_train) {
    int j = school_train[n];
    real mu_train = gamma0 + X_train[n] * gammas + u[j, 1] + u[j, 2] * X_train[n, 1];
    y_pred_train[n] = avg_y + sd_y * normal_rng(mu_train, sigma);
    log_lik_train[n] = normal_lpdf(std_y_train[n] | mu_train, sigma);
  }
  
  {
    matrix[J_test, 2] u_test;
    for (j in 1:J_test) {
      vector[2] u_test_raw = to_vector(normal_rng(rep_vector(0, 2), 1));
      u_test[j] = (diag_pre_multiply(tau, L_u) * u_test_raw)';
    }
    
    for (n in 1:N_test) {
      int j = school_test[n];
      real mu_test = gamma0 + X_test[n] * gammas + u_test[j, 1] + u_test[j, 2] * X_test[n, 1];
      y_pred_test[n] = avg_y + sd_y * normal_rng(mu_test, sigma);
      log_lik_test[n] = normal_lpdf((y_pred_test[n] - avg_y) / sd_y | mu_test, sigma);
    }
    for (n in 1:N_test) {
      int j = school_test_train[n];
      real mu_obs = gamma0 + X_test[n] * gammas + u[j, 1] + u[j, 2] * X_test[n, 1];
      y_pred_test_obs[n] = avg_y + sd_y * normal_rng(mu_obs, sigma);
      log_lik_test_obs[n] = normal_lpdf((y_pred_test_obs[n] - avg_y) / sd_y | mu_obs, sigma);
    }
  }
}
"

stan_models$m3 <- "
data {
  int<lower=1> N_train;
  int<lower=1> J_train;
  vector[N_train] std_y_train;
  real avg_y;
  real sd_y;
  matrix[N_train, 9] X_train;
  int<lower=1, upper=J_train> school_train[N_train];
  
  int<lower=1> N_test;
  int<lower=1> J_test;
  matrix[N_test, 9] X_test;
  int<lower=1, upper=J_test> school_test[N_test];
  int<lower=1, upper=J_train> school_test_train[N_test];
}
parameters {
  real gamma0;
  vector[9] gammas;
  matrix[2, J_train] u_raw;
  vector<lower=0>[2] tau;
  cholesky_factor_corr[2] L_u;
  real<lower=0> sigma;
}
transformed parameters {
  matrix[J_train, 2] u = (diag_pre_multiply(tau, L_u) * u_raw)';
}
model {
  gamma0 ~ normal(0, 1);
  gammas ~ normal(0, 0.5);
  tau ~ exponential(3);
  L_u ~ lkj_corr_cholesky(1);
  sigma ~ exponential(2);
  
  to_vector(u_raw) ~ std_normal();
  
  {
    vector[N_train] mu_train;
    for (n in 1:N_train) {
      int j = school_train[n];
      mu_train[n] = gamma0 + X_train[n] * gammas + u[j, 1] + u[j, 2] * X_train[n, 5];
    }
    std_y_train ~ normal(mu_train, sigma);
  }
}
generated quantities {
  vector[N_train] y_pred_train;
  vector[N_train] log_lik_train;
  vector[N_test] y_pred_test;
  vector[N_test] log_lik_test;
  vector[N_test] y_pred_test_obs;
  vector[N_test] log_lik_test_obs;
  
  for (n in 1:N_train) {
    int j = school_train[n];
    real mu_train = gamma0 + X_train[n] * gammas + u[j, 1] + u[j, 2] * X_train[n, 5];
    y_pred_train[n] = avg_y + sd_y * normal_rng(mu_train, sigma);
    log_lik_train[n] = normal_lpdf(std_y_train[n] | mu_train, sigma);
  }
  
  {
    matrix[J_test, 2] u_test;
    for (j in 1:J_test) {
      vector[2] u_test_raw = to_vector(normal_rng(rep_vector(0, 2), 1));
      u_test[j] = (diag_pre_multiply(tau, L_u) * u_test_raw)';
    }
    
    for (n in 1:N_test) {
      int j = school_test[n];
      real mu_test = gamma0 + X_test[n] * gammas + u_test[j, 1] + u_test[j, 2] * X_test[n, 5];
      y_pred_test[n] = avg_y + sd_y * normal_rng(mu_test, sigma);
      log_lik_test[n] = normal_lpdf((y_pred_test[n] - avg_y) / sd_y | mu_test, sigma);
    }
    for (n in 1:N_test) {
      int j = school_test_train[n];
      real mu_obs = gamma0 + X_test[n] * gammas + u[j, 1] + u[j, 2] * X_test[n, 5];
      y_pred_test_obs[n] = avg_y + sd_y * normal_rng(mu_obs, sigma);
      log_lik_test_obs[n] = normal_lpdf((y_pred_test_obs[n] - avg_y) / sd_y | mu_obs, sigma);
    }
  }
}
"

stan_models$m4 <- "
data {
  int<lower=1> N_train;
  int<lower=1> J_train;
  vector[N_train] std_y_train;
  real avg_y;
  real sd_y;
  matrix[N_train, 9] X_train;
  int<lower=1, upper=J_train> school_train[N_train];
  
  int<lower=1> N_test;
  int<lower=1> J_test;
  matrix[N_test, 9] X_test;
  int<lower=1, upper=J_test> school_test[N_test];
  int<lower=1, upper=J_train> school_test_train[N_test];
}
parameters {
  real gamma0;
  vector[9] gammas;
  matrix[2, J_train] u_raw;
  vector<lower=0>[2] tau;
  cholesky_factor_corr[2] L_u;
  real<lower=0> sigma;
}
transformed parameters {
  matrix[J_train, 2] u = (diag_pre_multiply(tau, L_u) * u_raw)';
}
model {
  gamma0 ~ normal(0, 1);
  gammas ~ normal(0, 0.5);
  tau ~ exponential(3);
  L_u ~ lkj_corr_cholesky(1);
  sigma ~ exponential(2);
  
  to_vector(u_raw) ~ std_normal();
  
  {
    vector[N_train] mu_train;
    for (n in 1:N_train) {
      int j = school_train[n];
      mu_train[n] = gamma0 + X_train[n] * gammas + u[j, 1] + u[j, 2] * X_train[n, 6];
    }
    std_y_train ~ normal(mu_train, sigma);
  }
}
generated quantities {
  vector[N_train] y_pred_train;
  vector[N_train] log_lik_train;
  vector[N_test] y_pred_test;
  vector[N_test] log_lik_test;
  vector[N_test] y_pred_test_obs;
  vector[N_test] log_lik_test_obs;
  
  for (n in 1:N_train) {
    int j = school_train[n];
    real mu_train = gamma0 + X_train[n] * gammas + u[j, 1] + u[j, 2] * X_train[n, 6];
    y_pred_train[n] = avg_y + sd_y * normal_rng(mu_train, sigma);
    log_lik_train[n] = normal_lpdf(std_y_train[n] | mu_train, sigma);
  }
  
  {
    matrix[J_test, 2] u_test;
    for (j in 1:J_test) {
      vector[2] u_test_raw = to_vector(normal_rng(rep_vector(0, 2), 1));
      u_test[j] = (diag_pre_multiply(tau, L_u) * u_test_raw)';
    }
    
    for (n in 1:N_test) {
      int j = school_test[n];
      real mu_test = gamma0 + X_test[n] * gammas + u_test[j, 1] + u_test[j, 2] * X_test[n, 6];
      y_pred_test[n] = avg_y + sd_y * normal_rng(mu_test, sigma);
      log_lik_test[n] = normal_lpdf((y_pred_test[n] - avg_y) / sd_y | mu_test, sigma);
    }
    for (n in 1:N_test) {
      int j = school_test_train[n];
      real mu_obs = gamma0 + X_test[n] * gammas + u[j, 1] + u[j, 2] * X_test[n, 6];
      y_pred_test_obs[n] = avg_y + sd_y * normal_rng(mu_obs, sigma);
      log_lik_test_obs[n] = normal_lpdf((y_pred_test_obs[n] - avg_y) / sd_y | mu_obs, sigma);
    }
  }
}
"

stan_models$m5 <- "
data {
  int<lower=1> N_train;
  int<lower=1> J_train;
  vector[N_train] std_y_train;
  real avg_y;
  real sd_y;
  matrix[N_train, 9] X_train;
  int<lower=1, upper=J_train> school_train[N_train];
  
  int<lower=1> N_test;
  int<lower=1> J_test;
  matrix[N_test, 9] X_test;
  int<lower=1, upper=J_test> school_test[N_test];
  int<lower=1, upper=J_train> school_test_train[N_test];
}
parameters {
  real gamma0;
  vector[9] gammas;
  matrix[2, J_train] u_raw;
  vector<lower=0>[2] tau;
  cholesky_factor_corr[2] L_u;
  real<lower=0> sigma;
}
transformed parameters {
  matrix[J_train, 2] u = (diag_pre_multiply(tau, L_u) * u_raw)';
}
model {
  gamma0 ~ normal(0, 1);
  gammas ~ normal(0, 0.5);
  tau ~ exponential(3);
  L_u ~ lkj_corr_cholesky(1);
  sigma ~ exponential(2);
  
  to_vector(u_raw) ~ std_normal();
  
  {
    vector[N_train] mu_train;
    for (n in 1:N_train) {
      int j = school_train[n];
      mu_train[n] = gamma0 + X_train[n] * gammas + u[j, 1] + u[j, 2] * X_train[n, 7];
    }
    std_y_train ~ normal(mu_train, sigma);
  }
}
generated quantities {
  vector[N_train] y_pred_train;
  vector[N_train] log_lik_train;
  vector[N_test] y_pred_test;
  vector[N_test] log_lik_test;
  vector[N_test] y_pred_test_obs;
  vector[N_test] log_lik_test_obs;
  
  for (n in 1:N_train) {
    int j = school_train[n];
    real mu_train = gamma0 + X_train[n] * gammas + u[j, 1] + u[j, 2] * X_train[n, 7];
    y_pred_train[n] = avg_y + sd_y * normal_rng(mu_train, sigma);
    log_lik_train[n] = normal_lpdf(std_y_train[n] | mu_train, sigma);
  }
  
  {
    matrix[J_test, 2] u_test;
    for (j in 1:J_test) {
      vector[2] u_test_raw = to_vector(normal_rng(rep_vector(0, 2), 1));
      u_test[j] = (diag_pre_multiply(tau, L_u) * u_test_raw)';
    }
    
    for (n in 1:N_test) {
      int j = school_test[n];
      real mu_test = gamma0 + X_test[n] * gammas + u_test[j, 1] + u_test[j, 2] * X_test[n, 7];
      y_pred_test[n] = avg_y + sd_y * normal_rng(mu_test, sigma);
      log_lik_test[n] = normal_lpdf((y_pred_test[n] - avg_y) / sd_y | mu_test, sigma);
    }
    for (n in 1:N_test) {
      int j = school_test_train[n];
      real mu_obs = gamma0 + X_test[n] * gammas + u[j, 1] + u[j, 2] * X_test[n, 7];
      y_pred_test_obs[n] = avg_y + sd_y * normal_rng(mu_obs, sigma);
      log_lik_test_obs[n] = normal_lpdf((y_pred_test_obs[n] - avg_y) / sd_y | mu_obs, sigma);
    }
  }
}
"

stan_models$m6 <- "
data {
  int<lower=1> N_train;
  int<lower=1> J_train;
  vector[N_train] std_y_train;
  real avg_y;
  real sd_y;
  matrix[N_train, 9] X_train;
  int<lower=1, upper=J_train> school_train[N_train];
  
  int<lower=1> N_test;
  int<lower=1> J_test;
  matrix[N_test, 9] X_test;
  int<lower=1, upper=J_test> school_test[N_test];
  int<lower=1, upper=J_train> school_test_train[N_test];
}
parameters {
  real gamma0;
  vector[9] gammas;
  matrix[2, J_train] u_raw;
  vector<lower=0>[2] tau;
  cholesky_factor_corr[2] L_u;
  real<lower=0> sigma;
}
transformed parameters {
  matrix[J_train, 2] u = (diag_pre_multiply(tau, L_u) * u_raw)';
}
model {
  gamma0 ~ normal(0, 1);
  gammas ~ normal(0, 0.5);
  tau ~ exponential(3);
  L_u ~ lkj_corr_cholesky(1);
  sigma ~ exponential(2);
  
  to_vector(u_raw) ~ std_normal();
  
  {
    vector[N_train] mu_train;
    for (n in 1:N_train) {
      int j = school_train[n];
      mu_train[n] = gamma0 + X_train[n] * gammas + u[j, 1] + u[j, 2] * X_train[n, 9];
    }
    std_y_train ~ normal(mu_train, sigma);
  }
}
generated quantities {
  vector[N_train] y_pred_train;
  vector[N_train] log_lik_train;
  vector[N_test] y_pred_test;
  vector[N_test] log_lik_test;
  vector[N_test] y_pred_test_obs;
  vector[N_test] log_lik_test_obs;
  
  for (n in 1:N_train) {
    int j = school_train[n];
    real mu_train = gamma0 + X_train[n] * gammas + u[j, 1] + u[j, 2] * X_train[n, 9];
    y_pred_train[n] = avg_y + sd_y * normal_rng(mu_train, sigma);
    log_lik_train[n] = normal_lpdf(std_y_train[n] | mu_train, sigma);
  }
  
  {
    matrix[J_test, 2] u_test;
    for (j in 1:J_test) {
      vector[2] u_test_raw = to_vector(normal_rng(rep_vector(0, 2), 1));
      u_test[j] = (diag_pre_multiply(tau, L_u) * u_test_raw)';
    }
    
    for (n in 1:N_test) {
      int j = school_test[n];
      real mu_test = gamma0 + X_test[n] * gammas + u_test[j, 1] + u_test[j, 2] * X_test[n, 9];
      y_pred_test[n] = avg_y + sd_y * normal_rng(mu_test, sigma);
      log_lik_test[n] = normal_lpdf((y_pred_test[n] - avg_y) / sd_y | mu_test, sigma);
    }
    for (n in 1:N_test) {
      int j = school_test_train[n];
      real mu_obs = gamma0 + X_test[n] * gammas + u[j, 1] + u[j, 2] * X_test[n, 9];
      y_pred_test_obs[n] = avg_y + sd_y * normal_rng(mu_obs, sigma);
      log_lik_test_obs[n] = normal_lpdf((y_pred_test_obs[n] - avg_y) / sd_y | mu_obs, sigma);
    }
  }
}
"

stan_models$m7 <- "
data {
  int<lower=1> N_train;
  int<lower=1> J_train;
  vector[N_train] std_y_train;
  real avg_y;
  real sd_y;
  matrix[N_train, 9] X_train;
  int<lower=1, upper=J_train> school_train[N_train];
  
  int<lower=1> N_test;
  int<lower=1> J_test;
  matrix[N_test, 9] X_test;
  int<lower=1, upper=J_test> school_test[N_test];
  int<lower=1, upper=J_train> school_test_train[N_test];
}
parameters {
  real gamma0;
  vector[9] gammas;
  matrix[6, J_train] u_raw;
  vector<lower=0>[6] tau;
  cholesky_factor_corr[6] L_u;
  real<lower=0> sigma;
}
transformed parameters {
  matrix[J_train, 6] u = (diag_pre_multiply(tau, L_u) * u_raw)';
}
model {
  gamma0 ~ normal(0, 1);
  gammas ~ normal(0, 0.5);
  tau ~ exponential(3);
  L_u ~ lkj_corr_cholesky(1);
  sigma ~ exponential(2);
  
  to_vector(u_raw) ~ std_normal();
  
  {
    vector[N_train] mu_train;
    for (n in 1:N_train) {
      int j = school_train[n];
      mu_train[n] = gamma0 + X_train[n] * gammas + u[j, 1] + 
                    u[j, 2] * X_train[n, 1] + u[j, 3] * X_train[n, 5] + 
                    u[j, 4] * X_train[n, 6] + u[j, 5] * X_train[n, 7] + 
                    u[j, 6] * X_train[n, 9];
    }
    std_y_train ~ normal(mu_train, sigma);
  }
}
generated quantities {
  vector[N_train] y_pred_train;
  vector[N_train] log_lik_train;
  vector[N_test] y_pred_test;
  vector[N_test] log_lik_test;
  vector[N_test] y_pred_test_obs;
  vector[N_test] log_lik_test_obs;
  
  for (n in 1:N_train) {
    int j = school_train[n];
    real mu_train = gamma0 + X_train[n] * gammas + u[j, 1] + 
                    u[j, 2] * X_train[n, 1] + u[j, 3] * X_train[n, 5] + 
                    u[j, 4] * X_train[n, 6] + u[j, 5] * X_train[n, 7] + 
                    u[j, 6] * X_train[n, 9];
    y_pred_train[n] = avg_y + sd_y * normal_rng(mu_train, sigma);
    log_lik_train[n] = normal_lpdf(std_y_train[n] | mu_train, sigma);
  }
  
  {
    matrix[J_test, 6] u_test;
    for (j in 1:J_test) {
      vector[6] u_test_raw = to_vector(normal_rng(rep_vector(0, 6), 1));
      u_test[j] = (diag_pre_multiply(tau, L_u) * u_test_raw)';
    }
    
    for (n in 1:N_test) {
      int j = school_test[n];
      real mu_test = gamma0 + X_test[n] * gammas + u_test[j, 1] + 
                     u_test[j, 2] * X_test[n, 1] + u_test[j, 3] * X_test[n, 5] + 
                     u_test[j, 4] * X_test[n, 6] + u_test[j, 5] * X_test[n, 7] + 
                     u_test[j, 6] * X_test[n, 9];
      y_pred_test[n] = avg_y + sd_y * normal_rng(mu_test, sigma);
      log_lik_test[n] = normal_lpdf((y_pred_test[n] - avg_y) / sd_y | mu_test, sigma);
    }
    for (n in 1:N_test) {
      int j = school_test_train[n];
      real mu_obs = gamma0 + X_test[n] * gammas + u[j, 1] + 
                     u[j, 2] * X_test[n, 1] + u[j, 3] * X_test[n, 5] + 
                     u[j, 4] * X_test[n, 6] + u[j, 5] * X_test[n, 7] + 
                     u[j, 6] * X_test[n, 9];
      y_pred_test_obs[n] = avg_y + sd_y * normal_rng(mu_obs, sigma);
      log_lik_test_obs[n] = normal_lpdf((y_pred_test_obs[n] - avg_y) / sd_y | mu_obs, sigma);
    }
  }
}
"
