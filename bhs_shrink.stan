data {
  int<lower=1> N_train;          
  int<lower=1> N_test;           
  int<lower=2> K;                
  int<lower=1> P;                
  
  matrix[N_train, P] X_train;    
  matrix[N_test, P] X_test;      
  matrix[N_train, K] lpd_point;  
}

parameters {
  matrix[K-1, P] beta_raw;       // Raw coefficients
  real<lower=0> tau_global;      // Global shrinkage
  vector<lower=0>[K-1] tau_model; // Model-specific shrinkage
  vector<lower=0>[P] tau_pred;   // Predictor-specific shrinkage
}

transformed parameters {
  matrix[K-1, P] beta;
  
  // Hierarchical shrinkage: global × model × predictor
  for(k in 1:(K-1)) {
    for(p in 1:P) {
      beta[k, p] = beta_raw[k, p] * tau_global * tau_model[k] * tau_pred[p];
    }
  }
}

model {
  // Regularization priors
  tau_global ~ normal(0, 0.05);              
  tau_model ~ normal(0, 0.1);                
  tau_pred ~ normal(0, 0.1);                 
  to_vector(beta_raw) ~ std_normal();        
  
  // Likelihood
  {
    matrix[N_train, K] f;
    matrix[N_train, K] log_weights;
    
    f[, 1:(K-1)] = X_train * beta';
    f[, K] = rep_vector(0, N_train);
    
    log_weights = f + lpd_point;
    
    for(n in 1:N_train) {
      target += log_sum_exp(log_weights[n]);
    }
  }
}

generated quantities {
  matrix[N_test, K] weights_test;
  matrix[N_train, K] weights_train;
  
  {
    matrix[N_test, K] f_test;
    f_test[, 1:(K-1)] = X_test * beta';
    f_test[, K] = rep_vector(0, N_test);
    
    for(n in 1:N_test) {
      weights_test[n] = to_row_vector(softmax(to_vector(f_test[n])));
    }
  }
  
  {
    matrix[N_train, K] f_train;
    f_train[, 1:(K-1)] = X_train * beta';
    f_train[, K] = rep_vector(0, N_train);
    
    for(n in 1:N_train) {
      weights_train[n] = to_row_vector(softmax(to_vector(f_train[n])));
    }
  }
}
