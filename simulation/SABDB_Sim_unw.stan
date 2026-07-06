data {
  int<lower=1> N;                   // total observations
  int<lower=1> S;                   // number of states (formerly C)
  int<lower=1> K;                   // number of covariates (formerly M)
  int<lower=1> NN[S];               // array storing the number of observations in each state
  matrix[N, K] X;                   // design matrix of covariates
  vector[N] y;                      // outcome
  int<lower=1, upper=S> state[N];   // state ID (formerly cycle)
  
  // Prior hyperparameters
  real<lower=0> nu1;                // shape for Inv-Gamma
  real<lower=0> nu2;                // scale for Inv-Gamma
}

transformed data {
  vector[K] mu_x;
  vector[K] sd_x;
  matrix[N, K] X_std;
  
  real mu_y = mean(y);
  real sd_y = sd(y);
  vector[N] y_std = (y - mu_y) / sd_y;

  // Standardize covariates (intercept is assumed to be column 1)
  X_std[, 1] = X[, 1]; 
  mu_x[1] = 0;
  sd_x[1] = 1;
  for (k in 2:K) {
    mu_x[k] = mean(col(X, k));
    sd_x[k] = sd(col(X, k));
    X_std[, k] = (X[, k] - mu_x[k]) / sd_x[k];
  }

}

parameters {
  vector[K] beta_std[S];            // An array of S coefficient vectors (one for each state)
  vector[K] mu_beta_std;            // Global mean for coefficients
  vector<lower=0>[K] tau2_beta;     // Variance of coefficients across states
  real<lower=0> sigma_y_std;        // Residual SD (on standardized scale)
}

model {
  // Hyperpriors
  mu_beta_std ~ normal(0, 3);
  tau2_beta ~ inv_gamma(nu1, nu2);
  sigma_y_std ~ cauchy(0, 5);
  
  // Hierarchical prior for state-level coefficients
  for (s in 1:S) {
    beta_std[s] ~ normal(mu_beta_std, sqrt(tau2_beta));
  }

  for (n in 1:N) {
    y_std[n] ~ normal(dot_product(X_std[n, ], beta_std[state[n]]), sigma_y_std);
  }
}

generated quantities {
  vector[K] beta[S];                // Array for un-standardized coefficients
  real<lower=0> sigma_y = sigma_y_std * sd_y;
  vector[N] log_lik;
  
  // Un-standardize coefficients for each state
  for (s in 1:S) {
    beta[s][1] = sd_y * beta_std[s][1] + mu_y;
    for (k in 2:K) {
      beta[s][k] = (sd_y / sd_x[k]) * beta_std[s][k];
      beta[s][1] = beta[s][1] - beta[s][k] * mu_x[k];
    }
  }

  // Calculate log-likelihood for model checking (e.g., LOO, WAIC)
  for (n in 1:N) {
    log_lik[n] = normal_lpdf(y[n] | X[n, ] * beta[state[n]], sigma_y);
  }
}
