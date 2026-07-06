// =============================================================================
// SABDB Model for PISA 2018
// Adapted from SABDB_Sim_unw.stan
// Countries = states, Immigration status + ESCS as covariates
// =============================================================================

data {
  int<lower=1> N;                   // total observations
  int<lower=1> S;                   // number of countries (states)
  int<lower=1> K;                   // number of covariates
  array[S] int<lower=1> NN;         // observations per country
  matrix[N, K] X;                   // design matrix
  vector[N] y;                      // outcome (pv1math)
  array[N] int<lower=1, upper=S> country;  // country index
  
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

  // Standardize covariates (intercept is column 1)
  X_std[, 1] = X[, 1]; 
  mu_x[1] = 0;
  sd_x[1] = 1;
  for (k in 2:K) {
    mu_x[k] = mean(col(X, k));
    sd_x[k] = sd(col(X, k));
    if (sd_x[k] > 0) {
      X_std[, k] = (X[, k] - mu_x[k]) / sd_x[k];
    } else {
      X_std[, k] = X[, k] - mu_x[k];
    }
  }
}

parameters {
  array[S] vector[K] beta_std;      // country-specific coefficients (standardized)
  vector[K] mu_beta_std;            // global mean for coefficients
  vector<lower=0>[K] tau2_beta;     // variance of coefficients across countries
  real<lower=0> sigma_y_std;        // residual SD (standardized scale)
}

model {
  // Hyperpriors
  mu_beta_std ~ normal(0, 3);
  tau2_beta ~ inv_gamma(nu1, nu2);
  sigma_y_std ~ cauchy(0, 5);
  
  // Hierarchical prior for country-level coefficients
  for (s in 1:S) {
    beta_std[s] ~ normal(mu_beta_std, sqrt(tau2_beta));
  }

  // Likelihood
  for (n in 1:N) {
    y_std[n] ~ normal(dot_product(X_std[n, ], beta_std[country[n]]), sigma_y_std);
  }
}

generated quantities {
  array[S] vector[K] beta;          // un-standardized coefficients
  real<lower=0> sigma_y = sigma_y_std * sd_y;
  vector[N] log_lik;
  
  // Un-standardize coefficients for each country
  for (s in 1:S) {
    beta[s][1] = sd_y * beta_std[s][1] + mu_y;
    for (k in 2:K) {
      if (sd_x[k] > 0) {
        beta[s][k] = (sd_y / sd_x[k]) * beta_std[s][k];
      } else {
        beta[s][k] = sd_y * beta_std[s][k];
      }
      beta[s][1] = beta[s][1] - beta[s][k] * mu_x[k];
    }
  }

  // Log-likelihood for LOO/WAIC
  for (n in 1:N) {
    log_lik[n] = normal_lpdf(y[n] | dot_product(X[n, ], beta[country[n]]), sigma_y);
  }
}
