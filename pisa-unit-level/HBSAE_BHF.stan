// =============================================================================
// Unit-Level HBSAE (BHF-style) - Standard Practice
// Fixed slopes, random intercept only per country
// y_ij = x_ij'beta + u_i + e_ij
// =============================================================================

data {
  int<lower=1> N;
  int<lower=1> S;
  int<lower=1> K;
  matrix[N, K] X;
  vector[N] y;
  array[N] int<lower=1, upper=S> country;
}

transformed data {
  real mu_y = mean(y);
  real sd_y = sd(y);
  vector[N] y_std = (y - mu_y) / sd_y;

  vector[K] mu_x;
  vector[K] sd_x;
  matrix[N, K] X_std;

  X_std[, 1] = X[, 1];
  mu_x[1] = 0;
  sd_x[1] = 1;
  for (k in 2:K) {
    mu_x[k] = mean(col(X, k));
    sd_x[k] = sd(col(X, k));
    if (sd_x[k] > 0)
      X_std[, k] = (X[, k] - mu_x[k]) / sd_x[k];
    else
      X_std[, k] = X[, k] - mu_x[k];
  }
}

parameters {
  vector[K] beta_std;           // fixed effects (shared across all countries)
  vector[S] u_std;              // random intercept per country
  real<lower=0> sigma_u_std;    // SD of random intercepts
  real<lower=0> sigma_y_std;    // residual SD
}

model {
  beta_std ~ normal(0, 10);
  sigma_u_std ~ cauchy(0, 5);
  sigma_y_std ~ cauchy(0, 5);

  u_std ~ normal(0, sigma_u_std);

  for (n in 1:N)
    y_std[n] ~ normal(dot_product(X_std[n, ], beta_std) + u_std[country[n]], sigma_y_std);
}

generated quantities {
  // Un-standardize
  vector[K] beta;
  vector[S] u;
  real<lower=0> sigma_u = sigma_u_std * sd_y;
  real<lower=0> sigma_y = sigma_y_std * sd_y;
  vector[N] log_lik;

  beta[1] = sd_y * beta_std[1] + mu_y;
  for (k in 2:K) {
    if (sd_x[k] > 0)
      beta[k] = (sd_y / sd_x[k]) * beta_std[k];
    else
      beta[k] = sd_y * beta_std[k];
    beta[1] = beta[1] - beta[k] * mu_x[k];
  }

  for (s in 1:S)
    u[s] = u_std[s] * sd_y;

  for (n in 1:N)
    log_lik[n] = normal_lpdf(y[n] | dot_product(X[n, ], beta) + u[country[n]], sigma_y);
}
