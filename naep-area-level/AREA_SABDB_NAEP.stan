// =============================================================================
// Area-Level SABDB Model for NAEP Grade 8 Mathematics
// -----------------------------------------------------------------------------
// Implements the two-step area-level SABDB described in Chapter 3:
//   Step 1 (outside Stan): K-means clustering of states into K = 4 groups.
//   Step 2 (this file):    Fit a single SABDB model in which each state has
//                          its own vector of regression coefficients drawn
//                          from a common hyperprior with coefficient-specific
//                          between-state variance parameters tau^2.
//
// The K-means cluster labels enter the design matrix x as K - 1 dummy
// indicators (handled in R via model.matrix), so cluster membership is a
// fixed-effect covariate rather than a separate borrowing unit. SABDB's
// dynamic borrowing operates across the 50 state-specific coefficient
// vectors, with each coefficient having its own tau^2_k.
//
//   y_i | beta_s, sigma_y ~ Normal(x_i' beta_{s[i]}, sigma_y^2)
//   beta_s | mu, tau2     ~ Normal(mu, diag(tau2)),   s = 1,..., S
//   mu                     ~ Normal(0, 4)          (on standardized scale)
//   tau2                   ~ Inv-Gamma(nu1, nu2)
//   sigma_y                ~ Half-Cauchy(0, 2)     (on standardized scale)
// =============================================================================

data {
  int<lower=1> N;                      // number of observations (= number of states)
  int<lower=1> M;                      // number of columns in x (incl. intercept, cluster dummies)
  int<lower=1> S;                      // number of states
  int<lower=1, upper=S> state[N];      // state index for each observation
  matrix[N, M] x;                      // covariate matrix
  vector[N] y;                         // state-level direct estimates (Black means)
  real<lower=0> nu1;                   // shape for Inv-Gamma prior on tau2
  real<lower=0> nu2;                   // scale for Inv-Gamma prior on tau2
}

transformed data {
  vector[M] mu_x;
  vector[M] sd_x;
  matrix[N, M] x_std;

  real mu_y = mean(y);
  real sd_y = sd(y);
  vector[N] y_std = (y - mu_y) / sd_y;

  // Leave intercept column (column 1) unscaled; standardize all other columns
  x_std[, 1] = x[, 1];
  for (m in 2:M) {
    mu_x[m] = mean(x[, m]);
    sd_x[m] = sd(x[, m]);
    x_std[, m] = (x[, m] - mu_x[m]) / sd_x[m];
  }
}

parameters {
  vector[M] beta_std[S];               // state-specific standardized coefficients
  vector[M] mu_std;                    // common hyper-mean
  vector<lower=0>[M] tau2_beta;        // coefficient-specific between-state variance
  real<lower=0> sigma_y_std;           // residual SD (standardized scale)
}

model {
  // Hyperpriors
  mu_std ~ normal(0, 4);
  tau2_beta ~ inv_gamma(nu1, nu2);
  sigma_y_std ~ cauchy(0, 2);

  // State-specific coefficients borrow strength across all states through
  // a common hyperprior, with each coefficient having its own tau^2.
  for (s in 1:S)
    beta_std[s] ~ normal(mu_std, sqrt(tau2_beta));

  // Likelihood: each state's direct estimate is regressed on its covariates
  // using that state's own coefficient vector.
  for (n in 1:N)
    y_std[n] ~ normal(x_std[n, ] * beta_std[state[n]], sigma_y_std);
}

generated quantities {
  // Back-transform the first state's (Georgia's, after reordering in R)
  // coefficient vector to the original NAEP score scale. The R driver
  // multiplies these draws by x_Georgia to obtain the posterior predictive
  // distribution of Georgia's true mean.
  vector[M] beta;
  real<lower=0> sigma_y = sigma_y_std * sd_y;

  beta[1] = sd_y * beta_std[1, 1] + mu_y;
  for (m in 2:M) {
    beta[m] = sd_y / sd_x[m] * beta_std[1, m];
    beta[1] -= beta[m] * mu_x[m];
  }
}
