# =============================================================================
# NAEP 2019 Grade 8 Mathematics - Area-Level SABDB Runs
# =============================================================================
# Fits the area-level SABDB model described in Chapter 3:
#   Step 1 (naep_area_clustering.R): K-means clustering of 50 states into
#          K = 4 empirically similar groups.
#   Step 2 (this script): Fit the SABDB model, where each state has its
#          own vector of regression coefficients drawn from a common
#          hyperprior, and the K-means cluster labels enter the design
#          matrix as fixed-effect dummy variables. This combination allows
#          SABDB's coefficient-specific dynamic borrowing to operate across
#          states while the cluster dummies absorb the largest sources of
#          between-state heterogeneity.
#
# For each of 100 replications:
#   1. Replace the Georgia direct estimate with the simulated small-sample
#      mean of 43 Black students.
#   2. Place Georgia in the first row so its state-specific coefficient
#      vector can be extracted cleanly from the Stan output.
#   3. Fit the SABDB model on all 50 states.
#   4. Compute the posterior distribution of Georgia's predicted true mean
#      as x_Georgia' * beta_Georgia.
#   5. Record posterior mean, 95% credible interval, coverage indicator
#      (whether the interval contains the true mean 263.6628), absolute
#      bias, and a "winner" indicator comparing SABDB bias to the direct-
#      estimate bias.
# =============================================================================

library(dplyr)
library(rstan)

options(mc.cores = parallel::detectCores())
rstan_options(auto_write = TRUE)

# --- Configuration ---
OUTPUT_DIR   <- "outputs_area_naep"
STAN_FILE    <- "AREA_SABDB_NAEP.stan"
TARGET_STATE <- "Georgia"
TARGET_MEAN  <- 263.6628
N_REPS       <- 100
ITER         <- 5000
CHAINS       <- 4
THIN         <- 10
NU1          <- 1
NU2          <- 0.01
SEED         <- 20260429

# --- Load prepared data ---
state.dat <- readRDS(file.path(OUTPUT_DIR, "state_data_clustered.rds"))
smean     <- readRDS(file.path(OUTPUT_DIR, "ga_replications.rds"))

# --- Compile Stan model once ---
stan_model_obj <- stan_model(STAN_FILE)

# --- Storage ---
results <- data.frame(
  rep          = integer(N_REPS),
  sabdb_mean   = numeric(N_REPS),
  sabdb_low    = numeric(N_REPS),
  sabdb_high   = numeric(N_REPS),
  in_ci        = logical(N_REPS),
  bias_sabdb   = numeric(N_REPS),
  winner_sabdb = integer(N_REPS)
)

# --- Replication loop ---
for (rep in seq_len(N_REPS)) {

  cat(sprintf("Replication %d of %d ...\n", rep, N_REPS))

  # Replace Georgia's Black mean with the rep-specific small-sample mean
  rep_dat <- state.dat %>%
    mutate(Black = if_else(State == TARGET_STATE,
                           smean$smean[rep], Black)) %>%
    mutate(cluster = factor(cluster))

  # Reorder so Georgia is row 1 (so its state-specific beta can be
  # extracted as the first state-level coefficient vector in Stan)
  rep_dat <- bind_rows(
    rep_dat %>% filter(State == TARGET_STATE),
    rep_dat %>% filter(State != TARGET_STATE)
  )

  # Build design matrix: intercept + White + NSLP_pct + ELL_pct + cluster dummies
  # The `cluster` factor is automatically expanded into K - 1 dummy columns
  # by model.matrix(), so cluster membership enters the SABDB regression as
  # fixed-effect contrasts.
  combDt <- rep_dat %>% select(White, Black, NSLP_pct, ELL_pct, cluster)
  x <- as.matrix(model.matrix(Black ~ ., data = combDt))
  y <- rep_dat$Black

  N <- nrow(x)
  M <- ncol(x)
  S <- length(unique(rep_dat$State))
  state_idx <- as.integer(factor(rep_dat$State, levels = unique(rep_dat$State)))

  stan_data <- list(
    N     = N,
    M     = M,
    S     = S,
    state = state_idx,
    x     = x,
    y     = y,
    nu1   = NU1,
    nu2   = NU2
  )

  fit <- sampling(stan_model_obj,
                  data    = stan_data,
                  iter    = ITER,
                  chains  = CHAINS,
                  thin    = THIN,
                  seed    = SEED + rep,
                  refresh = 0)

  # Extract Georgia's posterior draws. The Stan model's `generated quantities`
  # block returns `beta` back-transformed to the original NAEP score scale
  # for state 1 (Georgia, after reordering above).
  beta_samples <- rstan::extract(fit, pars = "beta")$beta
  x_ga <- as.numeric(x[which(rep_dat$State == TARGET_STATE), ])
  pred_draws <- as.vector(beta_samples %*% x_ga)

  pred_mean <- mean(pred_draws)
  pred_ci   <- quantile(pred_draws, probs = c(0.025, 0.975))
  in_ci     <- as.numeric(pred_ci[1] < TARGET_MEAN & pred_ci[2] > TARGET_MEAN)
  bias      <- pred_mean - TARGET_MEAN
  winner    <- as.integer(abs(bias) < abs(smean$smean[rep] - TARGET_MEAN))

  results[rep, ] <- list(rep, pred_mean, pred_ci[1], pred_ci[2],
                         as.logical(in_ci), bias, winner)
}

# --- Summaries ---
cat("\n--- Area-Level SABDB results over", N_REPS, "replications ---\n")
cat("  Mean Absolute Difference (MAD):", round(mean(abs(results$bias_sabdb)), 3), "\n")
cat("  Mean Squared Error (MSE):      ", round(mean(results$bias_sabdb^2),    3), "\n")
cat("  SD of bias:                    ", round(sd(results$bias_sabdb),        3), "\n")
cat("  Coverage Probability (CP):     ", round(mean(results$in_ci),           3), "\n")
cat("  Winner vs. direct estimate:    ", round(mean(results$winner_sabdb),    3), "\n")

# --- Save ---
write.csv(results, file.path(OUTPUT_DIR, "sabdb_results.csv"), row.names = FALSE)
cat("\nSaved:", file.path(OUTPUT_DIR, "sabdb_results.csv"), "\n")
