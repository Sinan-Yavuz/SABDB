# =============================================================================
# NAEP 2019 Grade 8 Mathematics - Area-Level HBSAE (Control) Runs
# =============================================================================
# Fits the area-level HBSAE comparison model: a global linear regression of
# state-level Black-student mean scores on White student means, NSLP
# eligibility percentage, and ELL percentage, with a state-level random
# intercept. This serves as the HBSAE control against which the K-means
# area-level SABDB results are compared.
#
# For each of 100 replications:
#   1. Replace the Georgia direct estimate with the simulated small-sample
#      mean of 43 Black students.
#   2. Fit one HBSAE model to all 50 states together using brms.
#   3. Extract the posterior prediction for Georgia and record the
#      posterior mean, 95% credible interval, coverage indicator,
#      absolute bias, and a "winner" indicator against the direct estimate.
# =============================================================================

library(dplyr)
library(brms)

options(mc.cores = parallel::detectCores())

# --- Configuration ---
OUTPUT_DIR   <- "outputs_area_naep"
TARGET_STATE <- "Georgia"
TARGET_MEAN  <- 263.6628
N_REPS       <- 100
ITER         <- 4000
WARMUP       <- 2000
CHAINS       <- 4
THIN         <- 10
SEED         <- 123

# --- Load prepared data ---
state.dat <- readRDS(file.path(OUTPUT_DIR, "state_data_clustered.rds"))
smean     <- readRDS(file.path(OUTPUT_DIR, "ga_replications.rds"))

# --- Storage ---
results <- data.frame(
  rep          = integer(N_REPS),
  hbsae_mean   = numeric(N_REPS),
  hbsae_low    = numeric(N_REPS),
  hbsae_high   = numeric(N_REPS),
  in_ci        = logical(N_REPS),
  bias_hbsae   = numeric(N_REPS),
  winner_hbsae = integer(N_REPS)
)

# --- Replication loop ---
for (rep in seq_len(N_REPS)) {

  cat(sprintf("Replication %d of %d ...\n", rep, N_REPS))

  rep_dat <- state.dat %>%
    mutate(Black = if_else(State == TARGET_STATE,
                           smean$smean[rep], Black))

  # Fit the global HBSAE model: fixed slopes for all covariates plus a
  # state-level random intercept.
  hbsae_fit <- brm(
    formula = Black ~ White + NSLP_pct + ELL_pct + (1 | State),
    data    = rep_dat,
    family  = gaussian(),
    chains  = CHAINS,
    iter    = ITER,
    warmup  = WARMUP,
    thin    = THIN,
    cores   = CHAINS,
    seed    = SEED,
    control = list(adapt_delta = 0.95, max_treedepth = 12),
    refresh = 0
  )

  # Posterior predictions for all states (including Georgia)
  state_preds <- posterior_predict(hbsae_fit, newdata = rep_dat,
                                   allow_new_levels = TRUE)
  ga_idx   <- which(rep_dat$State == TARGET_STATE)
  ga_draws <- state_preds[, ga_idx]

  pred_mean <- mean(ga_draws)
  pred_ci   <- quantile(ga_draws, probs = c(0.025, 0.975))
  in_ci     <- as.numeric(pred_ci[1] < TARGET_MEAN & pred_ci[2] > TARGET_MEAN)
  bias      <- pred_mean - TARGET_MEAN
  winner    <- as.integer(abs(bias) < abs(smean$smean[rep] - TARGET_MEAN))

  results[rep, ] <- list(rep, pred_mean, pred_ci[1], pred_ci[2],
                         as.logical(in_ci), bias, winner)
}

# --- Summaries ---
cat("\n--- Area-Level HBSAE results over", N_REPS, "replications ---\n")
cat("  Mean Absolute Difference (MAD):", round(mean(abs(results$bias_hbsae)), 3), "\n")
cat("  Mean Squared Error (MSE):      ", round(mean(results$bias_hbsae^2),    3), "\n")
cat("  SD of bias:                    ", round(sd(results$bias_hbsae),        3), "\n")
cat("  Coverage Probability (CP):     ", round(mean(results$in_ci),           3), "\n")
cat("  Winner vs. direct estimate:    ", round(mean(results$winner_hbsae),    3), "\n")

# --- Save ---
write.csv(results, file.path(OUTPUT_DIR, "hbsae_results.csv"), row.names = FALSE)
cat("\nSaved:", file.path(OUTPUT_DIR, "hbsae_results.csv"), "\n")
