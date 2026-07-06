# =============================================================================
# PISA 2018 SABDB - PRODUCTION RUN
# =============================================================================
# Self-contained script: data prep + SABDB model + save everything
# MCMC: iter=20000, warmup=10000, thin=10, chains=4 (per BDB paper)
# Prior: IG(1, 0.001) on tau2_beta
# =============================================================================

cat("=============================================================\n")
cat("SABDB PRODUCTION RUN - Started:", format(Sys.time()), "\n")
cat("=============================================================\n\n")

library(EdSurvey)
library(dplyr)
library(tidyr)
library(purrr)
library(rstan)
library(loo)

options(mc.cores = 4)
rstan_options(auto_write = TRUE)

output_dir <- "PISA_SABDB"
pisa_path <- "path/to/EdSurveyData/PISA/2018"

# MCMC settings: 5K iter, 2.5K warmup, thin=10, 4 chains = 1000 post draws
n_iter    <- 5000
n_warmup  <- 2500
n_thin    <- 10
n_chains  <- 4
n_cores   <- 4  # all 4 chains in parallel
seed      <- 20260303

# Prior
nu1 <- 1
nu2 <- 0.001

cat("MCMC settings:\n")
cat("  iter =", n_iter, ", warmup =", n_warmup, "\n")
cat("  thin =", n_thin, ", chains =", n_chains, "\n")
cat("  Post-warmup draws per chain:", (n_iter - n_warmup) / n_thin, "\n")
cat("  Total draws:", n_chains * (n_iter - n_warmup) / n_thin, "\n")
cat("  Prior: IG(", nu1, ",", nu2, ")\n\n")

# =============================================================================
# STEP 1: DATA PREPARATION
# =============================================================================
cat("--- STEP 1: Data Preparation ---\n\n")

# Check if data already prepared
data_file <- file.path(output_dir, "pisa_full_data.rds")
if (file.exists(data_file)) {
  cat("Loading existing prepared data...\n")
  pisa <- readRDS(data_file)
  domains <- readRDS(file.path(output_dir, "pisa_full_domains.rds"))
} else {
  cat("Reading PISA 2018 via EdSurvey (all countries)...\n")
  pisa_all <- readPISA(path = pisa_path, database = "INT", countries = "*")
  n_countries <- length(pisa_all$data)
  cat("Loaded", n_countries, "countries\n\n")

  all_data <- list()
  for (i in seq_along(pisa_all$data)) {
    sdf_i <- pisa_all$data[[i]]
    tryCatch({
      d <- getData(
        data = sdf_i,
        varnames = c("cnt", "immig", "pv1math", "escs", "w_fstuwt"),
        addAttributes = FALSE,
        dropOmittedLevels = FALSE
      )
      all_data[[i]] <- d
      cat(sprintf("  [%02d] %-30s: %6d rows\n", i, sdf_i$country, nrow(d)))
    }, error = function(e) {
      cat(sprintf("  [%02d] %-30s: ERROR - %s\n", i, sdf_i$country, e$message))
    })
  }

  pisa_raw <- bind_rows(all_data)
  cat("\nTotal rows (raw):", nrow(pisa_raw), "\n")

  pisa <- pisa_raw %>%
    filter(
      immig %in% c("NATIVE", "FIRST-GENERATION", "SECOND-GENERATION"),
      !is.na(pv1math),
      !is.na(escs)
    ) %>%
    mutate(
      country = as.character(cnt),
      subgroup = factor(immig,
        levels = c("NATIVE", "FIRST-GENERATION", "SECOND-GENERATION")),
      outcome = as.numeric(pv1math),
      escs = as.numeric(escs),
      w = as.numeric(w_fstuwt),
      domain_id = paste(country, subgroup, sep = "::")
    ) %>%
    select(country, subgroup, outcome, escs, w, domain_id)

  domains <- pisa %>% distinct(domain_id, country, subgroup)

  # Save for HBSAE to reuse
  saveRDS(pisa, data_file)
  saveRDS(domains, file.path(output_dir, "pisa_full_domains.rds"))
  cat("Data saved to", data_file, "\n")
}

cat("\nData summary:\n")
cat("  Observations:", nrow(pisa), "\n")
cat("  Countries:", length(unique(pisa$country)), "\n")
cat("  Domains:", nrow(domains), "\n")

# Sample sizes
sample_sizes <- pisa %>%
  group_by(country, subgroup) %>%
  summarise(n = n(), .groups = "drop") %>%
  pivot_wider(names_from = subgroup, values_from = n, values_fill = 0)
write.csv(sample_sizes, file.path(output_dir, "full_sample_sizes.csv"),
          row.names = FALSE)

# =============================================================================
# STEP 2: DIRECT ESTIMATES
# =============================================================================
cat("\n--- STEP 2: Direct Estimates ---\n\n")

direct <- pisa %>%
  group_by(domain_id, country, subgroup) %>%
  summarise(
    n = n(),
    direct_mean = weighted.mean(outcome, w),
    direct_se = sqrt(
      sum(w^2 * (outcome - weighted.mean(outcome, w))^2) / (sum(w)^2)
    ),
    direct_mean_unwt = mean(outcome),
    direct_sd_unwt = sd(outcome),
    .groups = "drop"
  ) %>%
  mutate(
    direct_cv = direct_se / abs(direct_mean),
    direct_low = direct_mean - 1.96 * direct_se,
    direct_high = direct_mean + 1.96 * direct_se
  )

saveRDS(direct, file.path(output_dir, "full_direct.rds"))
write.csv(direct, file.path(output_dir, "full_direct.csv"), row.names = FALSE)
cat("Direct estimates saved.\n")

# =============================================================================
# STEP 3: PREPARE STAN DATA
# =============================================================================
cat("\n--- STEP 3: Preparing Stan Data ---\n\n")

countries <- sort(unique(pisa$country))
pisa$country_idx <- as.integer(factor(pisa$country, levels = countries))

X <- model.matrix(~ subgroup + escs, data = pisa)

cat("Design matrix: K =", ncol(X), "\n")
cat("Columns:", paste(colnames(X), collapse = ", "), "\n")
cat("Countries: S =", length(countries), "\n\n")

stan_data <- list(
  N = nrow(pisa),
  S = length(countries),
  K = ncol(X),
  NN = tabulate(pisa$country_idx, nbins = length(countries)),
  X = X,
  y = pisa$outcome,
  country = pisa$country_idx,
  nu1 = nu1,
  nu2 = nu2
)

# Save stan data for reproducibility
saveRDS(stan_data, file.path(output_dir, "sabdb_stan_data.rds"))
saveRDS(countries, file.path(output_dir, "country_levels.rds"))
saveRDS(colnames(X), file.path(output_dir, "design_colnames.rds"))

# =============================================================================
# STEP 4: COMPILE AND RUN SABDB
# =============================================================================
cat("--- STEP 4: Compiling SABDB ---\n\n")

sabdb_model <- stan_model(file.path(output_dir, "SABDB_PISA.stan"))
cat("Model compiled.\n\n")

cat("--- Running SABDB MCMC ---\n")
cat("Started:", format(Sys.time()), "\n\n")

start_time <- Sys.time()

fit <- sampling(
  sabdb_model,
  data = stan_data,
  iter = n_iter,
  warmup = n_warmup,
  thin = n_thin,
  chains = n_chains,
  cores = n_cores,
  seed = seed,
  refresh = 10,
  save_warmup = FALSE,
  control = list(adapt_delta = 0.95, max_treedepth = 15)
)

end_time <- Sys.time()
run_time <- difftime(end_time, start_time, units = "hours")
cat("\nSABDB completed in", round(run_time, 2), "hours\n")
cat("Finished:", format(end_time), "\n\n")

# =============================================================================
# STEP 5: DIAGNOSTICS
# =============================================================================
cat("--- STEP 5: Diagnostics ---\n\n")

# Rhat and ESS
fit_summary <- summary(fit)$summary
max_rhat <- max(fit_summary[, "Rhat"], na.rm = TRUE)
min_neff <- min(fit_summary[, "n_eff"], na.rm = TRUE)
cat("Max Rhat:", round(max_rhat, 4), "\n")
cat("Min n_eff:", round(min_neff, 0), "\n")

if (max_rhat > 1.1) {
  cat("WARNING: Some Rhat > 1.1 - convergence issues detected!\n")
  bad_rhat <- fit_summary[fit_summary[, "Rhat"] > 1.1, , drop = FALSE]
  cat("Parameters with Rhat > 1.1:\n")
  print(head(bad_rhat[order(-bad_rhat[, "Rhat"]), ], 20))
} else {
  cat("All Rhat < 1.1 - convergence looks good.\n")
}

# Divergent transitions
sampler_params <- get_sampler_params(fit, inc_warmup = FALSE)
n_divergent <- sum(sapply(sampler_params, function(x) sum(x[, "divergent__"])))
cat("Divergent transitions:", n_divergent, "\n")

# tau2 estimates
tau2_samples <- rstan::extract(fit)$tau2_beta
tau2_summary <- apply(tau2_samples, 2, function(x) {
  c(mean = mean(x), sd = sd(x),
    q025 = quantile(x, 0.025), q50 = median(x), q975 = quantile(x, 0.975))
})
colnames(tau2_summary) <- colnames(X)
cat("\ntau2_beta (between-country variance):\n")
print(round(tau2_summary, 4))

# mu_beta estimates
mu_samples <- rstan::extract(fit)$mu_beta_std
mu_summary <- apply(mu_samples, 2, function(x) {
  c(mean = mean(x), sd = sd(x),
    q025 = quantile(x, 0.025), q975 = quantile(x, 0.975))
})
colnames(mu_summary) <- colnames(X)
cat("\nmu_beta_std (global mean, standardized):\n")
print(round(mu_summary, 4))

# sigma_y
sigma_samples <- rstan::extract(fit)$sigma_y
cat("\nsigma_y:\n")
cat("  Mean:", round(mean(sigma_samples), 2), "\n")
cat("  SD:", round(sd(sigma_samples), 2), "\n")

# =============================================================================
# STEP 6: EXTRACT DOMAIN ESTIMATES
# =============================================================================
cat("\n--- STEP 6: Extracting Domain Estimates ---\n\n")

beta_samples <- rstan::extract(fit)$beta  # [draws, S, K]

domains <- domains %>%
  mutate(
    country_idx = as.integer(factor(country, levels = countries)),
    subgroup_factor = factor(subgroup, levels = levels(pisa$subgroup))
  )

domain_X <- model.matrix(~ subgroup_factor, data = domains)
domain_X <- cbind(domain_X, escs = 0)
colnames(domain_X) <- colnames(X)

# Compute posterior draws for each domain
sabdb_draws <- map(seq_len(nrow(domains)), function(i) {
  s <- domains$country_idx[i]
  beta_s <- beta_samples[, s, ]
  if (is.vector(beta_s)) beta_s <- matrix(beta_s, ncol = ncol(domain_X))
  as.vector(beta_s %*% domain_X[i, ])
})
sabdb_draws <- do.call(cbind, sabdb_draws)
colnames(sabdb_draws) <- domains$domain_id

sabdb_summary <- tibble(domain_id = domains$domain_id) %>%
  mutate(
    sabdb_mean = colMeans(sabdb_draws),
    sabdb_sd = apply(sabdb_draws, 2, sd),
    sabdb_low = apply(sabdb_draws, 2, quantile, probs = 0.025),
    sabdb_q25 = apply(sabdb_draws, 2, quantile, probs = 0.25),
    sabdb_median = apply(sabdb_draws, 2, median),
    sabdb_q75 = apply(sabdb_draws, 2, quantile, probs = 0.75),
    sabdb_high = apply(sabdb_draws, 2, quantile, probs = 0.975),
    sabdb_cv = sabdb_sd / abs(sabdb_mean)
  )

sabdb_summary <- sabdb_summary %>%
  left_join(domains %>% select(domain_id, country, subgroup), by = "domain_id")

# =============================================================================
# STEP 7: SAVE EVERYTHING (before LOO which may fail on large data)
# =============================================================================
cat("\n--- STEP 7: Saving All Results ---\n\n")

# Full Stan fit (large file)
saveRDS(fit, file.path(output_dir, "sabdb_fit_full.rds"))
cat("  Saved: sabdb_fit_full.rds\n")

# Posterior draws for domains
saveRDS(sabdb_draws, file.path(output_dir, "sabdb_domain_draws.rds"))
cat("  Saved: sabdb_domain_draws.rds\n")

# Domain summary
saveRDS(sabdb_summary, file.path(output_dir, "sabdb_summary_full.rds"))
write.csv(sabdb_summary, file.path(output_dir, "sabdb_summary_full.csv"),
          row.names = FALSE)
cat("  Saved: sabdb_summary_full.rds/.csv\n")

# Country-level beta samples (for detailed analysis)
saveRDS(beta_samples, file.path(output_dir, "sabdb_beta_samples.rds"))
cat("  Saved: sabdb_beta_samples.rds\n")

# tau2 samples
saveRDS(tau2_samples, file.path(output_dir, "sabdb_tau2_samples.rds"))
cat("  Saved: sabdb_tau2_samples.rds\n")

# Diagnostics summary
diagnostics <- list(
  max_rhat = max_rhat,
  min_neff = min_neff,
  n_divergent = n_divergent,
  tau2_summary = tau2_summary,
  mu_summary = mu_summary,
  sigma_y_mean = mean(sigma_samples),
  run_time_hours = as.numeric(run_time),
  mcmc_settings = list(
    iter = n_iter, warmup = n_warmup, thin = n_thin,
    chains = n_chains, seed = seed,
    prior = paste0("IG(", nu1, ", ", nu2, ")")
  ),
  n_obs = nrow(pisa),
  n_countries = length(countries),
  n_domains = nrow(domains),
  start_time = start_time,
  end_time = end_time
)
saveRDS(diagnostics, file.path(output_dir, "sabdb_diagnostics.rds"))
cat("  Saved: sabdb_diagnostics.rds\n")

# Save log-likelihood for later LOO comparison (skip LOO on full data - too large)
cat("  Attempting to save log_lik...\n")
tryCatch({
  saveRDS(rstan::extract(fit)$log_lik,
          file.path(output_dir, "sabdb_log_lik.rds"))
  cat("  Saved: sabdb_log_lik.rds\n")
}, error = function(e) {
  cat("  log_lik save failed (too large?):", e$message, "\n")
})

# =============================================================================
# STEP 8: LOO-IC (attempt - may fail on 574K obs)
# =============================================================================
cat("\n--- STEP 8: LOO-IC (attempting) ---\n\n")

tryCatch({
  log_lik <- rstan::extract(fit)$log_lik
  sabdb_loo <- loo(log_lik, cores = 2)
  cat("SABDB LOO-IC:", round(sabdb_loo$estimates["looic", "Estimate"], 2),
      "(SE:", round(sabdb_loo$estimates["looic", "SE"], 2), ")\n")
  cat("SABDB p_loo:", round(sabdb_loo$estimates["p_loo", "Estimate"], 2), "\n")
  print(sabdb_loo)
  saveRDS(sabdb_loo, file.path(output_dir, "sabdb_loo.rds"))
}, error = function(e) {
  cat("LOO failed:", e$message, "\n")
  cat("Run LOO separately later with more memory.\n")
})

cat("\n=============================================================\n")
cat("SABDB PRODUCTION RUN COMPLETE\n")
cat("Runtime:", round(as.numeric(run_time), 2), "hours\n")
cat("Finished:", format(Sys.time()), "\n")
cat("=============================================================\n")
