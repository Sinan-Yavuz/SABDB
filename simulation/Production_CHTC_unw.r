# ---------------------------------------------------------------------------
# Libraries
# ---------------------------------------------------------------------------

k <- as.integer(commandArgs(T)[[1]])    # 1-100
r <- as.integer(commandArgs(T)[[2]])    # 1-2

library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(brms)
library(rstan)
select <- dplyr::select

# ---------------------------------------------------------------------------
# Setup
# ---------------------------------------------------------------------------

n_schools_per_state <- 30
n_students_per_school <- 30

population <- read.csv("SimData_finalversion.csv", stringsAsFactors = FALSE) %>%
  as_tibble()

load("prepare_selection.Rdata")
state_sets <- list(
  heterogeneous = unique(res$hetero10),
  homogeneous = unique(res$homo10)
)

race_levels <- c("AIAN", "Asian", "Black", "HPI", "Hispanic", "TwoRaces", "White")

population <- population %>%
  mutate(
    state = factor(State),
    school = factor(NCESSCH),
    subgroup = factor(Race, levels = race_levels),
    outcome = math_score,
    domain_id = interaction(state, subgroup, sep = "::", drop = TRUE)
  ) %>%
  mutate(domain_id = as.character(domain_id)) %>%
  select(state, school, subgroup, outcome, domain_id)

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
draw_sample <- function(pop_df, states, n_schools, n_students, seed) {
  # --- Step 1: Calculate true population totals for post-stratification ---
  # These are the target counts our final weights should match.
  population_counts <- pop_df %>%
    filter(state %in% states) %>%
    count(state, subgroup, name = "pop_total")
  
  # --- Step 2 & 3: Draw the sample and apply post-stratification ---
  set.seed(seed)
  pop_df %>%
    filter(state %in% states) %>%
    group_by(state) %>%
    group_modify(~ {
      # --- Stage 1: School Sampling ---
      schools <- unique(.x$school)
      total_schools <- length(schools)
      take_schools <- min(total_schools, n_schools)
      sampled_schools <- sample(schools, take_schools)
      
      # Inverse probability of school selection
      school_weight <- total_schools / take_schools
      
      .x %>%
        filter(school %in% sampled_schools) %>%
        group_by(school) %>%
        group_modify(~ {
          # --- Stage 2: Student Sampling ---
          total_students <- nrow(.x)
          take_students <- min(n_students, total_students)
          
          # Inverse probability of student selection within the school
          student_weight <- total_students / take_students
          
          .x %>%
            slice_sample(n = take_students) %>%
            mutate(student_weight = student_weight)
        }) %>%
        ungroup() %>%
        mutate(school_weight = school_weight)
    }) %>%
    ungroup() %>%
    # --- Create the initial design weight ---
    mutate(
      design_weight = school_weight * student_weight
    ) %>%
    # --- Calculate the adjustment factor ---
    group_by(state, subgroup) %>%
    mutate(
      # Sum of design weights for each subgroup in the sample
      sample_weighted_total = sum(design_weight)
    ) %>%
    ungroup() %>%
    left_join(population_counts, by = c("state", "subgroup")) %>%
    mutate(
      # Adjustment Factor = (True Population Total / Weighted Sample Total)
      adjustment_factor = if_else(sample_weighted_total > 0, pop_total / sample_weighted_total, 0),
      
      # Final Post-Stratified Weight
      w = design_weight * adjustment_factor,
      
      domain_id = interaction(state, subgroup, sep = "::", drop = TRUE) %>% as.character()
    ) %>%
    # --- Final cleanup ---
    select(
      -school_weight, -student_weight, -design_weight, 
      -sample_weighted_total, -pop_total, -adjustment_factor
    )
}

summarise_draws <- function(draws) {
  tibble(
    mean = mean(draws),
    sd = sd(draws),
    low = quantile(draws, 0.025),
    high = quantile(draws, 0.975)
  )
}

fit_direct <- function(sampled) {
  sampled %>%
    group_by(domain_id, state, subgroup) %>%
    summarise(
      direct_mean = mean(outcome),
      direct_se = sd(outcome) / sqrt(n()),
      n_sample = n(),
      .groups = "drop"
    )
}

fit_sabdb <- function(sampled, domains, design = ~ subgroup, seed = 1234, iter, warmup, thin) {
  sabdb_model <- stan_model("SABDB_Sim_unw.stan")
  states <- levels(factor(sampled$state))
  state_idx <- as.integer(factor(sampled$state, levels = states))
  X <- model.matrix(design, sampled)
  stan_data <- list(
    N = nrow(sampled),
    S = length(states),
    K = ncol(X),
    NN = tabulate(state_idx, nbins = length(states)),
    X = X,
    y = sampled$outcome,
    state = state_idx,
    # w = sampled$w,
    nu1 = 1,
    nu2 = 1
  )
  fit <- sampling(sabdb_model, stan_data, refresh = 0, chains = 4, iter = iter, warmup = warmup, thin = thin,
                  control = list(adapt_delta = 0.95, max_treedepth = 15), seed = seed, cores = 4)
  beta <- rstan::extract(fit)$beta
  domain_tbl <- domains %>%
    mutate(
      state_factor = factor(state, levels = states),
      subgroup_factor = factor(subgroup, levels = levels(sampled$subgroup))
    )
  domain_X <- model.matrix(design, domain_tbl)
  sabdb_draws <- map(seq_len(nrow(domain_X)), function(i) {
    s <- as.integer(domain_tbl$state_factor[i])
    beta_s <- beta[, s, ]
    if (is.vector(beta_s)) {
      beta_s <- matrix(beta_s, ncol = length(domain_X[i, ]))
    }
    as.vector(beta_s %*% domain_X[i, ])
  })
  sabdb_draws <- do.call(cbind, sabdb_draws)
  summary <- tibble(domain_id = domains$domain_id) %>%
    mutate(
      sabdb_mean = colMeans(sabdb_draws),
      sabdb_sd = apply(sabdb_draws, 2, sd),
      sabdb_low = apply(sabdb_draws, 2, quantile, probs = 0.025),
      sabdb_high = apply(sabdb_draws, 2, quantile, probs = 0.975)
    )
  list(summary = summary, draws = sabdb_draws, fit = fit)
}

fit_brms <- function(sampled, chains = 4, iter = 4000, warmup = 2000, thin = 10) {
  fit <- brm(
    formula = outcome ~  1 + subgroup + (1 | state),
    data = sampled,
    family = gaussian(),
    chains = chains,
    iter = iter,
    thin = thin,
    warmup = warmup,
    cores = 4,
    seed = 1234
  )
  # Get posterior predictions for sampled observations
  preds <- posterior_epred(fit)
  # Get unique domains in the sample
  domains <- unique(sampled$domain_id)
  # Compute domain-level summaries
  hb_tab <- map_dfr(domains, function(dom) {
    # Find all observations in this domain
    idx <- which(sampled$domain_id == dom)
    # Average predictions within domain for each posterior draw
    draws <- rowMeans(preds[, idx, drop = FALSE])
    # Compute summary statistics directly
    tibble(
      domain_id = dom,
      hb_mean = mean(draws),
      hb_sd = sd(draws),
      hb_low = quantile(draws, probs = 0.025),
      hb_high = quantile(draws, probs = 0.975)
    )
  })
  
  list(summary = hb_tab, fit = fit)
}

# ---------------------------------------------------------------------------
# Main comparison
# ---------------------------------------------------------------------------

compare_models <- function(state_type = c("heterogeneous", "homogeneous"),
                           n_schools = n_schools_per_state,
                           n_students = n_students_per_school,
                           seed,
                           iter = 4000,
                           warmup = 2000,
                           thin = 10) {
  state_type <- match.arg(state_type)
  states <- state_sets[[state_type]]
  sampled <- draw_sample(population, states, n_schools, n_students, seed)
  population_subset <- population %>% filter(state %in% states)
  domains <- population_subset %>%
    distinct(domain_id, state, subgroup)
  
  truth <- population_subset %>%
    group_by(domain_id, state, subgroup) %>%
    summarise(true_mean = mean(outcome), .groups = "drop")
  
  cat("Sampling is completed\n")
  direct <- fit_direct(sampled)
  cat("Running SABDB\n")
  sabdb_start <- Sys.time()
  sabdb <- fit_sabdb(sampled, domains, seed = seed, iter = iter, warmup = warmup, thin = thin)
  sabdb_time <- Sys.time() - sabdb_start
  cat("SABDB completed in", round(sabdb_time, 2), attr(sabdb_time, "units"), "\n")
  cat("Running HBSAE\n")
  hb_start <- Sys.time()
  hb <- fit_brms(sampled, chains = 4, iter = iter, warmup = warmup, thin = thin)
  hb_time <- Sys.time() - hb_start
  cat("HBSAE completed in", round(hb_time, 2), attr(hb_time, "units"), "\n")
  
  comparison <- domains %>%
    left_join(truth, by = c("domain_id", "state", "subgroup")) %>%
    left_join(direct, by = c("domain_id", "state", "subgroup")) %>%
    left_join(hb$summary, by = "domain_id") %>%
    left_join(sabdb$summary, by = "domain_id") %>%
    mutate(
      direct_bias = direct_mean - true_mean,
      hb_bias = hb_mean - true_mean,
      sabdb_bias = sabdb_mean - true_mean
    )
  
  rmse <- comparison %>%
    summarise(
      direct = sqrt(mean(direct_bias^2, na.rm = TRUE)),
      hb = sqrt(mean(hb_bias^2, na.rm = TRUE)),
      sabdb = sqrt(mean(sabdb_bias^2, na.rm = TRUE))
    )
  
  list(
    state_type = state_type,
    sampled = sampled,
    tables = list(
      truth = truth,
      direct = direct,
      hb = hb$summary,
      sabdb = sabdb$summary,
      comparison = comparison,
      rmse = rmse
    ),
    fits = list(
      sabdb = sabdb$fit,
      hb = hb$fit
    ),
    sabdb_draws = sabdb$draws
  )
}

names(state_sets)

results <- compare_models(names(state_sets)[r], seed = 1234+k, iter = 4000,
                          warmup = 2000,
                          thin = 10)

file_name <- paste0(names(state_sets)[r], "_results_sim_", k, ".Rdata") 

save(results, file = file_name)

