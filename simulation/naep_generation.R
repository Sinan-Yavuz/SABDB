# Student-level NAEP-style dataset generation utilities
# -----------------------------------------------------
# Provides a single entry point `generate_student_population()` that
# 1) loads NDE and CCD inputs,
# 2) simulates joint demographics for each student, and
# 3) generates math achievement scores aligned to NDE targets.
# The function returns a list with the simulated student data and the
# cleaned NDE table so downstream QC scripts can reuse the metadata.

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
})

# ------------------------------
# File I/O helpers
# ------------------------------
load_inputs <- function(nde_path, ccd_path) {
  nde <- read.csv(nde_path, stringsAsFactors = FALSE) %>%
    mutate(State = trimws(as.character(State)))

  ccd <- read.csv(ccd_path, stringsAsFactors = FALSE) %>%
    mutate(State = trimws(as.character(State)))

  list(nde = nde, ccd = ccd)
}

# ------------------------------
# Shared utilities
# ------------------------------
safe_qnorm <- function(p) {
  if (any(p <= 0 | p >= 100)) {
    p <- pmax(pmin(p, 99.999), 0.001)
  }
  stats::qnorm(p / 100)
}

# ------------------------------
# Demographic assignment
# ------------------------------
assign_joint_demographics <- function(group_df, nde_row) {
  n <- nrow(group_df)
  state <- unique(group_df$State)
  if (length(state) != 1) {
    stop("assign_joint_demographics expects a single state per group")
  }
  state <- state[[1]]
  race <- unique(group_df$Race)
  if (length(race) != 1) {
    stop("assign_joint_demographics expects a single race per group")
  }
  race_label_map <- c(
    "White" = "White",
    "Black" = "Black",
    "Hispanic" = "Hispanic",
    "Asian" = "Asian",
    "AIAN" = "AIAN",
    "HPI" = "HPI",
    "TwoRaces" = "TwoRaces"
  )
  if (!race %in% names(race_label_map)) {
    warning("Unknown race label: ", race)
    return(tibble(ELL = rep(NA_character_, n),
                  NSLP = NA_character_,
                  IEP = NA_character_,
                  PARED = NA_character_))
  }
  race_suffix <- race_label_map[[race]]

  ell_col <- paste0("ELL_", race_suffix, "_per")
  no_ell_col <- paste0("No_ELL_", race_suffix, "_per")
  nslp_cols <- paste0(c("NSLP_El_Per_", "NSLP_NotEl_Per_", "NSLP_NoInf_Per_"), race_suffix)

  required_cols <- c(ell_col, no_ell_col, nslp_cols)
  missing_cols <- setdiff(required_cols, colnames(nde_row))
  if (length(missing_cols) > 0) {
    warning("Missing columns in NDE for state: ", state, ", race: ", race)
    return(tibble(ELL = rep(NA_character_, n),
                  NSLP = NA_character_,
                  IEP = NA_character_,
                  PARED = NA_character_))
  }

  # ---- ELL ----
  p_ell <- as.numeric(nde_row[[ell_col]])
  p_ell <- pmax(p_ell, 0.001)
  n_ell_yes <- round(n * (p_ell / 100))
  n_ell_no <- n - n_ell_yes
  ell <- c(rep("Yes", n_ell_yes), rep("No", n_ell_no))
  if (length(ell)) {
    ell <- sample(ell)
  }

  # ---- NSLP ----
  nslp_raw <- as.numeric(nde_row[1, nslp_cols])
  nslp_raw[is.na(nslp_raw)] <- 0
  if (sum(nslp_raw) == 0) {
    warning("All NSLP values are 0 for state: ", state)
    return(tibble(ELL = rep(NA_character_, n),
                  NSLP = NA_character_,
                  IEP = NA_character_,
                  PARED = NA_character_))
  }
  nslp_probs <- pmax(nslp_raw, 0.001)
  nslp_probs <- nslp_probs / sum(nslp_probs)
  nslp_counts <- round(n * nslp_probs)
  diff <- n - sum(nslp_counts)
  if (diff != 0) {
    idx <- which.max(nslp_probs)
    nslp_counts[idx] <- nslp_counts[idx] + diff
  }
  nslp <- rep(c("Eligible", "NotEligible", "InfoNA"), times = nslp_counts)
  if (length(nslp)) {
    nslp <- sample(nslp)
  }

  # ---- IEP ----
  iep_col_race <- paste0("IEP_", race_suffix, "_per")
  iep_col_overall <- intersect(c("IEP_Yes_Per", "IEP_Per"), names(nde_row))
  iep_target <- NA_real_
  if (iep_col_race %in% names(nde_row)) {
    iep_target <- as.numeric(nde_row[[iep_col_race]])
  } else if (length(iep_col_overall)) {
    iep_target <- as.numeric(nde_row[[iep_col_overall[1]]])
  }

  if (!is.na(iep_target)) {
    iep_target <- pmax(iep_target, 0.001)
    n_iep_yes <- round(n * (iep_target / 100))
    n_iep_no <- n - n_iep_yes
    iep <- c(rep("Yes", n_iep_yes), rep("No", n_iep_no))
    if (length(iep)) {
      iep <- sample(iep)
    }
  } else {
    target_overall <- 12 / 100
    x_nslp <- as.numeric(nslp == "Eligible")
    x_ell <- as.numeric(ell == "Yes")
    b1 <- 0.8
    b2 <- 0.6
    f_obj <- function(a) {
      p <- stats::plogis(a + b1 * x_nslp + b2 * x_ell)
      mean(p) - target_overall
    }
    a_hat <- tryCatch(uniroot(f_obj, interval = c(-6, 6))$root,
                      error = function(e) stats::qlogis(target_overall))
    p_hat <- stats::plogis(a_hat + b1 * x_nslp + b2 * x_ell)
    iep <- ifelse(stats::runif(n) < p_hat, "Yes", "No")
  }

  # ---- PARED ----
  pared_cols <- c("PARED_LessHS_Per", "PARED_HS_Per", "PARED_SomeCol_Per",
                  "PARED_ColGrad_Per", "PARED_Unk_Per")
  if (!all(pared_cols %in% names(nde_row))) {
    warning("Missing PARED columns for state: ", state)
    return(tibble(ELL = rep(NA_character_, n),
                  NSLP = NA_character_,
                  IEP = NA_character_,
                  PARED = NA_character_))
  }
  pared_probs <- as.numeric(nde_row[1, pared_cols]) / 100
  pared_probs[is.na(pared_probs)] <- 0
  if (sum(pared_probs) == 0) {
    warning("All PARED probabilities are zero for state: ", state)
    return(tibble(ELL = rep(NA_character_, n),
                  NSLP = NA_character_,
                  IEP = NA_character_,
                  PARED = NA_character_))
  }
  pared_probs <- pared_probs / sum(pared_probs)
  pared_cuts <- safe_qnorm(cumsum(pared_probs[-length(pared_probs)]) * 100)
  if (length(pared_cuts) != 4 || any(diff(pared_cuts) <= 0)) {
    warning("Non-increasing or invalid PARED cutpoints for state: ", state)
    return(tibble(ELL = rep(NA_character_, n),
                  NSLP = NA_character_,
                  IEP = NA_character_,
                  PARED = NA_character_))
  }
  Z <- MASS::mvrnorm(n = n, mu = rep(0, 3), Sigma = diag(3))
  pared <- cut(Z[, 3], breaks = c(-Inf, pared_cuts, Inf),
               labels = c("LessHS", "HS", "SomeCol", "ColGrad", "Unknown"))

  tibble(ELL = ell, NSLP = nslp, IEP = iep, PARED = pared)
}

simulate_joint_demographics <- function(ccd, nde) {
  ccd %>%
    group_by(State, Race) %>%
    group_split() %>%
    map_dfr(function(group_df) {
      state <- unique(group_df$State)
      race <- unique(group_df$Race)
      nde_row <- nde %>% filter(State == state)
      if (nrow(nde_row) != 1) {
        warning("Missing or non-unique NDE row for state ", state, " (race ", race, ")")
        out_demo <- tibble(ELL = rep(NA_character_, nrow(group_df)),
                           NSLP = NA_character_,
                           IEP = NA_character_,
                           PARED = NA_character_)
      } else {
        out_demo <- assign_joint_demographics(group_df, nde_row)
      }
      bind_cols(group_df, out_demo)
    })
}

# ------------------------------
# Math score generation
# ------------------------------
default_score_config <- function() {
  list(
    target_sd = 40,
    score_min = 0,
    score_max = 500,
    icc_state = 0.15,
    icc_school = 0.18,
    beta = list(
      intercept   = 301.6,
      female      = -4.3,
      race_black  = -23.8,
      race_hisp   =  -9.6,
      race_asian  =   8.0,
      race_aian   = -10.0,
      race_hpi    =  -4.0,
      race_two    =  -3.0,
      ell_yes     = -12.0,
      nslp_elig   = -18.0,
      iep_yes     = -20.0,
      pared_less  = -10.0,
      pared_hs    =  -6.0,
      pared_some  =  -3.0
    ),
    groups_to_force = c("R_Asian", "R_Black", "R_Hisp", "R_AIAN",
                        "R_HPI", "R_Two", "IEP_Y", "ELL_Y", "NSLP_E")
  )
}

mk_ind <- function(x, level) as.numeric(x == level)

add_indicator_columns <- function(df) {
  df %>%
    mutate(
      Female   = mk_ind(Gender, "Female"),
      R_Black  = mk_ind(Race, "Black"),
      R_Hisp   = mk_ind(Race, "Hispanic"),
      R_Asian  = mk_ind(Race, "Asian"),
      R_AIAN   = mk_ind(Race, "AIAN"),
      R_HPI    = mk_ind(Race, "HPI"),
      R_Two    = mk_ind(Race, "TwoRaces"),
      ELL_Y    = mk_ind(ELL, "Yes"),
      NSLP_E   = mk_ind(NSLP, "Eligible"),
      IEP_Y    = mk_ind(IEP, "Yes"),
      P_LessHS = mk_ind(PARED, "LessHS"),
      P_HS     = mk_ind(PARED, "HS"),
      P_SomeCol= mk_ind(PARED, "SomeCol")
    )
}

compute_math_scores <- function(student_df, nde, config = default_score_config()) {
  beta <- config$beta
  v_total <- config$target_sd^2
  sd_state <- sqrt(config$icc_state * v_total)
  sd_school <- sqrt(config$icc_school * v_total)
  sd_resid <- sqrt((1 - config$icc_state - config$icc_school) * v_total)

  score_df <- add_indicator_columns(student_df) %>%
    mutate(row_id = seq_len(n()),
           State = as.character(State),
           NCESSCH = as.character(NCESSCH))

  linpred <- with(score_df,
                  beta$intercept +
                    beta$female    * Female +
                    beta$race_black* R_Black +
                    beta$race_hisp * R_Hisp +
                    beta$race_asian* R_Asian +
                    beta$race_aian * R_AIAN +
                    beta$race_hpi  * R_HPI +
                    beta$race_two  * R_Two +
                    beta$ell_yes   * ELL_Y +
                    beta$nslp_elig * NSLP_E +
                    beta$iep_yes   * IEP_Y +
                    beta$pared_less* P_LessHS +
                    beta$pared_hs  * P_HS +
                    beta$pared_some* P_SomeCol)

  state_levels <- unique(score_df$State)
  school_levels <- unique(score_df$NCESSCH)
  u_state <- stats::rnorm(length(state_levels), 0, sd_state)
  names(u_state) <- state_levels
  u_school <- stats::rnorm(length(school_levels), 0, sd_school)
  names(u_school) <- school_levels

  re_state <- u_state[score_df$State]
  re_school <- u_school[score_df$NCESSCH]
  eps <- stats::rnorm(nrow(score_df), 0, sd_resid)

  score_raw <- linpred + re_state + re_school + eps

  state_targets <- setNames(nde$Average, nde$State)
  state_means_sim <- tapply(score_raw, score_df$State, mean)
  state_shift <- state_targets[names(state_means_sim)] - state_means_sim
  state_shift[is.na(state_shift)] <- 0
  score_shifted <- score_raw + state_shift[score_df$State]

  align_this <- function(state_vec, values, group_indicator, targets) {
    out <- values
    lambda <- 5
    for (st in unique(state_vec)) {
      idx <- which(state_vec == st)
      if (!length(idx)) next
      g <- as.numeric(group_indicator[idx] == 1)
      tgt <- targets[st]
      if (is.na(tgt) || sum(g) == 0) next
      cur <- mean(out[idx][g == 1])
      if (!is.finite(cur)) next
      delta <- (tgt - cur) / (1 + lambda / max(1, sum(g)))
      out[idx] <- out[idx] + delta * g
    }
    out
  }

  iep_targets <- setNames(nde$IEP_Yes_Mean, nde$State)
  ell_targets <- setNames(nde$ELL_Yes_Mean, nde$State)
  nslp_targets <- setNames(nde$NSLP_Elig_Mean, nde$State)

  score_aligned <- score_shifted
  score_aligned <- align_this(score_df$State, score_aligned, score_df$IEP_Y, iep_targets)
  score_aligned <- align_this(score_df$State, score_aligned, score_df$ELL_Y, ell_targets)
  score_aligned <- align_this(score_df$State, score_aligned, score_df$NSLP_E, nslp_targets)

  t_state <- setNames(nde$Average, nde$State)
  extract_target <- function(column) {
    if (!(column %in% names(nde))) return(NULL)
    setNames(nde[[column]], nde$State)
  }
  t_race <- list(
    R_White = extract_target("White_Mean"),
    R_Black = extract_target("Black_Mean"),
    R_Hisp  = extract_target("Hispanic_Mean"),
    R_Asian = extract_target("Asian_Mean"),
    R_AIAN  = extract_target("AIAN_Mean"),
    R_HPI   = extract_target("HPI_Mean"),
    R_Two   = extract_target("TwoRaces_Mean")
  )
  t_race <- t_race[!vapply(t_race, is.null, logical(1))]
  t_prog <- list(
    ELL_Y  = ell_targets,
    NSLP_E = nslp_targets,
    IEP_Y  = iep_targets
  )

  hard_force_align <- function(df_state, groups_to_force, target_state_mean, state_name,
                               t_race, t_prog, max_iter = 25, tol = 1e-3) {
    y <- df_state$math_score
    get_target <- function(group_name) {
      if (!is.null(t_race[[group_name]]) && !is.na(t_race[[group_name]][state_name])) {
        return(t_race[[group_name]][state_name])
      }
      if (!is.null(t_prog[[group_name]]) && !is.na(t_prog[[group_name]][state_name])) {
        return(t_prog[[group_name]][state_name])
      }
      NA_real_
    }
    for (iter in seq_len(max_iter)) {
      max_gap <- 0
      for (g in groups_to_force) {
        if (!(g %in% names(df_state))) next
        idx <- which(df_state[[g]] == 1)
        if (!length(idx)) next
        tgt <- get_target(g)
        if (is.na(tgt)) next
        cur <- mean(y[idx])
        gap <- tgt - cur
        max_gap <- max(max_gap, abs(gap))
        y[idx] <- y[idx] + gap
        y <- y + (target_state_mean - mean(y))
      }
      if (max_gap < tol) break
    }
    df_state$math_score <- y
    df_state
  }

  working_df <- mutate(score_df, math_score = score_aligned)
  working_df <- working_df %>%
    group_by(State) %>%
    group_modify(~ {
      st <- as.character(.y$State[[1]])
      target_mean <- t_state[[st]]
      if (is.na(target_mean)) target_mean <- mean(.x$math_score, na.rm = TRUE)
      hard_force_align(as.data.frame(.x), config$groups_to_force, target_mean, st,
                       t_race = t_race, t_prog = t_prog)
    }) %>%
    ungroup()

  mu_all <- mean(working_df$math_score)
  sd_all <- stats::sd(working_df$math_score)
  rescaled <- (working_df$math_score - mu_all) * (config$target_sd / sd_all) + mu_all
  rescaled <- pmin(pmax(rescaled, config$score_min), config$score_max)

  working_df$math_score <- rescaled
  working_df <- working_df %>%
    group_by(State) %>%
    group_modify(~ {
      st <- as.character(.y$State[[1]])
      target_mean <- t_state[[st]]
      if (is.na(target_mean)) target_mean <- mean(.x$math_score, na.rm = TRUE)
      .x$math_score <- .x$math_score + (target_mean - mean(.x$math_score, na.rm = TRUE))
      .x
    }) %>%
    ungroup() %>%
    arrange(row_id)

  working_df$math_score
}

add_math_scores <- function(student_df, nde, config = default_score_config()) {
  scores <- compute_math_scores(student_df, nde, config)
  student_df$math_score <- scores
  student_df
}

# ------------------------------
# Public entry point
# ------------------------------
generate_student_population <- function(nde_path, ccd_path,
                                         seed = 20250701,
                                         save_path = NULL,
                                         config = default_score_config()) {
  set.seed(seed)
  inputs <- load_inputs(nde_path, ccd_path)
  simulated <- simulate_joint_demographics(inputs$ccd, inputs$nde)
  with_scores <- add_math_scores(simulated, inputs$nde, config)
  if (!is.null(save_path)) {
    write.csv(with_scores, save_path, row.names = FALSE)
  }
  list(data = with_scores, nde = inputs$nde)
}
