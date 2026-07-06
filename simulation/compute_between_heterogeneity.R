# ======= Between-State Heterogeneity Scoring and State Selection =======
# Computes a composite heterogeneity score for each state based on three
# components: (i) weighted Euclidean distance on subgroup means,
# (ii) weighted Euclidean distance on subgroup gaps, and
# (iii) Jensen-Shannon divergence on subgroup composition.
# States are ranked by H_between and the 10 lowest (homogeneous) and
# 10 highest (heterogeneous) scoring states are selected.
# =======================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr)
})

OUT_DIR   <- "outputs_sabdb_prep"
RACE_REF  <- "White"
SET_SIZE  <- 10   # size of homo/hetero sets
A_MIN_STUDENT <- 62L
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# --- Jensen-Shannon divergence ---
jsd <- function(p, q, eps=1e-12){
  p <- p + eps; q <- q + eps
  p <- p/sum(p); q <- q/sum(q)
  m <- 0.5*(p+q)
  kl <- function(a,b) sum(a*log(a/b))
  0.5*kl(p, m) + 0.5*kl(q, m)
}

# --- between-state heterogeneity (deterministic) ---
compute_between_heterogeneity <- function(pop, race_ref="White"){
  pop <- pop %>% filter(!is.na(State), !is.na(Race), !is.na(math_score))
  races_all <- sort(unique(pop$Race))
  if(!(race_ref %in% races_all)) stop("race_ref not found in Race")
  pop <- pop %>% mutate(Race = factor(Race, levels = races_all))

  st_race <- pop %>%
    group_by(State, Race) %>%
    summarise(mu = mean(math_score), n = n(), .groups="drop") %>%
    tidyr::complete(State, Race = factor(races_all, levels = races_all),
                    fill = list(mu = NA_real_, n = 0L)) %>%
    group_by(State) %>% mutate(p = n / sum(n)) %>% ungroup()

  nat_race <- st_race %>%
    group_by(Race) %>%
    summarise(mu_nat = if (sum(n) > 0) weighted.mean(mu, n, na.rm = TRUE) else NA_real_,
              p_nat  = sum(n) / sum(st_race$n), .groups="drop")

  # (1) means distance
  D_means <- st_race %>% left_join(nat_race, by="Race") %>%
    filter(p_nat > 0, !is.na(mu_nat), !is.na(mu)) %>%
    mutate(diff2 = p_nat * (mu - mu_nat)^2) %>%
    group_by(State) %>%
    summarise(D_means = sqrt(sum(diff2)), .groups="drop")

  # (2) gaps distance
  wide <- st_race %>% select(State, Race, mu) %>%
    tidyr::pivot_wider(names_from=Race, values_from=mu)
  has_ref <- wide %>% filter(!is.na(.data[[race_ref]])) %>% pull(State)
  gaps_long <- wide %>%
    filter(State %in% has_ref) %>%
    tidyr::pivot_longer(-State, names_to="Race", values_to="mu") %>%
    filter(Race != race_ref) %>%
    mutate(gap = mu - wide[[race_ref]][match(State, wide$State)])

  nat_gaps <- st_race %>%
    filter(Race != race_ref) %>%
    left_join(st_race %>% filter(Race == race_ref) %>%
                select(State, mu_white = mu), by="State") %>%
    filter(!is.na(mu), !is.na(mu_white)) %>%
    mutate(gap = mu - mu_white) %>%
    group_by(Race) %>%
    summarise(gap_nat = weighted.mean(gap, n, na.rm=TRUE),
              .groups="drop") %>%
    left_join(nat_race %>% filter(Race != race_ref) %>% select(Race, p_nat), by="Race") %>%
    mutate(w = ifelse(!is.na(p_nat) & p_nat > 0, p_nat, 0))

  D_gaps <- gaps_long %>%
    left_join(nat_gaps %>% select(Race, gap_nat, w), by="Race") %>%
    filter(!is.na(gap_nat), w > 0, !is.na(gap)) %>%
    mutate(diff2 = w * (gap - gap_nat)^2) %>%
    group_by(State) %>%
    summarise(D_gaps = sqrt(sum(diff2)), .groups="drop")

  # (3) composition divergence (Jensen-Shannon)
  comp_tbl <- st_race %>% select(State, Race, p) %>%
    left_join(nat_race %>% select(Race, p_nat), by="Race") %>% arrange(State, Race)
  D_comp <- comp_tbl %>% group_by(State) %>%
    summarise(D_comp = jsd(p, p_nat), .groups="drop")

  # Combine, z-scores, composite
  all_states <- st_race %>% distinct(State)
  out <- all_states %>%
    left_join(D_means, by="State") %>%
    left_join(D_gaps,  by="State") %>%
    left_join(D_comp,  by="State") %>%
    mutate(across(c(D_means,D_gaps,D_comp), ~replace_na(., 0)),
           z_means = as.numeric(scale(D_means)),
           z_gaps  = as.numeric(scale(D_gaps)),
           z_comp  = as.numeric(scale(D_comp)),
           H_between = z_means + z_gaps + z_comp) %>%
    arrange(H_between)
  out
}

# --- State selection ---
select_state_sets <- function(pop, out_dir=OUT_DIR, race_ref=RACE_REF, set_size=SET_SIZE){
  ranking <- compute_between_heterogeneity(pop, race_ref=race_ref)

  # Feasibility: require all race cells to have >= 62 students
  feasibility <- pop %>%
    count(State, NCESSCH, Race, name = "n_school") %>%
    group_by(State, Race) %>%
    summarise(N_sk = sum(n_school), .groups = "drop") %>%
    group_by(State) %>%
    mutate(N_s = sum(N_sk)) %>%
    ungroup() %>%
    mutate(ok_N = N_sk >= A_MIN_STUDENT)

  states_ok <- feasibility %>%
    group_by(State) %>%
    summarise(all_ok = all(ok_N), .groups = "drop") %>%
    filter(all_ok) %>%
    pull(State) %>%
    as.character()

  ranking <- ranking %>%
    mutate(feasible = State %in% states_ok)

  ranking_feasible <- ranking %>% filter(feasible)

  # Select 10 lowest (homogeneous) and 10 highest (heterogeneous)
  homo10  <- ranking_feasible %>% arrange(H_between) %>% head(set_size) %>% pull(State)
  hetero10 <- ranking_feasible %>% arrange(desc(H_between)) %>% head(set_size) %>% pull(State)

  # Tag sets
  state_ranking <- ranking %>%
    mutate(set = case_when(
      State %in% homo10   ~ "homo",
      State %in% hetero10 ~ "hetero",
      TRUE                ~ "none"
    ))
  readr::write_csv(state_ranking, file.path(out_dir, "state_ranking.csv"))

  invisible(list(state_ranking=state_ranking, hetero10=hetero10, homo10=homo10))
}

# ---- RUN ----
base_dir <- "path/to/SABDB_simulation_study"
naep_dir <- file.path(base_dir, "FullPopulation_NAEP")

population <- read.csv(file.path(naep_dir, "SimData_finalversion.csv"), stringsAsFactors = FALSE) %>%
  as_tibble()
res <- select_state_sets(population)
# File written: outputs_sabdb_prep/state_ranking.csv
save(res, file = paste0(base_dir, "/prepare_selection.Rdata"))
