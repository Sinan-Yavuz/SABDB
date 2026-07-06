# =============================================================================
# NAEP 2019 Grade 8 Mathematics - Area-Level SABDB: Data Preparation
# =============================================================================
# Prepares the state-level dataset used in the area-level SABDB analysis.
#
# Data sources (publicly available from the NAEP Data Explorer):
#   1. State-level mean mathematics scores for White and Black students
#      (2019 Grade 8 Mathematics assessment).
#   2. State-level percentages of students eligible for the National School
#      Lunch Program (NSLP) and identified as English Language Learners (ELL),
#      used as auxiliary covariates.
#
# Target domain: Black students in Georgia (2019 Grade 8 Mathematics).
# True population mean (full-sample NDE value): 263.6628.
#
# In each of 100 replications, the Georgia Black direct estimate is replaced
# with the mean of a random sample of 43 students from the full Georgia
# Black student pool, representing the typical small-sample scenario for
# subgroups that fall below the NAEP reporting threshold of 62.
# =============================================================================

library(dplyr)
library(readr)

# --- Configuration ---
OUTPUT_DIR    <- "outputs_area_naep"
TARGET_STATE  <- "Georgia"
TARGET_MEAN   <- 263.6628   # NDE 2019 Grade 8 Math, Black students in Georgia
SAMPLE_SIZE   <- 43         # median N for suppressed Black-subgroup cells
N_REPS        <- 100        # replications
SET_SEED      <- 20260429

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

# --- Load state-level NAEP direct estimates and auxiliary covariates ---
# NSL_pct_2019_2017.csv contains, for each state and year, the mean NAEP
# Grade 8 Math scores for White and Black students along with the NSLP
# eligibility percentage and the ELL percentage. All values are obtained
# from the publicly available NAEP Data Explorer.
state.dat <- read_csv("data/NSL_pct_2019_2017.csv", show_col_types = FALSE) %>%
  filter(year == 2019) %>%
  filter(State != "D.C.") %>%
  select(State, year, White, Black, NSLP_pct, ELL_pct)

cat("Number of states in analysis:", nrow(state.dat), "\n")
cat("Target state:", TARGET_STATE, "\n")
cat("True mean for target:", TARGET_MEAN, "\n\n")

# --- Simulate 100 replications of Georgia sample means ---
# Each replication draws n=43 student scores from a Normal distribution
# with mean = TARGET_MEAN and SD equal to the NAEP-reported within-state
# SD for Black students in Georgia (approximately 40 on the NAEP 0-500
# scale). The sample mean is then used as the noisy direct estimate for
# Georgia in that replication.
set.seed(SET_SEED)
GA_STUDENT_SD <- 40    # approximate NAEP Grade 8 Math within-state SD

smean <- data.frame(
  rep   = seq_len(N_REPS),
  smean = replicate(N_REPS,
                    mean(rnorm(SAMPLE_SIZE,
                               mean = TARGET_MEAN,
                               sd   = GA_STUDENT_SD)))
)

cat("Simulated Georgia sample means across", N_REPS, "replications:\n")
cat("  Mean:",  round(mean(smean$smean), 2), "\n")
cat("  SD:  ",  round(sd(smean$smean),   2), "\n")
cat("  Min: ",  round(min(smean$smean),  2), "\n")
cat("  Max: ",  round(max(smean$smean),  2), "\n\n")

# --- Save prepared objects ---
saveRDS(state.dat, file.path(OUTPUT_DIR, "state_data.rds"))
saveRDS(smean,     file.path(OUTPUT_DIR, "ga_replications.rds"))

cat("Saved:\n")
cat("  ", file.path(OUTPUT_DIR, "state_data.rds"),      "\n")
cat("  ", file.path(OUTPUT_DIR, "ga_replications.rds"), "\n")
