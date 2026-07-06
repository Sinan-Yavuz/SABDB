# =============================================================================
# PISA 2018 SABDB - Step 1: Data Preparation
# =============================================================================
# Reads PISA 2018 via EdSurvey, extracts variables, creates analysis-ready data
# =============================================================================

library(EdSurvey)
library(dplyr)
library(tidyr)

# --- Configuration ---
PISA_PATH <- "path/to/EdSurveyData/PISA/2018"
OUTPUT_DIR <- "PISA_SABDB"

cat("=============================================================\n")
cat("PISA 2018 SABDB - Data Preparation\n")
cat("=============================================================\n\n")

# --- Step 1: Read PISA 2018 via EdSurvey ---
cat("Reading PISA 2018 data via EdSurvey...\n")
cat("Path:", PISA_PATH, "\n\n")

pisa_all <- readPISA(path = PISA_PATH, database = "INT", countries = "*")

n_countries <- length(pisa_all$data)
cat("Loaded", n_countries, "countries\n\n")

# --- Step 2: Extract variables from all countries ---
cat("Extracting variables from all countries...\n")

all_data <- list()

for (i in seq_along(pisa_all$data)) {
  sdf_i <- pisa_all$data[[i]]
  cnt_name <- sdf_i$country
  
  tryCatch({
    d <- getData(
      data = sdf_i,
      varnames = c("cnt", "immig", "pv1math", "escs", "w_fstuwt"),
      addAttributes = FALSE,
      dropOmittedLevels = FALSE
    )
    
    all_data[[i]] <- d
    cat(sprintf("  [%02d] %-25s: %6d rows\n", i, cnt_name, nrow(d)))
    
  }, error = function(e) {
    cat(sprintf("  [%02d] %-25s: ERROR - %s\n", i, cnt_name, e$message))
  })
}

# Combine into one data frame
pisa_raw <- bind_rows(all_data)
cat("\nTotal rows (raw):", nrow(pisa_raw), "\n")

# --- Step 3: Clean and filter ---
cat("\nCleaning data...\n")

# Check immigration levels
cat("Immigration levels in raw data:\n")
print(table(pisa_raw$immig, useNA = "always"))

# Filter to valid subgroups and non-missing outcome/covariate
pisa_clean <- pisa_raw %>%
  filter(
    immig %in% c("NATIVE", "FIRST-GENERATION", "SECOND-GENERATION"),
    !is.na(pv1math),
    !is.na(escs)
  ) %>%
  mutate(
    country = as.character(cnt),
    subgroup = factor(immig, levels = c("NATIVE", "FIRST-GENERATION", "SECOND-GENERATION")),
    outcome = as.numeric(pv1math),
    escs = as.numeric(escs),
    w = as.numeric(w_fstuwt),
    domain_id = paste(country, subgroup, sep = "::")
  ) %>%
  select(country, subgroup, outcome, escs, w, domain_id)

cat("\nAfter filtering:\n")
cat("  Rows:", nrow(pisa_clean), "\n")
cat("  Countries:", length(unique(pisa_clean$country)), "\n")
cat("  Subgroups:", paste(levels(pisa_clean$subgroup), collapse = ", "), "\n")

# --- Step 4: Summary statistics ---
cat("\n--- Sample sizes by country and subgroup ---\n")
sample_sizes <- pisa_clean %>%
  group_by(country, subgroup) %>%
  summarise(n = n(), .groups = "drop") %>%
  pivot_wider(names_from = subgroup, values_from = n, values_fill = 0)

cat("\nCountries with small subgroups (N < 62):\n")
small_check <- pisa_clean %>%
  group_by(country, subgroup) %>%
  summarise(n = n(), .groups = "drop") %>%
  filter(n < 62, n > 0) %>%
  arrange(n)
print(small_check, n = 60)

# --- Step 5: Create domains table ---
domains <- pisa_clean %>%
  distinct(domain_id, country, subgroup)

cat("\nTotal domains (country x subgroup):", nrow(domains), "\n")

# --- Step 6: Save outputs ---
cat("\nSaving outputs...\n")

saveRDS(pisa_clean, file.path(OUTPUT_DIR, "pisa_analysis_data.rds"))
cat("  Saved: pisa_analysis_data.rds\n")

saveRDS(domains, file.path(OUTPUT_DIR, "pisa_domains.rds"))
cat("  Saved: pisa_domains.rds\n")

write.csv(sample_sizes, file.path(OUTPUT_DIR, "pisa_sample_sizes.csv"), row.names = FALSE)
cat("  Saved: pisa_sample_sizes.csv\n")

# --- Step 7: Quick data summary for verification ---
cat("\n--- Data Summary ---\n")
cat("Outcome (pv1math):\n")
cat(sprintf("  Mean: %.1f, SD: %.1f, Min: %.1f, Max: %.1f\n",
    mean(pisa_clean$outcome), sd(pisa_clean$outcome),
    min(pisa_clean$outcome), max(pisa_clean$outcome)))

cat("\nESCS:\n")
cat(sprintf("  Mean: %.2f, SD: %.2f, Min: %.2f, Max: %.2f\n",
    mean(pisa_clean$escs), sd(pisa_clean$escs),
    min(pisa_clean$escs), max(pisa_clean$escs)))

cat("\n=============================================================\n")
cat("Data preparation complete.\n")
cat("=============================================================\n")
