# =============================================================================
# NAEP 2019 Grade 8 Mathematics - Area-Level SABDB: K-Means Clustering
# =============================================================================
# Partitions the 50 states into K clusters via K-means on standardized
# state-level covariates. The resulting cluster labels are incorporated
# into the area-level SABDB model in the subsequent step.
#
# State-level covariates used for clustering:
#   - White:    mean NAEP Grade 8 Math score for White students
#   - Black:    mean NAEP Grade 8 Math score for Black students
#   - NSLP_pct: percentage of students eligible for the NSLP (SES proxy)
#   - ELL_pct:  percentage of students classified as English Learners
# =============================================================================

library(dplyr)

# --- Configuration ---
OUTPUT_DIR <- "outputs_area_naep"
K          <- 4         # number of clusters
SET_SEED   <- 20260429

# --- Load prepared data ---
state.dat <- readRDS(file.path(OUTPUT_DIR, "state_data.rds"))

# --- Standardize covariates for K-means ---
# Standardization ensures variables on different scales (scores vs.
# percentages) contribute equally to the Euclidean distance metric
# used by the K-means objective function.
clust_vars <- c("White", "Black", "NSLP_pct", "ELL_pct")
clust_mat  <- scale(as.matrix(state.dat[, clust_vars]))
rownames(clust_mat) <- state.dat$State

cat("Standardized covariate summary:\n")
print(summary(clust_mat))

# --- K-means clustering ---
# K-means minimizes the within-cluster sum of squares
#     J = sum_k sum_{i in C_k} || z_i - mu_k ||^2
# where z_i is the standardized covariate vector for state i and
# mu_k is the centroid of cluster k.
set.seed(SET_SEED)
km <- kmeans(clust_mat, centers = K, nstart = 50, iter.max = 200)

cat("\nK-means results (K =", K, "):\n")
cat("  Total within-cluster SS:", round(km$tot.withinss, 2), "\n")
cat("  Between-cluster SS:     ", round(km$betweenss,   2), "\n")
cat("  Variance explained:     ",
    round(100 * km$betweenss / km$totss, 1), "%\n\n")

# --- Attach cluster labels ---
state.dat$cluster <- km$cluster

# --- Report cluster composition ---
cat("Cluster composition:\n")
for (k in sort(unique(km$cluster))) {
  members <- state.dat$State[state.dat$cluster == k]
  cat(sprintf("  Cluster %d (n = %d): %s\n",
              k, length(members), paste(members, collapse = ", ")))
}

cat("\nCluster containing Georgia:",
    state.dat$cluster[state.dat$State == "Georgia"], "\n")

# --- Save ---
saveRDS(state.dat, file.path(OUTPUT_DIR, "state_data_clustered.rds"))
saveRDS(km,        file.path(OUTPUT_DIR, "kmeans_result.rds"))

cat("\nSaved:\n")
cat("  ", file.path(OUTPUT_DIR, "state_data_clustered.rds"), "\n")
cat("  ", file.path(OUTPUT_DIR, "kmeans_result.rds"),        "\n")
