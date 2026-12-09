library(psych)
library(ggplot2)
library(randomForest)
library(dunn.test)

cv_by <- "patient"        

rank_scale <- function(x) {                         
  x <- rank(x)
  y <- (rank(x) - min(rank(x))) / (max(rank(x)) - min(rank(x)))
  ifelse(is.nan(y), 0, y)
}

# =====================================================
# 1. Baseline and donor feature matrices (rank-scaled, response taxa excluded)
# =====================================================
baseline_mpa3_profile <- df_mpa3_species_profile[sample_baseline_donor_mapping[,1],
                                                 intersect(select_baseline_taxa, colnames(df_mpa3_species_profile))]
baseline_mpa3_profile <- baseline_mpa3_profile[, setdiff(colnames(baseline_mpa3_profile), select_Negative_Markers)]
baseline_mpa3_profile <- as.data.frame(baseline_mpa3_profile / rowSums(baseline_mpa3_profile))
baseline_mpa3_profile <- as.data.frame(apply(baseline_mpa3_profile, 2, rank_scale))

cols_donor <- intersect(select_donor_baseline_taxa, colnames(df_mpa3_species_profile))
donor_sum_mpa3_profile <- df_mpa3_species_profile[sample_baseline_donor_mapping[,2], cols_donor] +
  df_mpa3_species_profile[sample_baseline_donor_mapping[,3], cols_donor]
donor_sum_mpa3_profile <- donor_sum_mpa3_profile[, setdiff(colnames(donor_sum_mpa3_profile), select_Negative_Markers)]
donor_sum_mpa3_profile <- as.data.frame(donor_sum_mpa3_profile / rowSums(donor_sum_mpa3_profile))
donor_sum_mpa3_profile <- as.data.frame(apply(donor_sum_mpa3_profile, 2, rank_scale))

colnames(baseline_mpa3_profile)  <- paste0("b__", colnames(baseline_mpa3_profile))
colnames(donor_sum_mpa3_profile) <- paste0("d__", colnames(donor_sum_mpa3_profile))

baseline_donor_mpa3_profile <- as.data.frame(cbind(baseline_mpa3_profile, donor_sum_mpa3_profile))
rownames(baseline_donor_mpa3_profile) <- rownames(sample_baseline_donor_mapping)

common <- intersect(rownames(sample_baseline_donor_mapping), rownames(post_treatment_samples_scores))

# =====================================================
# 2. Correlation with the overall response-group increase (this block was duplicated before)
# =====================================================
corr_donor_baseline_ResponseGroupIncrease <- corr.test(
  baseline_donor_mpa3_profile[common, ],
  post_treatment_samples_scores[common, "ResponseGroupIncrease"],
  method = "spearman", use = "pairwise.complete", adjust = "fdr")

df_corr_donor_baseline_ResponseGroupIncrease <- data.frame(
  r = corr_donor_baseline_ResponseGroupIncrease$r,
  p = corr_donor_baseline_ResponseGroupIncrease$p.adj)
df_corr_donor_baseline_ResponseGroupIncrease <-
  df_corr_donor_baseline_ResponseGroupIncrease[!is.na(rowSums(df_corr_donor_baseline_ResponseGroupIncrease)), ]
df_corr_donor_baseline_ResponseGroupIncrease[df_corr_donor_baseline_ResponseGroupIncrease$p <= 0.15, ]

# =====================================================
# 3. One Random Forest per response-associated taxon (OOB performance and importance)
# =====================================================
set.seed(100)             # the old code had no seed here, so results changed between runs
rf_models <- lapply(select_Negative_Markers, function(tx) {
  randomForest(post_treatment_samples_scores[common, paste0("delta_", tx)] ~ .,
               data = baseline_donor_mpa3_profile[common, ])
})
names(rf_models) <- select_Negative_Markers

# Performance: each taxon uses ITS OWN OOB predictions
# (the old code used rf_Eubacterium_eligens$predicted for 5 of the 8 R values)
rf_performance <- as.data.frame(t(sapply(rf_models, function(m) {
  ct <- cor.test(m$y, m$predicted)
  c(R = unname(ct$estimate), P = ct$p.value)
})))
rf_performance

rf_Combined_Feature_Importance <- as.data.frame(sapply(rf_models, function(m) rank_scale(m$importance[, 1])))
rownames(rf_Combined_Feature_Importance) <- rownames(rf_models[[1]]$importance)

# Features in the top 25% of importance (rank-scaled >= 0.75) in MORE than 4 of 8 models (> 50%)
select_features_33 <- names(which(apply(rf_Combined_Feature_Importance, 1, function(x) sum(x >= 0.75)) > 4))
length(select_features_33)          # the manuscript reports 33

corr_donor_baseline_response_taxa <- corr.test(
  baseline_donor_mpa3_profile[rownames(sample_baseline_donor_mapping), select_features_33],
  post_treatment_samples_scores[rownames(sample_baseline_donor_mapping), paste0("delta_", select_Negative_Markers)],
  adjust = "fdr")

mat_r <- corr_donor_baseline_response_taxa$r
mat_p <- corr_donor_baseline_response_taxa$p.adj

# =====================================================
# 4. Alternative donor score: weighted sum with correlation coefficients (not the score in the Methods)
# =====================================================
all_donor_samples <- grep("^D", rownames(df_mpa3_species_profile_ranked), value = TRUE)

donor_scores_response_taxa_increase <- as.data.frame(
  as.matrix(df_mpa3_species_profile_ranked[all_donor_samples,
                                           sub("d__", "", grep("d__", intersect(select_donor_baseline_markers, rownames(corr_donor_baseline_response_taxa$r)), value = TRUE))]) %*%
    as.matrix(corr_donor_baseline_response_taxa$r[
      intersect(grep("^d__", select_donor_baseline_markers, value = TRUE), rownames(corr_donor_baseline_response_taxa$r)), ]))

for (i in seq_along(all_donor_samples)) {
  hit <- (rownames(donor_scores_response_taxa_increase)[i] == sample_baseline_donor_mapping[,2]) |
    (rownames(donor_scores_response_taxa_increase)[i] == sample_baseline_donor_mapping[,3])
  donor_scores_response_taxa_increase[i, "mean_post_treatment_CDAI_decrease"]   <- mean(sample_baseline_donor_mapping[hit, "CDAI_change"])
  donor_scores_response_taxa_increase[i, "median_post_treatment_CDAI_decrease"] <- median(sample_baseline_donor_mapping[hit, "CDAI_change"])
}

# =====================================================
# 5. Donor score: cross-validated Random Forest prediction from the 11 donor features
# =====================================================
select_donor_scoring_markers <- c(
  "d__Blautia_sp_AF19_10LB", "d__Streptococcus_thermophilus", "d__Prevotella_copri",
  "d__Roseburia_intestinalis", "d__Eubacterium_rectale",
  "d__Agathobaculum_butyriciproducens",    # was misspelled "butyriproducens"
  "d__Mitsuokella_multacida",              # was misspelled "multicada"
  "d__Bifidobacterium_adolescentis", "d__Catenibacterium_mitsuokai",
  "d__Senegalimassilia_anaerobia",         # was misspelled "Sengalimassilia"
  "d__Slackia_isoflavoniconvertens")

# Stops with an error if any name is wrong (intersect() used to drop them silently)
stopifnot(all(select_donor_scoring_markers %in% colnames(max_donor_baseline_mpa3)))

data_for_loocv     <- max_donor_baseline_mpa3[, select_donor_scoring_markers]
response_for_loocv <- post_treatment_samples_scores[rownames(max_donor_baseline_mpa3),
                                                    paste0("delta_", select_Negative_Markers)]
stopifnot(identical(rownames(data_for_loocv), rownames(response_for_loocv)))
ncol(data_for_loocv)                                    # must be 11

# The six taxa averaged into the donor score (columns 2:7 of the old code).
# If your session already has predictable_markers, it is kept; the check below compares the two.
if (!exists("predictable_markers")) predictable_markers <- select_Negative_Markers[2:7]
stopifnot(all(predictable_markers %in% select_Negative_Markers))
setequal(predictable_markers, select_Negative_Markers[2:7])   # FALSE = different six than the old columns 2:7
predictable_markers

# Cross-validation groups
cv_groups <- if (cv_by == "patient") {
  sample_baseline_donor_mapping[rownames(data_for_loocv), "subject_id"]   # all samples of a patient are left out together
} else {
  rownames(data_for_loocv)
}

set.seed(100)
loocv_pred_donor_features <- as.data.frame(matrix(NA, nrow(data_for_loocv), ncol(response_for_loocv)))
rownames(loocv_pred_donor_features) <- rownames(data_for_loocv)
colnames(loocv_pred_donor_features) <- colnames(response_for_loocv)

for (g in unique(cv_groups)) {
  test_idx  <- which(cv_groups == g)
  train_idx <- which(cv_groups != g)
  for (j in seq_len(ncol(response_for_loocv))) {
    rf <- randomForest(x = data_for_loocv[train_idx, , drop = FALSE], y = response_for_loocv[train_idx, j])
    loocv_pred_donor_features[test_idx, j] <- predict(rf, data_for_loocv[test_idx, , drop = FALSE])
  }
}

pm_cols <- paste0("delta_", predictable_markers)
loocv_pred_donor_features$predicted_increase <- rowMeans(loocv_pred_donor_features[, pm_cols])
loocv_pred_donor_features$actual_increase    <- rowMeans(response_for_loocv[, pm_cols])
loocv_pred_donor_features$CDAI_change <- post_treatment_samples_scores[rownames(loocv_pred_donor_features), "CDAI_change"]
loocv_pred_donor_features$Donor_ID_1 <- sample_baseline_donor_mapping[rownames(loocv_pred_donor_features), "Donor_ID_1"]
loocv_pred_donor_features$Donor_ID_2 <- sample_baseline_donor_mapping[rownames(loocv_pred_donor_features), "Donor_ID_2"]

# Model performance (Supplementary 9: Spearman between observed and cross-validated predicted increase)
cor.test(loocv_pred_donor_features$predicted_increase, loocv_pred_donor_features$actual_increase, method = "spearman")

# =====================================================
# 6. Donor-level summaries (Fig. 6F and 6G)
# =====================================================
donor_ids <- c(loocv_pred_donor_features$Donor_ID_1, loocv_pred_donor_features$Donor_ID_2)

df_donor_results <- data.frame(
  predicted_increase = tapply(rep(loocv_pred_donor_features$predicted_increase, 2), donor_ids, mean),
  mean_change_CDAI   = tapply(rep(loocv_pred_donor_features$CDAI_change, 2), donor_ids, mean),
  median_change_CDAI = tapply(rep(loocv_pred_donor_features$CDAI_change, 2), donor_ids, median))
df_donor_results
cor.test(df_donor_results$predicted_increase, df_donor_results$mean_change_CDAI, method = "spearman")

df_Donor_Scores <- data.frame(
  scores = apply(loocv_pred_donor_features[, pm_cols], 1, mean),
  Donor1 = loocv_pred_donor_features$Donor_ID_1,
  Donor2 = loocv_pred_donor_features$Donor_ID_2)

boxplot(rep(df_Donor_Scores$scores, 2) ~ c(df_Donor_Scores$Donor1, df_Donor_Scores$Donor2))
dunn.test(rep(df_Donor_Scores$scores, 2), c(df_Donor_Scores$Donor1, df_Donor_Scores$Donor2))

# =====================================================
# 7. Direction of the 11 scoring features (for the "X positive / Y negative" sentence in the Results)
# =====================================================
in_mat <- select_donor_scoring_markers[select_donor_scoring_markers %in% rownames(mat_r)]
dir_tab <- data.frame(feature = in_mat,
                      mean_r  = rowMeans(mat_r[in_mat, pm_cols, drop = FALSE]))
dir_tab$direction <- ifelse(dir_tab$mean_r > 0, "positive", "negative")
dir_tab
setdiff(select_donor_scoring_markers, rownames(mat_r))   # scoring features that are not among the selected features


boxplot(rep(df_Donor_Scores$scores, 2) ~ c(df_Donor_Scores$Donor1, df_Donor_Scores$Donor2), 
        col = "indianred", 
        ylab = "Scores", 
        xlab = "Donor ID")
