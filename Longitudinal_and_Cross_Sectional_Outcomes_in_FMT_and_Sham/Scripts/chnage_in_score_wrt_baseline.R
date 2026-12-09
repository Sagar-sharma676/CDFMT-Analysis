library(ggplot2)
library(ggrepel)
library(psych)

# ==============================================================================
# 1. SUBSET FOR 0-WEEK SAMPLES ONLY
# ==============================================================================

# Extract row names corresponding to week 0
samples_0w <- grep("0-week", rownames(CDFMT_75samples_Scores), value = TRUE)
Scores_0w  <- CDFMT_75samples_Scores[samples_0w, ]

# ==============================================================================
# 2. CONVERT COLUMNS TO NUMERIC & FIX ERROR
# ==============================================================================

# Identify score columns excluding CDAI_Score
score_cols <- setdiff(colnames(Scores_0w), "CDAI_Score")

# Convert score predictors matrix to numeric
X_matrix <- apply(Scores_0w[, score_cols, drop = FALSE], 2, function(x) as.numeric(as.character(x)))

# Convert Y (CDAI_Score) vector to numeric
Y_vector <- as.numeric(as.character(Scores_0w$CDAI_Score))

# Restore row names after matrix conversion
rownames(X_matrix) <- rownames(Scores_0w)

# ==============================================================================
# 3. COMPUTE CORRELATION & SUBSET SPECIFIC SCORES
# ==============================================================================

corr_res <- corr.test(
  x = X_matrix, 
  y = Y_vector, 
  method = "spearman", 
  adjust = "none"
)

# Convert output into a structured Data Frame
df_Corr_Scores <- data.frame(
  r = as.numeric(corr_res$r),
  p = as.numeric(corr_res$p),
  row.names = score_cols
)

# Add -log10(p) column for plotting
df_Corr_Scores$neg_log10_p <- -log10(df_Corr_Scores$p)

# Rename plot label
rownames(df_Corr_Scores)[rownames(df_Corr_Scores) %in% c("hack_top_17", "Haack_top_17")] <- "Hack_top_17"

# Keep ONLY the four requested variables
target_vars <- c("Hack_top_17", "CGMS", "Shannon", "Dysbiosis_Score")
df_Corr_Scores <- df_Corr_Scores[rownames(df_Corr_Scores) %in% target_vars, ]

# ==============================================================================
# 4. GENERATE CORRELATION PLOT
# ==============================================================================

sig_threshold <- -log10(0.05) 

score_plot <- ggplot(df_Corr_Scores, aes(x = r, y = neg_log10_p)) +
  # Solid reference lines at x=0, y=0, and significance threshold
  geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "solid", color = "black", linewidth = 0.6) +
  geom_hline(yintercept = sig_threshold, linetype = "solid", color = "black", linewidth = 0.6) +
  
  # Data Points
  geom_point(color = "black", size = 2.5) +
  
  # Label text: Dark Pink/Red for Positive r, Blue/Navy for Negative r
  geom_text_repel(
    label = rownames(df_Corr_Scores),
    color = ifelse(df_Corr_Scores$r > 0, "rosybrown4", "navy"),
    size = 4,
    fontface = "plain",
    box.padding = 0.6,
    point.padding = 0.4,
    force = 10,
    max.overlaps = Inf,
    segment.color = "grey50",
    segment.linewidth = 0.4,
    min.segment.length = 0
  ) +
  
  # Visual padding to prevent clipping at y = 0
  coord_cartesian(
    ylim = c(-0.08, max(df_Corr_Scores$neg_log10_p) + 0.2),
    expand = TRUE
  ) +
  
  # Theme and Axes
  theme_bw(base_size = 16) +
  labs(
    x = "r",
    y = expression(-log[10](p))
  ) +
  theme(
    axis.title.x     = element_text(size = 18, margin = margin(t = 10)),
    axis.title.y     = element_text(size = 18, margin = margin(r = 10)),
    axis.text.x      = element_text(size = 16, color = "black"),
    axis.text.y      = element_text(size = 16, color = "black"),
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_line(color = "grey95")
  )

# Render Plot
print(score_plot)

# ==============================================================================
# 5. SAVE PLOT TO PDF
# ==============================================================================

ggsave(
  filename = "Baseline_Ptaientscores_volcano_plot.pdf",
  plot = score_plot,
  width = 8,
  height = 6,
  units = "in"
)





library(ggplot2)
library(ggrepel)
library(psych)

# ==============================================================================
# 1. USE ALL SAMPLES FROM CDFMT_75samples_Scores
# ==============================================================================

# Use the full dataframe directly
Scores_all <- CDFMT_75samples_Scores

# ==============================================================================
# 2. CONVERT COLUMNS TO NUMERIC MATRIX
# ==============================================================================

# Identify score columns excluding CDAI_Score
score_cols <- setdiff(colnames(Scores_all), "CDAI_Score")

# Convert score predictors matrix to numeric
X_matrix <- apply(Scores_all[, score_cols, drop = FALSE], 2, function(x) as.numeric(as.character(x)))

# Convert Y (CDAI_Score) vector to numeric
Y_vector <- as.numeric(as.character(Scores_all$CDAI_Score))

# Restore row names after matrix conversion
rownames(X_matrix) <- rownames(Scores_all)

# ==============================================================================
# 3. COMPUTE CORRELATION & SUBSET SPECIFIC SCORES
# ==============================================================================

corr_res <- corr.test(
  x = X_matrix, 
  y = Y_vector, 
  method = "spearman", 
  adjust = "none"
)

# Convert output into a structured Data Frame
df_Corr_Scores <- data.frame(
  r = as.numeric(corr_res$r),
  p = as.numeric(corr_res$p),
  row.names = score_cols
)

# Add -log10(p) column for plotting
df_Corr_Scores$neg_log10_p <- -log10(df_Corr_Scores$p)

# Rename plot label
rownames(df_Corr_Scores)[rownames(df_Corr_Scores) %in% c("hack_top_17", "Haack_top_17")] <- "Hack_top_17"

# Keep ONLY the four requested variables
target_vars <- c("Hack_top_17", "CGMS", "Shannon", "Dysbiosis_Score")
df_Corr_Scores <- df_Corr_Scores[rownames(df_Corr_Scores) %in% target_vars, ]

# ==============================================================================
# 4. GENERATE CORRELATION PLOT (ALL SAMPLES)
# ==============================================================================

sig_threshold <- -log10(0.05) 

score_plot_all <- ggplot(df_Corr_Scores, aes(x = r, y = neg_log10_p)) +
  # Solid reference lines at x=0, y=0, and significance threshold
  geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "solid", color = "black", linewidth = 0.6) +
  geom_hline(yintercept = sig_threshold, linetype = "solid", color = "black", linewidth = 0.6) +
  
  # Data Points
  geom_point(color = "black", size = 2.5) +
  
  # Label text: Repel settings optimized to resolve label collisions
  geom_text_repel(
    label = rownames(df_Corr_Scores),
    color = ifelse(df_Corr_Scores$r > 0, "rosybrown4", "navy"),
    size = 4,
    fontface = "plain",
    box.padding = 0.6,
    point.padding = 0.4,
    force = 10,
    max.overlaps = Inf,
    segment.color = "grey50",
    segment.linewidth = 0.4,
    min.segment.length = 0
  ) +
  
  # Visual padding to prevent clipping at y = 0
  coord_cartesian(
    ylim = c(-0.08, max(df_Corr_Scores$neg_log10_p) + 0.2),
    expand = TRUE
  ) +
  
  # Theme and Axes
  theme_bw(base_size = 16) +
  labs(
    x = "r",
    y = expression(-log[10](p)),
    title = "All Samples: Scores Correlation with CDAI_Score"
  ) +
  theme(
    plot.title       = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title.x     = element_text(size = 18, margin = margin(t = 10)),
    axis.title.y     = element_text(size = 18, margin = margin(r = 10)),
    axis.text.x      = element_text(size = 16, color = "black"),
    axis.text.y      = element_text(size = 16, color = "black"),
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_line(color = "grey95")
  )

# Render Plot
print(score_plot_all)


ggsave(
  filename = "All_patients_score_volcano_plot.pdf",
  plot = score_plot_all,
  width = 8,
  height = 6,
  units = "in"
)



library(ggplot2)
library(ggrepel)
library(psych)

# ==============================================================================
# 1. EXCLUDE 0-WEEK SAMPLES FROM CDFMT_75samples_Scores
# ==============================================================================

# Find row names matching "0-week"
zero_week_samples <- grep("0-week", rownames(CDFMT_75samples_Scores), value = TRUE)

# Exclude 0-week samples (keep all post-treatment follow-up weeks)
Scores_excl_0w <- CDFMT_75samples_Scores[!rownames(CDFMT_75samples_Scores) %in% zero_week_samples, ]

# ==============================================================================
# 2. CONVERT COLUMNS TO NUMERIC MATRIX
# ==============================================================================

# Identify score columns excluding CDAI_Score
score_cols <- setdiff(colnames(Scores_excl_0w), "CDAI_Score")

# Convert score predictors matrix to numeric
X_matrix <- apply(Scores_excl_0w[, score_cols, drop = FALSE], 2, function(x) as.numeric(as.character(x)))

# Convert Y (CDAI_Score) vector to numeric
Y_vector <- as.numeric(as.character(Scores_excl_0w$CDAI_Score))

# Restore row names after matrix conversion
rownames(X_matrix) <- rownames(Scores_excl_0w)

# ==============================================================================
# 3. COMPUTE CORRELATION & SUBSET SPECIFIC SCORES
# ==============================================================================

corr_res <- corr.test(
  x = X_matrix, 
  y = Y_vector, 
  method = "spearman", 
  adjust = "none"
)

# Create structured Data Frame storing r, raw p-value, and -log10(p)
df_Corr_Scores <- data.frame(
  r = as.numeric(corr_res$r),
  p = as.numeric(corr_res$p),
  row.names = score_cols
)

# Add -log10(p) column for plotting
df_Corr_Scores$neg_log10_p <- -log10(df_Corr_Scores$p)

# Rename plot label
rownames(df_Corr_Scores)[rownames(df_Corr_Scores) %in% c("hack_top_17", "Haack_top_17")] <- "Hack_top_17"

# Keep ONLY the four requested variables
target_vars <- c("Hack_top_17", "CGMS", "Shannon", "Dysbiosis_Score")
df_Corr_Scores <- df_Corr_Scores[rownames(df_Corr_Scores) %in% target_vars, ]

# View the significance dataframe in console
cat("\n--- Significance Values (Post-Treatment Samples Excl. 0-Week) ---\n")
print(df_Corr_Scores)

# ==============================================================================
# 4. GENERATE CORRELATION PLOT
# ==============================================================================

sig_threshold <- -log10(0.05) 

score_plot_excl_0w <- ggplot(df_Corr_Scores, aes(x = r, y = neg_log10_p)) +
  # Solid reference lines at x=0, y=0, and significance threshold
  geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "solid", color = "black", linewidth = 0.6) +
  geom_hline(yintercept = sig_threshold, linetype = "solid", color = "black", linewidth = 0.6) +
  
  # Data Points
  geom_point(color = "black", size = 2.5) +
  
  # Label text: Repel settings optimized to resolve label collisions
  geom_text_repel(
    label = rownames(df_Corr_Scores),
    color = ifelse(df_Corr_Scores$r > 0, "rosybrown4", "navy"),
    size = 4,
    fontface = "plain",
    box.padding = 0.6,
    point.padding = 0.4,
    force = 10,
    max.overlaps = Inf,
    segment.color = "grey50",
    segment.linewidth = 0.4,
    min.segment.length = 0
  ) +
  
  # Visual padding to prevent clipping at y = 0
  coord_cartesian(
    ylim = c(-0.08, max(df_Corr_Scores$neg_log10_p) + 0.2),
    expand = TRUE
  ) +
  
  # Theme and Axes layout
  theme_bw(base_size = 16) +
  labs(
    x = "r",
    y = expression(-log[10](p)),
    title = "Follow-up Samples (Excl. 0-Week): Scores vs CDAI_Score"
  ) +
  theme(
    plot.title       = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title.x     = element_text(size = 18, margin = margin(t = 10)),
    axis.title.y     = element_text(size = 18, margin = margin(r = 10)),
    axis.text.x      = element_text(size = 16, color = "black"),
    axis.text.y      = element_text(size = 16, color = "black"),
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_line(color = "grey95")
  )

# Render Plot
print(score_plot_excl_0w)

# ==============================================================================
# 5. SAVE PLOT TO PDF
# ==============================================================================

ggsave(
  filename = "Posttreatment_samples_Scores_volcano_plot.pdf",
  plot = score_plot_excl_0w,
  width = 8,
  height = 6,
  units = "in"
)


library(ggplot2)
library(psych)

# ==============================================================================
# 1. SUBSET FOR 0-WEEK SAMPLES ONLY
# ==============================================================================

samples_0w <- grep("0-week", rownames(CDFMT_75samples_Scores), value = TRUE)
Scores_0w  <- CDFMT_75samples_Scores[samples_0w, ]

# ==============================================================================
# 2. CONVERT COLUMNS TO NUMERIC MATRIX
# ==============================================================================

score_cols <- setdiff(colnames(Scores_0w), "CDAI_Score")
X_matrix <- apply(Scores_0w[, score_cols, drop = FALSE], 2, function(x) as.numeric(as.character(x)))
Y_vector <- as.numeric(as.character(Scores_0w$CDAI_Score))
rownames(X_matrix) <- rownames(Scores_0w)

# ==============================================================================
# 3. COMPUTE CORRELATION & SUBSET SPECIFIC SCORES
# ==============================================================================

corr_res <- corr.test(
  x = X_matrix, 
  y = Y_vector, 
  method = "spearman", 
  adjust = "none"
)

df_Corr_Scores <- data.frame(
  r = as.numeric(corr_res$r),
  p = as.numeric(corr_res$p),
  row.names = score_cols
)

df_Corr_Scores$neg_log10_p <- -log10(df_Corr_Scores$p)

# Standardize variable name and filter targets
rownames(df_Corr_Scores)[rownames(df_Corr_Scores) %in% c("hack_top_17", "Haack_top_17")] <- "Hack_top_17"
target_vars <- c("Hack_top_17", "CGMS", "Shannon", "Dysbiosis_Score")
df_Corr_Scores <- df_Corr_Scores[rownames(df_Corr_Scores) %in% target_vars, ]

# ==============================================================================
# 4. GENERATE CORRELATION PLOT (UNLABELED)
# ==============================================================================

sig_threshold <- -log10(0.05) 

score_plot_baseline <- ggplot(df_Corr_Scores, aes(x = r, y = neg_log10_p)) +
  # Reference lines
  geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "solid", color = "black", linewidth = 0.6) +
  geom_hline(yintercept = sig_threshold, linetype = "solid", color = "black", linewidth = 0.6) +
  
  # Data Points
  geom_point(color = "black", size = 2.5) +
  
  # Visual padding
  coord_cartesian(
    ylim = c(-0.08, max(df_Corr_Scores$neg_log10_p) + 0.2),
    expand = TRUE
  ) +
  
  # Theme and Axes
  theme_bw(base_size = 16) +
  labs(
    x = "r",
    y = expression(-log[10](p))
  ) +
  theme(
    axis.title.x     = element_text(size = 18, margin = margin(t = 10)),
    axis.title.y     = element_text(size = 18, margin = margin(r = 10)),
    axis.text.x      = element_text(size = 16, color = "black"),
    axis.text.y      = element_text(size = 16, color = "black"),
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_line(color = "grey95")
  )

# Render Plot
print(score_plot_baseline)

# ==============================================================================
# 5. SAVE PLOT TO PDF
# ==============================================================================

ggsave(
  filename = "Baseline_without_label.pdf",
  plot = score_plot_baseline,
  width = 8,
  height = 6,
  units = "in"
)






library(ggplot2)
library(psych)

# ==============================================================================
# 1. USE ALL SAMPLES FROM CDFMT_75samples_Scores
# ==============================================================================

Scores_all <- CDFMT_75samples_Scores

# ==============================================================================
# 2. CONVERT COLUMNS TO NUMERIC MATRIX
# ==============================================================================

score_cols <- setdiff(colnames(Scores_all), "CDAI_Score")
X_matrix <- apply(Scores_all[, score_cols, drop = FALSE], 2, function(x) as.numeric(as.character(x)))
Y_vector <- as.numeric(as.character(Scores_all$CDAI_Score))
rownames(X_matrix) <- rownames(Scores_all)

# ==============================================================================
# 3. COMPUTE CORRELATION & SUBSET SPECIFIC SCORES
# ==============================================================================

corr_res <- corr.test(
  x = X_matrix, 
  y = Y_vector, 
  method = "spearman", 
  adjust = "none"
)

df_Corr_Scores <- data.frame(
  r = as.numeric(corr_res$r),
  p = as.numeric(corr_res$p),
  row.names = score_cols
)

df_Corr_Scores$neg_log10_p <- -log10(df_Corr_Scores$p)

# Standardize variable name and filter targets
rownames(df_Corr_Scores)[rownames(df_Corr_Scores) %in% c("hack_top_17", "Haack_top_17")] <- "Hack_top_17"
target_vars <- c("Hack_top_17", "CGMS", "Shannon", "Dysbiosis_Score")
df_Corr_Scores <- df_Corr_Scores[rownames(df_Corr_Scores) %in% target_vars, ]

# ==============================================================================
# 4. GENERATE CORRELATION PLOT (ALL SAMPLES - UNLABELED)
# ==============================================================================

sig_threshold <- -log10(0.05) 

score_plot_all <- ggplot(df_Corr_Scores, aes(x = r, y = neg_log10_p)) +
  # Reference lines
  geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "solid", color = "black", linewidth = 0.6) +
  geom_hline(yintercept = sig_threshold, linetype = "solid", color = "black", linewidth = 0.6) +
  
  # Data Points
  geom_point(color = "black", size = 2.5) +
  
  # Visual padding
  coord_cartesian(
    ylim = c(-0.08, max(df_Corr_Scores$neg_log10_p) + 0.2),
    expand = TRUE
  ) +
  
  # Theme and Axes
  theme_bw(base_size = 16) +
  labs(
    x = "r",
    y = expression(-log[10](p)),
    title = "All Samples: Scores Correlation with CDAI_Score"
  ) +
  theme(
    plot.title       = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title.x     = element_text(size = 18, margin = margin(t = 10)),
    axis.title.y     = element_text(size = 18, margin = margin(r = 10)),
    axis.text.x      = element_text(size = 16, color = "black"),
    axis.text.y      = element_text(size = 16, color = "black"),
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_line(color = "grey95")
  )

# Render Plot
print(score_plot_all)

# ==============================================================================
# 5. SAVE PLOT TO PDF
# ==============================================================================

ggsave(
  filename = "All_patients_without_label_.pdf",
  plot = score_plot_all,
  width = 8,
  height = 6,
  units = "in"
)






library(ggplot2)
library(psych)

# ==============================================================================
# 1. EXCLUDE 0-WEEK SAMPLES FROM CDFMT_75samples_Scores
# ==============================================================================

zero_week_samples <- grep("0-week", rownames(CDFMT_75samples_Scores), value = TRUE)
Scores_excl_0w    <- CDFMT_75samples_Scores[!rownames(CDFMT_75samples_Scores) %in% zero_week_samples, ]

# ==============================================================================
# 2. CONVERT COLUMNS TO NUMERIC MATRIX
# ==============================================================================

score_cols <- setdiff(colnames(Scores_excl_0w), "CDAI_Score")
X_matrix   <- apply(Scores_excl_0w[, score_cols, drop = FALSE], 2, function(x) as.numeric(as.character(x)))
Y_vector   <- as.numeric(as.character(Scores_excl_0w$CDAI_Score))
rownames(X_matrix) <- rownames(Scores_excl_0w)

# ==============================================================================
# 3. COMPUTE CORRELATION & SUBSET SPECIFIC SCORES
# ==============================================================================

corr_res <- corr.test(
  x = X_matrix, 
  y = Y_vector, 
  method = "spearman", 
  adjust = "none"
)

df_Corr_Scores <- data.frame(
  r = as.numeric(corr_res$r),
  p = as.numeric(corr_res$p),
  row.names = score_cols
)

df_Corr_Scores$neg_log10_p <- -log10(df_Corr_Scores$p)

# Standardize variable name and filter targets
rownames(df_Corr_Scores)[rownames(df_Corr_Scores) %in% c("hack_top_17", "Haack_top_17")] <- "Hack_top_17"
target_vars <- c("Hack_top_17", "CGMS", "Shannon", "Dysbiosis_Score")
df_Corr_Scores <- df_Corr_Scores[rownames(df_Corr_Scores) %in% target_vars, ]

cat("\n--- Significance Values (Post-Treatment Samples Excl. 0-Week) ---\n")
print(df_Corr_Scores)

# ==============================================================================
# 4. GENERATE CORRELATION PLOT (UNLABELED)
# ==============================================================================

sig_threshold <- -log10(0.05) 

score_plot_excl_0w <- ggplot(df_Corr_Scores, aes(x = r, y = neg_log10_p)) +
  # Reference lines
  geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "solid", color = "black", linewidth = 0.6) +
  geom_hline(yintercept = sig_threshold, linetype = "solid", color = "black", linewidth = 0.6) +
  
  # Data Points
  geom_point(color = "black", size = 2.5) +
  
  # Visual padding
  coord_cartesian(
    ylim = c(-0.08, max(df_Corr_Scores$neg_log10_p) + 0.2),
    expand = TRUE
  ) +
  
  # Theme and Axes
  theme_bw(base_size = 16) +
  labs(
    x = "r",
    y = expression(-log[10](p)),
    title = "Follow-up Samples (Excl. 0-Week): Scores vs CDAI_Score"
  ) +
  theme(
    plot.title       = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title.x     = element_text(size = 18, margin = margin(t = 10)),
    axis.title.y     = element_text(size = 18, margin = margin(r = 10)),
    axis.text.x      = element_text(size = 16, color = "black"),
    axis.text.y      = element_text(size = 16, color = "black"),
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_line(color = "grey95")
  )

# Render Plot
print(score_plot_excl_0w)

# ==============================================================================
# 5. SAVE PLOT TO PDF
# ==============================================================================

ggsave(
  filename = "Posttreatment_without_label.pdf",
  plot = score_plot_excl_0w,
  width = 8,
  height = 6,
  units = "in"
)