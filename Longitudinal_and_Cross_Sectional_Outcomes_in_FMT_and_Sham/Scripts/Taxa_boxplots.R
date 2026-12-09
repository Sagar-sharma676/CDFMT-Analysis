#### boxplot Roseburia


library(ggplot2)
library(patchwork) # install.packages("patchwork") if needed

# Define common Y-limits to align both panels perfectly
y_lim <- range(post_treatment_samples_scores$delta_Roseburia_faecis, na.rm = TRUE)

# Custom colors matching the figure
group_colors <- c("0" = "#6a4b6e", "1" = "#568ee6")

# -------------------------------------------------------------------------
# Left Panel: Weekly Time-points (12, 28, 52)
# -------------------------------------------------------------------------
p_weekly <- ggplot(
  post_treatment_samples_scores,
  aes(
    x = as.factor(Time_Point),
    y = delta_Roseburia_faecis,
    fill = as.factor(cdai_change_status)
  )
) +
  geom_boxplot() +
  scale_fill_manual(values = group_colors) +
  coord_cartesian(ylim = y_lim) +
  # P-value bar and text at week 52
  annotate("segment", x = 2.6, xend = 3.4, y = 0.85, yend = 0.85, colour = "#c0153f", linewidth = 1) +
  annotate("text", x = 3.0, y = 0.95, label = "2.20e-02", colour = "#c0153f", fontface = "bold", size = 5) +
  theme_bw() +
  theme(
    axis.text.x     = element_text(size = 15),
    axis.text.y     = element_text(size = 15),
    axis.title.y    = element_text(size = 13),
    legend.position = "none"
  ) +
  labs(
    x = "Week",
    y = expression(paste(italic("Roseburia faecis"), "\nchange compared\nto baseline"))
  )

# -------------------------------------------------------------------------
# Right Panel: Across All Time-points
# -------------------------------------------------------------------------
p_all <- ggplot(
  post_treatment_samples_scores,
  aes(
    x = "All",
    y = delta_Roseburia_faecis,
    fill = as.factor(cdai_change_status)
  )
) +
  geom_boxplot() +
  scale_fill_manual(values = group_colors) +
  scale_x_discrete(labels = "Across all\nTime-points") +
  coord_cartesian(ylim = y_lim) +
  # P-value bar and text at the bottom right
  annotate("segment", x = 0.6, xend = 1.4, y = -0.75, yend = -0.75, colour = "#c0153f", linewidth = 1) +
  annotate("text", x = 1.0, y = -0.65, label = "1.00e-03", colour = "#c0153f", fontface = "bold", size = 5) +
  theme_bw() +
  theme(
    axis.text.x     = element_text(size = 13),
    axis.text.y     = element_blank(),
    axis.ticks.y    = element_blank(),
    legend.position = "none"
  ) +
  xlab("") +
  ylab("")

# Combine both plots into one side-by-side figure
p_combined <- p_weekly + p_all + plot_layout(widths = c(3, 1))
p_combined

library(dplyr)

df <- post_treatment_samples_scores

df$cdai_change_status <- as.factor(df$cdai_change_status)

# 1. Week-wise Wilcoxon tests
wilcox_weekly <- df %>%
  group_by(Time_Point) %>%
  summarise(
    P_value = wilcox.test(
      delta_Roseburia_faecis ~ cdai_change_status,
      exact = FALSE
    )$p.value,
    .groups = "drop"
  )

cat("\nWeek-wise Wilcoxon p-values:\n")
print(wilcox_weekly)

# 2. Across all timepoints (pooled comparison)
wilcox_all <- wilcox.test(
  delta_Roseburia_faecis ~ cdai_change_status,
  data = df,
  exact = FALSE
)

cat("\nPooled Wilcoxon p-value:\n")
print(wilcox_all$p.value)

# 3. Patient-level average across all timepoints
overall_patient_data <- df %>%
  group_by(Subject_ID, cdai_change_status) %>%
  summarise(
    Mean_change = mean(
      delta_Roseburia_faecis,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

# Compare patient-level averages
wilcox_overall_patient <- wilcox.test(
  Mean_change ~ cdai_change_status,
  data = overall_patient_data,
  exact = FALSE
)

cat("\nPatient-level overall Wilcoxon p-value:\n")
print(wilcox_overall_patient$p.value)

library(ggplot2)
library(patchwork)

# Calculate y-range for delta_Prevotella_sp_CAG_386
y_lim <- range(post_treatment_samples_scores$delta_Prevotella_sp_CAG_386, na.rm = TRUE)

# Custom colors matching previous figure style
group_colors <- c("0" = "#6a4b6e", "1" = "#568ee6")

# -------------------------------------------------------------------------
# 1. Left Panel: Weekly Time-points
# -------------------------------------------------------------------------
p_weekly <- ggplot(
  post_treatment_samples_scores,
  aes(
    x = as.factor(Time_Point),
    y = delta_Prevotella_sp_CAG_386,
    fill = as.factor(cdai_change_status)
  )
) +
  geom_boxplot() +
  scale_fill_manual(values = group_colors) +
  coord_cartesian(ylim = y_lim) +
  # Add p-value segment/text if needed (adjust y coordinates to fit your data scale)
  # annotate("segment", x = 2.6, xend = 3.4, y = max(y_lim) * 0.9, yend = max(y_lim) * 0.9, colour = "#c0153f", linewidth = 1) +
  # annotate("text", x = 3.0, y = max(y_lim) * 0.95, label = "P-val", colour = "#c0153f", fontface = "bold", size = 5) +
  theme_bw() +
  theme(
    axis.text.x     = element_text(size = 15),
    axis.text.y     = element_text(size = 15),
    axis.title.y    = element_text(size = 13),
    legend.position = "none"
  ) +
  labs(
    x = "Week",
    y = expression(paste(italic("Prevotella"), " sp. CAG 386\nchange compared\nto baseline"))
  )

# -------------------------------------------------------------------------
# 2. Right Panel: Across All Time-points
# -------------------------------------------------------------------------
p_all <- ggplot(
  post_treatment_samples_scores,
  aes(
    x = "All",
    y = delta_Prevotella_sp_CAG_386,
    fill = as.factor(cdai_change_status)
  )
) +
  geom_boxplot() +
  scale_fill_manual(values = group_colors) +
  scale_x_discrete(labels = "Across all\nTime-points") +
  coord_cartesian(ylim = y_lim) +
  # Add p-value segment/text if needed
  # annotate("segment", x = 0.6, xend = 1.4, y = min(y_lim) * 0.9, yend = min(y_lim) * 0.9, colour = "#c0153f", linewidth = 1) +
  # annotate("text", x = 1.0, y = min(y_lim) * 0.8, label = "P-val", colour = "#c0153f", fontface = "bold", size = 5) +
  theme_bw() +
  theme(
    axis.text.x     = element_text(size = 13),
    axis.text.y     = element_blank(),
    axis.ticks.y    = element_blank(),
    legend.position = "none"
  ) +
  xlab("") +
  ylab("")

# Combine both plots into one side-by-side figure
p_combined_prevotella <- p_weekly + p_all + plot_layout(widths = c(3, 1))
p_combined_prevotella

library(dplyr)

df <- post_treatment_samples_scores

df$cdai_change_status <- as.factor(df$cdai_change_status)

# 1. Week-wise Wilcoxon tests
wilcox_weekly_prevotella <- df %>%
  group_by(Time_Point) %>%
  summarise(
    P_value = wilcox.test(
      delta_Prevotella_sp_CAG_386 ~ cdai_change_status,
      exact = FALSE
    )$p.value,
    .groups = "drop"
  )

cat("\nWeek-wise Wilcoxon p-values:\n")
print(wilcox_weekly_prevotella)

# 2. Across all timepoints (pooled comparison)
wilcox_all_prevotella <- wilcox.test(
  delta_Prevotella_sp_CAG_386 ~ cdai_change_status,
  data = df,
  exact = FALSE
)

cat("\nPooled Wilcoxon p-value:\n")
print(wilcox_all_prevotella$p.value)

# 3. Patient-level average across all timepoints
overall_patient_prevotella <- df %>%
  group_by(Subject_ID, cdai_change_status) %>%
  summarise(
    Mean_change = mean(
      delta_Prevotella_sp_CAG_386,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

wilcox_overall_prevotella <- wilcox.test(
  Mean_change ~ cdai_change_status,
  data = overall_patient_prevotella,
  exact = FALSE
)

cat("\nPatient-level overall Wilcoxon p-value:\n")
print(wilcox_overall_prevotella$p.value)


library(ggplot2)
library(patchwork)

# Calculate y-range for delta_Subdoligranulum_sp_APC924_74
y_lim <- range(post_treatment_samples_scores$delta_Subdoligranulum_sp_APC924_74, na.rm = TRUE)

# Custom colors matching figure style
group_colors <- c("0" = "#6a4b6e", "1" = "#568ee6")

# -------------------------------------------------------------------------
# 1. Left Panel: Weekly Time-points
# -------------------------------------------------------------------------
p_weekly <- ggplot(
  post_treatment_samples_scores,
  aes(
    x = as.factor(Time_Point),
    y = delta_Subdoligranulum_sp_APC924_74,
    fill = as.factor(cdai_change_status)
  )
) +
  geom_boxplot() +
  scale_fill_manual(values = group_colors) +
  coord_cartesian(ylim = y_lim) +
  theme_bw() +
  theme(
    axis.text.x     = element_text(size = 15),
    axis.text.y     = element_text(size = 15),
    axis.title.y    = element_text(size = 13),
    legend.position = "none"
  ) +
  labs(
    x = "Week",
    y = expression(paste(italic("Subdoligranulum"), " sp. APC924 74\nchange compared\nto baseline"))
  )

# -------------------------------------------------------------------------
# 2. Right Panel: Across All Time-points
# -------------------------------------------------------------------------
p_all <- ggplot(
  post_treatment_samples_scores,
  aes(
    x = "All",
    y = delta_Subdoligranulum_sp_APC924_74,
    fill = as.factor(cdai_change_status)
  )
) +
  geom_boxplot() +
  scale_fill_manual(values = group_colors) +
  scale_x_discrete(labels = "Across all\nTime-points") +
  coord_cartesian(ylim = y_lim) +
  theme_bw() +
  theme(
    axis.text.x     = element_text(size = 13),
    axis.text.y     = element_blank(),
    axis.ticks.y    = element_blank(),
    legend.position = "none"
  ) +
  xlab("") +
  ylab("")

# Combine both plots into one side-by-side figure
p_combined_subdoligranulum <- p_weekly + p_all + plot_layout(widths = c(3, 1))
p_combined_subdoligranulum


library(dplyr)

df <- post_treatment_samples_scores

df$cdai_change_status <- as.factor(df$cdai_change_status)

# 1. Week-wise Wilcoxon tests
wilcox_weekly_subdoligranulum <- df %>%
  group_by(Time_Point) %>%
  summarise(
    P_value = wilcox.test(
      delta_Subdoligranulum_sp_APC924_74 ~ cdai_change_status,
      exact = FALSE
    )$p.value,
    .groups = "drop"
  )

cat("\nWeek-wise Wilcoxon p-values:\n")
print(wilcox_weekly_subdoligranulum)

# 2. Across all timepoints (pooled comparison)
wilcox_all_subdoligranulum <- wilcox.test(
  delta_Subdoligranulum_sp_APC924_74 ~ cdai_change_status,
  data = df,
  exact = FALSE
)

cat("\nPooled Wilcoxon p-value:\n")
print(wilcox_all_subdoligranulum$p.value)

# 3. Patient-level average across all timepoints
overall_patient_subdoligranulum <- df %>%
  group_by(Subject_ID, cdai_change_status) %>%
  summarise(
    Mean_change = mean(
      delta_Subdoligranulum_sp_APC924_74,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

wilcox_overall_subdoligranulum <- wilcox.test(
  Mean_change ~ cdai_change_status,
  data = overall_patient_subdoligranulum,
  exact = FALSE
)

cat("\nPatient-level overall Wilcoxon p-value:\n")
print(wilcox_overall_subdoligranulum$p.value)


library(ggplot2)
library(patchwork)

# Calculate y-range for delta_Eubacterium_eligens
y_lim <- range(post_treatment_samples_scores$delta_Eubacterium_eligens, na.rm = TRUE)

# Custom colors matching figure style
group_colors <- c("0" = "#6a4b6e", "1" = "#568ee6")

# -------------------------------------------------------------------------
# 1. Left Panel: Weekly Time-points
# -------------------------------------------------------------------------
p_weekly <- ggplot(
  post_treatment_samples_scores,
  aes(
    x = as.factor(Time_Point),
    y = delta_Eubacterium_eligens,
    fill = as.factor(cdai_change_status)
  )
) +
  geom_boxplot() +
  scale_fill_manual(values = group_colors) +
  coord_cartesian(ylim = y_lim) +
  theme_bw() +
  theme(
    axis.text.x     = element_text(size = 15),
    axis.text.y     = element_text(size = 15),
    axis.title.y    = element_text(size = 13),
    legend.position = "none"
  ) +
  labs(
    x = "Week",
    y = expression(paste(italic("Eubacterium eligens"), "\nchange compared\nto baseline"))
  )

# -------------------------------------------------------------------------
# 2. Right Panel: Across All Time-points
# -------------------------------------------------------------------------
p_all <- ggplot(
  post_treatment_samples_scores,
  aes(
    x = "All",
    y = delta_Eubacterium_eligens,
    fill = as.factor(cdai_change_status)
  )
) +
  geom_boxplot() +
  scale_fill_manual(values = group_colors) +
  scale_x_discrete(labels = "Across all\nTime-points") +
  coord_cartesian(ylim = y_lim) +
  theme_bw() +
  theme(
    axis.text.x     = element_text(size = 13),
    axis.text.y     = element_blank(),
    axis.ticks.y    = element_blank(),
    legend.position = "none"
  ) +
  xlab("") +
  ylab("")

# Combine both plots into one side-by-side figure
p_combined_eubacterium_eligens <- p_weekly + p_all + plot_layout(widths = c(3, 1))
p_combined_eubacterium_eligens


library(dplyr)

df <- post_treatment_samples_scores

df$cdai_change_status <- as.factor(df$cdai_change_status)

# 1. Week-wise Wilcoxon tests
wilcox_weekly_eubacterium <- df %>%
  group_by(Time_Point) %>%
  summarise(
    P_value = wilcox.test(
      delta_Eubacterium_eligens ~ cdai_change_status,
      exact = FALSE
    )$p.value,
    .groups = "drop"
  )

cat("\nWeek-wise Wilcoxon p-values:\n")
print(wilcox_weekly_eubacterium)

# 2. Across all timepoints (pooled comparison)
wilcox_all_eubacterium <- wilcox.test(
  delta_Eubacterium_eligens ~ cdai_change_status,
  data = df,
  exact = FALSE
)

cat("\nPooled Wilcoxon p-value:\n")
print(wilcox_all_eubacterium$p.value)

# 3. Patient-level average across all timepoints
overall_patient_eubacterium <- df %>%
  group_by(Subject_ID, cdai_change_status) %>%
  summarise(
    Mean_change = mean(
      delta_Eubacterium_eligens,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

wilcox_overall_eubacterium <- wilcox.test(
  Mean_change ~ cdai_change_status,
  data = overall_patient_eubacterium,
  exact = FALSE
)

cat("\nPatient-level overall Wilcoxon p-value:\n")
print(wilcox_overall_eubacterium$p.value)


library(ggplot2)
library(patchwork)

# Calculate y-range for delta_Blautia_sp_CAG_52
y_lim <- range(post_treatment_samples_scores$delta_Blautia_sp_CAG_52, na.rm = TRUE)

# Custom colors matching figure style
group_colors <- c("0" = "#6a4b6e", "1" = "#568ee6")

# -------------------------------------------------------------------------
# 1. Left Panel: Weekly Time-points
# -------------------------------------------------------------------------
p_weekly <- ggplot(
  post_treatment_samples_scores,
  aes(
    x = as.factor(Time_Point),
    y = delta_Blautia_sp_CAG_52,
    fill = as.factor(cdai_change_status)
  )
) +
  geom_boxplot() +
  scale_fill_manual(values = group_colors) +
  coord_cartesian(ylim = y_lim) +
  theme_bw() +
  theme(
    axis.text.x     = element_text(size = 15),
    axis.text.y     = element_text(size = 15),
    axis.title.y    = element_text(size = 13),
    legend.position = "none"
  ) +
  labs(
    x = "Week",
    y = expression(paste(italic("Blautia"), " sp. CAG 52\nchange compared\nto baseline"))
  )

# -------------------------------------------------------------------------
# 2. Right Panel: Across All Time-points
# -------------------------------------------------------------------------
p_all <- ggplot(
  post_treatment_samples_scores,
  aes(
    x = "All",
    y = delta_Blautia_sp_CAG_52,
    fill = as.factor(cdai_change_status)
  )
) +
  geom_boxplot() +
  scale_fill_manual(values = group_colors) +
  scale_x_discrete(labels = "Across all\nTime-points") +
  coord_cartesian(ylim = y_lim) +
  theme_bw() +
  theme(
    axis.text.x     = element_text(size = 13),
    axis.text.y     = element_blank(),
    axis.ticks.y    = element_blank(),
    legend.position = "none"
  ) +
  xlab("") +
  ylab("")

# Combine both plots into one side-by-side figure
p_combined_blautia_cag52 <- p_weekly + p_all + plot_layout(widths = c(3, 1))
p_combined_blautia_cag52


library(dplyr)

df <- post_treatment_samples_scores

df$cdai_change_status <- as.factor(df$cdai_change_status)

# 1. Week-wise Wilcoxon tests
wilcox_weekly_blautia <- df %>%
  group_by(Time_Point) %>%
  summarise(
    P_value = wilcox.test(
      delta_Blautia_sp_CAG_52 ~ cdai_change_status,
      exact = FALSE
    )$p.value,
    .groups = "drop"
  )

cat("\nWeek-wise Wilcoxon p-values:\n")
print(wilcox_weekly_blautia)

# 2. Across all timepoints (pooled comparison)
wilcox_all_blautia <- wilcox.test(
  delta_Blautia_sp_CAG_52 ~ cdai_change_status,
  data = df,
  exact = FALSE
)

cat("\nPooled Wilcoxon p-value:\n")
print(wilcox_all_blautia$p.value)

# 3. Patient-level average across all timepoints
overall_patient_blautia <- df %>%
  group_by(Subject_ID, cdai_change_status) %>%
  summarise(
    Mean_change = mean(
      delta_Blautia_sp_CAG_52,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

wilcox_overall_blautia <- wilcox.test(
  Mean_change ~ cdai_change_status,
  data = overall_patient_blautia,
  exact = FALSE
)

cat("\nPatient-level overall Wilcoxon p-value:\n")
print(wilcox_overall_blautia$p.value)




library(ggplot2)
library(patchwork)

# Calculate y-range for delta_Blautia_wexlerae
y_lim <- range(post_treatment_samples_scores$delta_Blautia_wexlerae, na.rm = TRUE)

# Custom colors matching figure style
group_colors <- c("0" = "#6a4b6e", "1" = "#568ee6")

# -------------------------------------------------------------------------
# 1. Left Panel: Weekly Time-points
# -------------------------------------------------------------------------
p_weekly <- ggplot(
  post_treatment_samples_scores,
  aes(
    x = as.factor(Time_Point),
    y = delta_Blautia_wexlerae,
    fill = as.factor(cdai_change_status)
  )
) +
  geom_boxplot() +
  scale_fill_manual(values = group_colors) +
  coord_cartesian(ylim = y_lim) +
  theme_bw() +
  theme(
    axis.text.x     = element_text(size = 15),
    axis.text.y     = element_text(size = 15),
    axis.title.y    = element_text(size = 13),
    legend.position = "none"
  ) +
  labs(
    x = "Week",
    y = expression(paste(italic("Blautia wexlerae"), "\nchange compared\nto baseline"))
  )

# -------------------------------------------------------------------------
# 2. Right Panel: Across All Time-points
# -------------------------------------------------------------------------
p_all <- ggplot(
  post_treatment_samples_scores,
  aes(
    x = "All",
    y = delta_Blautia_wexlerae,
    fill = as.factor(cdai_change_status)
  )
) +
  geom_boxplot() +
  scale_fill_manual(values = group_colors) +
  scale_x_discrete(labels = "Across all\nTime-points") +
  coord_cartesian(ylim = y_lim) +
  theme_bw() +
  theme(
    axis.text.x     = element_text(size = 13),
    axis.text.y     = element_blank(),
    axis.ticks.y    = element_blank(),
    legend.position = "none"
  ) +
  xlab("") +
  ylab("")

# Combine both plots into one side-by-side figure
p_combined_blautia_wexlerae <- p_weekly + p_all + plot_layout(widths = c(3, 1))
p_combined_blautia_wexlerae


library(dplyr)

df <- post_treatment_samples_scores

df$cdai_change_status <- as.factor(df$cdai_change_status)

# 1. Week-wise Wilcoxon tests
wilcox_weekly_blautia_wexlerae <- df %>%
  group_by(Time_Point) %>%
  summarise(
    P_value = wilcox.test(
      delta_Blautia_wexlerae ~ cdai_change_status,
      exact = FALSE
    )$p.value,
    .groups = "drop"
  )

cat("\nWeek-wise Wilcoxon p-values:\n")
print(wilcox_weekly_blautia_wexlerae)

# 2. Across all timepoints (pooled comparison)
wilcox_all_blautia_wexlerae <- wilcox.test(
  delta_Blautia_wexlerae ~ cdai_change_status,
  data = df,
  exact = FALSE
)

cat("\nPooled Wilcoxon p-value:\n")
print(wilcox_all_blautia_wexlerae$p.value)

# 3. Patient-level average across all timepoints
overall_patient_blautia_wexlerae <- df %>%
  group_by(Subject_ID, cdai_change_status) %>%
  summarise(
    Mean_change = mean(
      delta_Blautia_wexlerae,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

wilcox_overall_blautia_wexlerae <- wilcox.test(
  Mean_change ~ cdai_change_status,
  data = overall_patient_blautia_wexlerae,
  exact = FALSE
)

cat("\nPatient-level overall Wilcoxon p-value:\n")
print(wilcox_overall_blautia_wexlerae$p.value)


library(ggplot2)
library(patchwork)

# Calculate y-range for delta_Faecalibacterium_sp_CAG_74
y_lim <- range(post_treatment_samples_scores$delta_Faecalibacterium_sp_CAG_74, na.rm = TRUE)

# Custom colors matching figure style
group_colors <- c("0" = "#6a4b6e", "1" = "#568ee6")

# -------------------------------------------------------------------------
# 1. Left Panel: Weekly Time-points
# -------------------------------------------------------------------------
p_weekly <- ggplot(
  post_treatment_samples_scores,
  aes(
    x = as.factor(Time_Point),
    y = delta_Faecalibacterium_sp_CAG_74,
    fill = as.factor(cdai_change_status)
  )
) +
  geom_boxplot() +
  scale_fill_manual(values = group_colors) +
  coord_cartesian(ylim = y_lim) +
  theme_bw() +
  theme(
    axis.text.x     = element_text(size = 15),
    axis.text.y     = element_text(size = 15),
    axis.title.y    = element_text(size = 13),
    legend.position = "none"
  ) +
  labs(
    x = "Week",
    y = expression(paste(italic("Faecalibacterium"), " sp. CAG 74\nchange compared\nto baseline"))
  )

# -------------------------------------------------------------------------
# 2. Right Panel: Across All Time-points
# -------------------------------------------------------------------------
p_all <- ggplot(
  post_treatment_samples_scores,
  aes(
    x = "All",
    y = delta_Faecalibacterium_sp_CAG_74,
    fill = as.factor(cdai_change_status)
  )
) +
  geom_boxplot() +
  scale_fill_manual(values = group_colors) +
  scale_x_discrete(labels = "Across all\nTime-points") +
  coord_cartesian(ylim = y_lim) +
  theme_bw() +
  theme(
    axis.text.x     = element_text(size = 13),
    axis.text.y     = element_blank(),
    axis.ticks.y    = element_blank(),
    legend.position = "none"
  ) +
  xlab("") +
  ylab("")

# Combine both plots into one side-by-side figure
p_combined_faecalibacterium_cag74 <- p_weekly + p_all + plot_layout(widths = c(3, 1))
p_combined_faecalibacterium_cag74



library(dplyr)

df <- post_treatment_samples_scores

df$cdai_change_status <- as.factor(df$cdai_change_status)

# 1. Week-wise Wilcoxon tests
wilcox_weekly_faecalibacterium <- df %>%
  group_by(Time_Point) %>%
  summarise(
    P_value = wilcox.test(
      delta_Faecalibacterium_sp_CAG_74 ~ cdai_change_status,
      exact = FALSE
    )$p.value,
    .groups = "drop"
  )

cat("\nWeek-wise Wilcoxon p-values:\n")
print(wilcox_weekly_faecalibacterium)

# 2. Across all timepoints (pooled comparison)
wilcox_all_faecalibacterium <- wilcox.test(
  delta_Faecalibacterium_sp_CAG_74 ~ cdai_change_status,
  data = df,
  exact = FALSE
)

cat("\nPooled Wilcoxon p-value:\n")
print(wilcox_all_faecalibacterium$p.value)

# 3. Patient-level average across all timepoints
overall_patient_faecalibacterium <- df %>%
  group_by(Subject_ID, cdai_change_status) %>%
  summarise(
    Mean_change = mean(
      delta_Faecalibacterium_sp_CAG_74,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

wilcox_overall_faecalibacterium <- wilcox.test(
  Mean_change ~ cdai_change_status,
  data = overall_patient_faecalibacterium,
  exact = FALSE
)

cat("\nPatient-level overall Wilcoxon p-value:\n")
print(wilcox_overall_faecalibacterium$p.value)


library(ggplot2)
library(patchwork)

# Calculate y-range for delta_Oscillibacter_sp_CAG_241
y_lim <- range(post_treatment_samples_scores$delta_Oscillibacter_sp_CAG_241, na.rm = TRUE)

# Custom colors matching figure style
group_colors <- c("0" = "#6a4b6e", "1" = "#568ee6")

# -------------------------------------------------------------------------
# 1. Left Panel: Weekly Time-points
# -------------------------------------------------------------------------
p_weekly <- ggplot(
  post_treatment_samples_scores,
  aes(
    x = as.factor(Time_Point),
    y = delta_Oscillibacter_sp_CAG_241,
    fill = as.factor(cdai_change_status)
  )
) +
  geom_boxplot() +
  scale_fill_manual(values = group_colors) +
  coord_cartesian(ylim = y_lim) +
  theme_bw() +
  theme(
    axis.text.x     = element_text(size = 15),
    axis.text.y     = element_text(size = 15),
    axis.title.y    = element_text(size = 13),
    legend.position = "none"
  ) +
  labs(
    x = "Week",
    y = expression(paste(italic("Oscillibacter"), " sp. CAG 241\nchange compared\nto baseline"))
  )

# -------------------------------------------------------------------------
# 2. Right Panel: Across All Time-points
# -------------------------------------------------------------------------
p_all <- ggplot(
  post_treatment_samples_scores,
  aes(
    x = "All",
    y = delta_Oscillibacter_sp_CAG_241,
    fill = as.factor(cdai_change_status)
  )
) +
  geom_boxplot() +
  scale_fill_manual(values = group_colors) +
  scale_x_discrete(labels = "Across all\nTime-points") +
  coord_cartesian(ylim = y_lim) +
  theme_bw() +
  theme(
    axis.text.x     = element_text(size = 13),
    axis.text.y     = element_blank(),
    axis.ticks.y    = element_blank(),
    legend.position = "none"
  ) +
  xlab("") +
  ylab("")

# Combine both plots into one side-by-side figure
p_combined_oscillibacter_cag241 <- p_weekly + p_all + plot_layout(widths = c(3, 1))
p_combined_oscillibacter_cag241


library(dplyr)

df <- post_treatment_samples_scores

df$cdai_change_status <- as.factor(df$cdai_change_status)

# 1. Week-wise Wilcoxon tests
wilcox_weekly_oscillibacter <- df %>%
  group_by(Time_Point) %>%
  summarise(
    P_value = wilcox.test(
      delta_Oscillibacter_sp_CAG_241 ~ cdai_change_status,
      exact = FALSE
    )$p.value,
    .groups = "drop"
  )

cat("\nWeek-wise Wilcoxon p-values:\n")
print(wilcox_weekly_oscillibacter)

# 2. Across all timepoints (pooled comparison)
wilcox_all_oscillibacter <- wilcox.test(
  delta_Oscillibacter_sp_CAG_241 ~ cdai_change_status,
  data = df,
  exact = FALSE
)

cat("\nPooled Wilcoxon p-value:\n")
print(wilcox_all_oscillibacter$p.value)

# 3. Patient-level average across all timepoints
overall_patient_oscillibacter <- df %>%
  group_by(Subject_ID, cdai_change_status) %>%
  summarise(
    Mean_change = mean(
      delta_Oscillibacter_sp_CAG_241,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

wilcox_overall_oscillibacter <- wilcox.test(
  Mean_change ~ cdai_change_status,
  data = overall_patient_oscillibacter,
  exact = FALSE
)

cat("\nPatient-level overall Wilcoxon p-value:\n")
print(wilcox_overall_oscillibacter$p.value)


