#####  Shannon_change boxplot 


library(ggplot2)
library(dplyr)
library(rstatix)
library(patchwork)

# ------------------------------------------------------------------------------
# 1. Load & Prepare Data
# ------------------------------------------------------------------------------
post_treatment_samples_scores <- read.csv("post_treatment_samples_scores.csv", stringsAsFactors = FALSE)

# Convert cdai_change_status to factor
post_treatment_samples_scores$cdai_change_status <- as.factor(post_treatment_samples_scores$cdai_change_status)

# Set global y-limits shared across both panels
y_lim <- range(post_treatment_samples_scores$shannon_change, na.rm = TRUE)

# ------------------------------------------------------------------------------
# 2. Calculate and Print P-Values to Console (Wilcoxon Rank-Sum Test)
# ------------------------------------------------------------------------------

cat("\n==================================================================\n")
cat("          WILCOXON RANK-SUM TEST RESULTS (shannon_change)         \n")
cat("==================================================================\n\n")

# A. P-values per individual Time Point
cat("--- 1. P-values by Time Point (cdai_change_status 0 vs 1) ---\n")
pvals_by_tp <- post_treatment_samples_scores %>%
  group_by(Time_Point) %>%
  wilcox_test(shannon_change ~ cdai_change_status, exact = FALSE)

print(pvals_by_tp %>% select(Time_Point, n1, n2, statistic, p))

# B. Aggregate P-value across ALL Time Points
cat("\n--- 2. Aggregate P-value Across All Time Points (cdai_change_status 0 vs 1) ---\n")
pval_all <- post_treatment_samples_scores %>%
  wilcox_test(shannon_change ~ cdai_change_status, exact = FALSE)

print(pval_all %>% select(n1, n2, statistic, p))

cat("\n==================================================================\n\n")

# ------------------------------------------------------------------------------
#  Plot 1: Shannon Change by Time Point (Clean, No In-Plot Annotations)
# ------------------------------------------------------------------------------
p_by_timepoint <- ggplot(
  data = post_treatment_samples_scores,
  mapping = aes(
    x = Time_Point,
    y = shannon_change,
    fill = cdai_change_status
  )
) +
  geom_boxplot() +
  scale_fill_manual(
    values = c("0" = "pink4", "1" = "cornflowerblue"),
    labels = c("0" = "Non-Responder", "1" = "Responder")
  ) +
  coord_cartesian(ylim = y_lim) +
  theme_bw() +
  theme(
    axis.text.x  = element_text(size = 15, color = "black"),
    axis.text.y  = element_text(size = 15, color = "black"),
    legend.title = element_blank(),
    legend.text  = element_text(size = 12)
  ) +
  xlab("") +
  ylab("Shannon Diversity Change")

# ------------------------------------------------------------------------------
#  Plot 2: Shannon Change Across All Time Points (Clean, No In-Plot Annotations)
# ------------------------------------------------------------------------------
p_all_timepoints <- ggplot(
  data = post_treatment_samples_scores,
  mapping = aes(
    x = "All",
    y = shannon_change,
    fill = cdai_change_status
  )
) +
  geom_boxplot() +
  scale_fill_manual(values = c("0" = "pink4", "1" = "cornflowerblue")) +
  scale_x_discrete(labels = "Across all\nTime-points") +
  coord_cartesian(ylim = y_lim) +
  theme_bw() +
  theme(
    axis.text.x     = element_text(size = 15, color = "black"),
    axis.text.y     = element_blank(),
    legend.position = "none"
  ) +
  xlab("") +
  ylab("")

# ------------------------------------------------------------------------------
#  Display & Save Combined Figure
# ------------------------------------------------------------------------------
combined_shannon_plot <- p_by_timepoint + p_all_timepoints + plot_layout(widths = c(3, 1))
print(combined_shannon_plot)

if (!dir.exists("figures")) dir.create("figures")
ggsave("figures/Shannon_change_by_CDAI.pdf", combined_shannon_plot, width = 9, height = 6)



##### Fig:4D Hack_top_17_change boxplot 

library(ggplot2)
library(dplyr)
library(rstatix)
library(patchwork)

# ------------------------------------------------------------------------------
#  Load & Prepare Data
# ------------------------------------------------------------------------------
post_treatment_samples_scores <- read.csv("post_treatment_samples_scores.csv", stringsAsFactors = FALSE)

# Convert cdai_change_status to factor
post_treatment_samples_scores$cdai_change_status <- as.factor(post_treatment_samples_scores$cdai_change_status)

# Set global y-limits shared across both panels
y_lim <- range(post_treatment_samples_scores$hack_top_17_change, na.rm = TRUE)

# ------------------------------------------------------------------------------
#  Calculate and Print P-Values to Console (Wilcoxon Rank-Sum Test)
# ------------------------------------------------------------------------------

cat("\n==================================================================\n")
cat("       WILCOXON RANK-SUM TEST RESULTS (hack_top_17_change)       \n")
cat("==================================================================\n\n")

# A. P-values per individual Time Point
cat("--- 1. P-values by Time Point (cdai_change_status 0 vs 1) ---\n")
pvals_by_tp <- post_treatment_samples_scores %>%
  group_by(Time_Point) %>%
  wilcox_test(hack_top_17_change ~ cdai_change_status, exact = FALSE)

print(pvals_by_tp %>% select(Time_Point, n1, n2, statistic, p))

# B. Aggregate P-value across ALL Time Points
cat("\n--- 2. Aggregate P-value Across All Time Points (cdai_change_status 0 vs 1) ---\n")
pval_all <- post_treatment_samples_scores %>%
  wilcox_test(hack_top_17_change ~ cdai_change_status, exact = FALSE)

print(pval_all %>% select(n1, n2, statistic, p))

cat("\n==================================================================\n\n")

# ------------------------------------------------------------------------------
#  Hack Top 17 Change by Time Point (Clean, No In-Plot Annotations)
# ------------------------------------------------------------------------------
p_by_timepoint <- ggplot(
  data = post_treatment_samples_scores,
  mapping = aes(
    x = Time_Point,
    y = hack_top_17_change,
    fill = cdai_change_status
  )
) +
  geom_boxplot() +
  scale_fill_manual(
    values = c("0" = "pink4", "1" = "cornflowerblue"),
    labels = c("0" = "Non-Responder", "1" = "Responder")
  ) +
  coord_cartesian(ylim = y_lim) +
  theme_bw() +
  theme(
    axis.text.x  = element_text(size = 15, color = "black"),
    axis.text.y  = element_text(size = 15, color = "black"),
    legend.title = element_blank(),
    legend.text  = element_text(size = 12)
  ) +
  xlab("") +
  ylab("HACK Top 17 Change")

# ------------------------------------------------------------------------------
#  Plot 2: Hack Top 17 Change Across All Time Points (Clean, No In-Plot Annotations)
# ------------------------------------------------------------------------------
p_all_timepoints <- ggplot(
  data = post_treatment_samples_scores,
  mapping = aes(
    x = "All",
    y = hack_top_17_change,
    fill = cdai_change_status
  )
) +
  geom_boxplot() +
  scale_fill_manual(values = c("0" = "pink4", "1" = "cornflowerblue")) +
  scale_x_discrete(labels = "Across all\nTime-points") +
  coord_cartesian(ylim = y_lim) +
  theme_bw() +
  theme(
    axis.text.x     = element_text(size = 15, color = "black"),
    axis.text.y     = element_blank(),
    legend.position = "none"
  ) +
  xlab("") +
  ylab("")

# ------------------------------------------------------------------------------
#  Display & Save Combined Figure
# ------------------------------------------------------------------------------
combined_hack_plot <- p_by_timepoint + p_all_timepoints + plot_layout(widths = c(3, 1))
print(combined_hack_plot)

if (!dir.exists("figures")) dir.create("figures")
ggsave("figures/Hack_top_17_change_by_CDAI.pdf", combined_hack_plot, width = 9, height = 6)
