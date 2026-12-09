library(ggplot2)
# install.packages("ggrepel") # Run this once if you don't have it installed
library(ggrepel)

# 1. Prepare the data (converting to upward trend by multiplying by -1)
df_plot <- df_donor_results
df_plot$Donor_ID <- rownames(df_plot)

# Convert your change variables to decrease variables (flips trend upward)
# NOTE: Replace the hypothetical week variables below with your actual column names
df_plot$decrease_all <- -1 * df_plot$mean_change_CDAI
df_plot$decrease_wk12 <- -1 * df_plot$mean_change_CDAI # Replace with actual Week 12 variable
df_plot$decrease_wk28 <- -1 * df_plot$mean_change_CDAI # Replace with actual Week 28 variable
df_plot$decrease_wk52 <- -1 * df_plot$mean_change_CDAI # Replace with actual Week 52 variable

# 2. Create a reusable function for a single plot
plot_single_timepoint <- function(data, x_col, plot_title) {
  ggplot(data, aes(x = .data[[x_col]], y = predicted_increase)) +
    geom_smooth(method = "lm", color = "blue", fill = "grey70", alpha = 0.5, size = 1) +
    geom_point(color = "black", size = 2) +
    
    # ggrepel ensures the "D" is never cut off at the edges
    geom_text_repel(aes(label = Donor_ID), color = "darkblue", size = 6, 
                    point.padding = 0.5, box.padding = 0.5) +
    
    coord_cartesian(ylim = c(-0.75, 0.75)) +
    scale_y_continuous(breaks = c(-0.5, 0.0, 0.5)) +
    # Expand X-axis margins by 15% to give labels breathing room
    scale_x_continuous(expand = expansion(mult = 0.15)) +
    
    theme_bw() +
    ggtitle(plot_title) +
    labs(y = "Mean Donor Scores\n(All Samples)", x = "Mean CDAI Decrease") +
    theme(
      plot.title = element_text(size = 18, hjust = 0.5, color = "black"),
      axis.title.y = element_text(face = "bold", size = 14),
      axis.text = element_text(size = 14, color = "black"),
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_blank()
    )
}

# 3. Generate and print each plot individually

# Plot 1: All time points
p1 <- plot_single_timepoint(df_plot, "decrease_all", "All time points")
print(p1)

# Plot 2: Week-12
p2 <- plot_single_timepoint(df_plot, "decrease_wk12", "Week-12")
print(p2)

# Plot 3: Week-28
p3 <- plot_single_timepoint(df_plot, "decrease_wk28", "Week-28")
print(p3)

# Plot 4: Week-52
p4 <- plot_single_timepoint(df_plot, "decrease_wk52", "Week-52")
print(p4)
