post_treatment_samples_scores$Roseburia_faecis <- df_delta_b_species_profile[rownames(post_treatment_samples_scores),"Roseburia_faecis"]
CDFMT_75samples_Scores$Roseburia_faecis <- df_mpa3_species_profile_ranked[rownames(CDFMT_75samples_Scores),"Roseburia_faecis"]

p_roseburia <- ggplot(CDFMT_75samples_Scores, aes(x = Time_Point, y = Roseburia_faecis, color = Group, group = Group)) +
  stat_summary(
    fun = mean,
    geom = "line",
    position = pd,
    linewidth = 0.8
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    size = 5,
    position = pd
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.4,
    position = pd
  ) +
  scale_color_manual(
    values = c(
      "A" = "#2C7FB8",
      "B" = "#E64B35"
    ),
    labels = c(
      "A" = "FMT + CDED",
      "B" = "Sham + CDED"
    )
  ) +
  # Use coord_cartesian to visually zoom without removing data points
  coord_cartesian(ylim = c(0, 0.8)) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 15, color = "black"),
    axis.text.y = element_text(size = 15, color = "black")
  )


# 2. Save the plot directly to a vector PDF
ggsave(
  filename = "Roseburia_faecis_scaled.pdf",
  plot = p_roseburia,
  width = 8,
  height = 6,
  units = "in"
)


###### FOR PREVOTELLA SP CAG 386

# 1. Assign Prevotella_sp_CAG_386 to your dataframes
post_treatment_samples_scores$Prevotella_sp_CAG_386 <- df_delta_b_species_profile[rownames(post_treatment_samples_scores), "Prevotella_sp_CAG_386"]
CDFMT_75samples_Scores$Prevotella_sp_CAG_386 <- df_mpa3_species_profile_ranked[rownames(CDFMT_75samples_Scores), "Prevotella_sp_CAG_386"]

# 2. Generate the plot
p_prevotella <- ggplot(CDFMT_75samples_Scores, aes(x = Time_Point, y = Prevotella_sp_CAG_386, color = Group, group = Group)) +
  stat_summary(
    fun = mean,
    geom = "line",
    position = pd,
    linewidth = 0.8
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    size = 5,
    position = pd
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.4,
    position = pd
  ) +
  scale_color_manual(
    values = c(
      "A" = "#2C7FB8",
      "B" = "#E64B35"
    ),
    labels = c(
      "A" = "FMT + CDED",
      "B" = "Sham + CDED"
    )
  ) +
  # Use coord_cartesian to visually zoom without removing data points
  coord_cartesian(ylim = c(0, 0.8)) +
  labs(
    y = expression(italic("Prevotella sp. CAG 386"))
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 15, color = "black"),
    axis.text.y = element_text(size = 15, color = "black"),
    axis.title.y = element_text(size = 15, color = "black")
  )

# 3. Save the plot directly to a vector PDF
ggsave(
  filename = "Prevotella_sp_CAG_386_scaled.pdf",
  plot = p_prevotella,
  width = 8,
  height = 6,
  units = "in"
)

ggsave(
  filename = "Prevotella_sp_CAG_386_scaled.jpg",
  plot = p_prevotella,
  width = 8,
  height = 6,
  units = "in",
  dpi = 3000,
  device = "jpeg"
)

#### NOW DO IT FOR BALUTIA SP CAG 52 


# 1. Assign Blautia_sp_CAG_52 to your dataframes
post_treatment_samples_scores$Blautia_sp_CAG_52 <- df_delta_b_species_profile[rownames(post_treatment_samples_scores), "Blautia_sp_CAG_52"]
CDFMT_75samples_Scores$Blautia_sp_CAG_52 <- df_mpa3_species_profile_ranked[rownames(CDFMT_75samples_Scores), "Blautia_sp_CAG_52"]

# 2. Generate the plot
p_blautia_cag52 <- ggplot(CDFMT_75samples_Scores, aes(x = Time_Point, y = Blautia_sp_CAG_52, color = Group, group = Group)) +
  stat_summary(
    fun = mean,
    geom = "line",
    position = pd,
    linewidth = 0.8
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    size = 5,
    position = pd
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.4,
    position = pd
  ) +
  scale_color_manual(
    values = c(
      "A" = "#2C7FB8",
      "B" = "#E64B35"
    ),
    labels = c(
      "A" = "FMT + CDED",
      "B" = "Sham + CDED"
    )
  ) +
  # Use coord_cartesian to visually zoom without removing data points
  coord_cartesian(ylim = c(0, 0.8)) +
  labs(
    y = expression(italic("Blautia sp. CAG 52"))
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 15, color = "black"),
    axis.text.y = element_text(size = 15, color = "black"),
    axis.title.y = element_text(size = 15, color = "black")
  )

# 3. Save the plot directly to a vector PDF
ggsave(
  filename = "Blautia_sp_CAG_52_scaled.pdf",
  plot = p_blautia_cag52,
  width = 8,
  height = 6,
  units = "in"
)


####### now do it for Balutia wexlerae 

# 1. Assign Blautia_wexlerae to your dataframes
post_treatment_samples_scores$Blautia_wexlerae <- df_delta_b_species_profile[rownames(post_treatment_samples_scores), "Blautia_wexlerae"]
CDFMT_75samples_Scores$Blautia_wexlerae <- df_mpa3_species_profile_ranked[rownames(CDFMT_75samples_Scores), "Blautia_wexlerae"]

# 2. Generate the plot
p_blautia_wexlerae <- ggplot(CDFMT_75samples_Scores, aes(x = Time_Point, y = Blautia_wexlerae, color = Group, group = Group)) +
  stat_summary(
    fun = mean,
    geom = "line",
    position = pd,
    linewidth = 0.8
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    size = 5,
    position = pd
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.4,
    position = pd
  ) +
  scale_color_manual(
    values = c(
      "A" = "#2C7FB8",
      "B" = "#E64B35"
    ),
    labels = c(
      "A" = "FMT + CDED",
      "B" = "Sham + CDED"
    )
  ) +
  # Use coord_cartesian to visually zoom without removing data points
  coord_cartesian(ylim = c(0, 0.8)) +
  labs(
    y = expression(italic("Blautia wexlerae"))
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 15, color = "black"),
    axis.text.y = element_text(size = 15, color = "black"),
    axis.title.y = element_text(size = 15, color = "black")
  )

# 3. Save the plot directly to a vector PDF
ggsave(
  filename = "Blautia_wexlerae_scaled.pdf",
  plot = p_blautia_wexlerae,
  width = 8,
  height = 6,
  units = "in"
)



####### now do the same for faecalibacterium 

# 1. Assign Faecalibacterium_sp_CAG_74 to your dataframes
post_treatment_samples_scores$Faecalibacterium_sp_CAG_74 <- df_delta_b_species_profile[rownames(post_treatment_samples_scores), "Faecalibacterium_sp_CAG_74"]
CDFMT_75samples_Scores$Faecalibacterium_sp_CAG_74 <- df_mpa3_species_profile_ranked[rownames(CDFMT_75samples_Scores), "Faecalibacterium_sp_CAG_74"]

# 2. Generate the plot
p_faecali_cag74 <- ggplot(CDFMT_75samples_Scores, aes(x = Time_Point, y = Faecalibacterium_sp_CAG_74, color = Group, group = Group)) +
  stat_summary(
    fun = mean,
    geom = "line",
    position = pd,
    linewidth = 0.8
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    size = 5,
    position = pd
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.4,
    position = pd
  ) +
  scale_color_manual(
    values = c(
      "A" = "#2C7FB8",
      "B" = "#E64B35"
    ),
    labels = c(
      "A" = "FMT + CDED",
      "B" = "Sham + CDED"
    )
  ) +
  # Use coord_cartesian to visually zoom without removing data points
  coord_cartesian(ylim = c(0, 0.8)) +
  labs(
    y = expression(italic("Faecalibacterium sp. CAG 74"))
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 15, color = "black"),
    axis.text.y = element_text(size = 15, color = "black"),
    axis.title.y = element_text(size = 15, color = "black")
  )

# 3. Save the plot directly to a vector PDF
ggsave(
  filename = "Faecalibacterium_sp_CAG_74_scaled.pdf",
  plot = p_faecali_cag74,
  width = 8,
  height = 6,
  units = "in"
)


##### now do the same for Oscillibacter_sp_CAG_241

# 1. Assign Oscillibacter_sp_CAG_241 to your dataframes
post_treatment_samples_scores$Oscillibacter_sp_CAG_241 <- df_delta_b_species_profile[rownames(post_treatment_samples_scores), "Oscillibacter_sp_CAG_241"]
CDFMT_75samples_Scores$Oscillibacter_sp_CAG_241 <- df_mpa3_species_profile_ranked[rownames(CDFMT_75samples_Scores), "Oscillibacter_sp_CAG_241"]

# 2. Generate the plot
p_oscilli_cag241 <- ggplot(CDFMT_75samples_Scores, aes(x = Time_Point, y = Oscillibacter_sp_CAG_241, color = Group, group = Group)) +
  stat_summary(
    fun = mean,
    geom = "line",
    position = pd,
    linewidth = 0.8
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    size = 5,
    position = pd
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.4,
    position = pd
  ) +
  scale_color_manual(
    values = c(
      "A" = "#2C7FB8",
      "B" = "#E64B35"
    ),
    labels = c(
      "A" = "FMT + CDED",
      "B" = "Sham + CDED"
    )
  ) +
  # Use coord_cartesian to visually zoom without removing data points
  coord_cartesian(ylim = c(0, 0.8)) +
  labs(
    y = expression(italic("Oscillibacter sp. CAG 241"))
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 15, color = "black"),
    axis.text.y = element_text(size = 15, color = "black"),
    axis.title.y = element_text(size = 15, color = "black")
  )

# 3. Save the plot directly to a vector PDF
ggsave(
  filename = "Oscillibacter_sp_CAG_241_scaled.pdf",
  plot = p_oscilli_cag241,
  width = 8,
  height = 6,
  units = "in"
)


###### now do the same for Subdoligranulum_sp_APC924_74 

# 1. Assign Subdoligranulum_sp_APC924_74 to your dataframes
post_treatment_samples_scores$Subdoligranulum_sp_APC924_74 <- df_delta_b_species_profile[rownames(post_treatment_samples_scores), "Subdoligranulum_sp_APC924_74"]
CDFMT_75samples_Scores$Subdoligranulum_sp_APC924_74 <- df_mpa3_species_profile_ranked[rownames(CDFMT_75samples_Scores), "Subdoligranulum_sp_APC924_74"]

# 2. Generate the plot
p_subdoligranulum <- ggplot(CDFMT_75samples_Scores, aes(x = Time_Point, y = Subdoligranulum_sp_APC924_74, color = Group, group = Group)) +
  stat_summary(
    fun = mean,
    geom = "line",
    position = pd,
    linewidth = 0.8
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    size = 5,
    position = pd
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.4,
    position = pd
  ) +
  scale_color_manual(
    values = c(
      "A" = "#2C7FB8",
      "B" = "#E64B35"
    ),
    labels = c(
      "A" = "FMT + CDED",
      "B" = "Sham + CDED"
    )
  ) +
  # Use coord_cartesian to visually zoom without removing data points
  coord_cartesian(ylim = c(0, 0.8)) +
  labs(
    y = expression(italic("Subdoligranulum sp. APC924 74"))
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 15, color = "black"),
    axis.text.y = element_text(size = 15, color = "black"),
    axis.title.y = element_text(size = 15, color = "black")
  )

# 3. Save the plot directly to a vector PDF
ggsave(
  filename = "Subdoligranulum_sp_APC924_74_scaled.pdf",
  plot = p_subdoligranulum,
  width = 8,
  height = 6,
  units = "in"
)


###### now do the same for Eubacterium_elegans 


# 1. Assign Eubacterium_elegans to your dataframes
post_treatment_samples_scores$Eubacterium_elegans <- df_delta_b_species_profile[rownames(post_treatment_samples_scores), "Eubacterium_elegans"]
CDFMT_75samples_Scores$Eubacterium_elegans <- df_mpa3_species_profile_ranked[rownames(CDFMT_75samples_Scores), "Eubacterium_elegans"]

# 2. Generate the plot
p_eubacterium_elegans <- ggplot(CDFMT_75samples_Scores, aes(x = Time_Point, y = Eubacterium_elegans, color = Group, group = Group)) +
  stat_summary(
    fun = mean,
    geom = "line",
    position = pd,
    linewidth = 0.8
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    size = 5,
    position = pd
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.4,
    position = pd
  ) +
  scale_color_manual(
    values = c(
      "A" = "#2C7FB8",
      "B" = "#E64B35"
    ),
    labels = c(
      "A" = "FMT + CDED",
      "B" = "Sham + CDED"
    )
  ) +
  # Use coord_cartesian to visually zoom without removing data points
  coord_cartesian(ylim = c(0, 0.8)) +
  labs(
    y = expression(italic("Eubacterium elegans"))
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 15, color = "black"),
    axis.text.y = element_text(size = 15, color = "black"),
    axis.title.y = element_text(size = 15, color = "black")
  )

# 3. Save the plot directly to a vector PDF
ggsave(
  filename = "Eubacterium_elegans_scaled.pdf",
  plot = p_eubacterium_elegans,
  width = 8,
  height = 6,
  units = "in"
)



###### now do it for eubacterium eligens 


# 1. Assign Eubacterium_eligens to your dataframes
post_treatment_samples_scores$Eubacterium_eligens <- df_delta_b_species_profile[rownames(post_treatment_samples_scores), "Eubacterium_eligens"]
CDFMT_75samples_Scores$Eubacterium_eligens <- df_mpa3_species_profile_ranked[rownames(CDFMT_75samples_Scores), "Eubacterium_eligens"]

# 2. Generate the plot
p_eubacterium_eligens <- ggplot(CDFMT_75samples_Scores, aes(x = Time_Point, y = Eubacterium_eligens, color = Group, group = Group)) +
  stat_summary(
    fun = mean,
    geom = "line",
    position = pd,
    linewidth = 0.8
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    size = 5,
    position = pd
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.4,
    position = pd
  ) +
  scale_color_manual(
    values = c(
      "A" = "#2C7FB8",
      "B" = "#E64B35"
    ),
    labels = c(
      "A" = "FMT + CDED",
      "B" = "Sham + CDED"
    )
  ) +
  # Use coord_cartesian to visually zoom without removing data points
  coord_cartesian(ylim = c(0, 0.8)) +
  labs(
    y = expression(italic("Eubacterium eligens"))
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 15, color = "black"),
    axis.text.y = element_text(size = 15, color = "black"),
    axis.title.y = element_text(size = 15, color = "black")
  )

# 3. Save the plot directly to a vector PDF
ggsave(
  filename = "Eubacterium_eligens_scaled.pdf",
  plot = p_eubacterium_eligens,
  width = 8,
  height = 6,
  units = "in"
)



