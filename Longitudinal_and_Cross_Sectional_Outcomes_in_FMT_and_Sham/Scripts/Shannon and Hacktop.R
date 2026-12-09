#### shannon chnage line plot 

CDFMT_75samples_Scores <- read.csv(
  "CDFMT_75samples_Scores.csv",
  row.names = 1,
  header = TRUE
)

library(ggplot2)
library(dplyr)
library(tidyr)

# =====================================================
#  Data
# =====================================================
df <- CDFMT_75samples_Scores
df$Time_Point <- factor(df$Time_Point, levels = c("0_week", "12_week", "28_week", "52_week"))
df$Group      <- factor(df$Group)
tps <- levels(df$Time_Point)

# =====================================================
# 1. Plain figure (no p-values on it)
# =====================================================
pd <- position_dodge(width = 0.3)

p_shannon <- ggplot(df, aes(x = Time_Point, y = Shannon, color = Group, group = Group)) +
  stat_summary(fun = mean, geom = "line",  position = pd, linewidth = 0.8) +
  stat_summary(fun = mean, geom = "point", size = 5, position = pd) +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.4, position = pd) +
  scale_color_manual(values = c("A" = "#2C7FB8", "B" = "#E64B35"),
                     labels = c("A" = "FMT + CDED", "B" = "Sham + CDED")) +
  scale_x_discrete(labels = c("0", "12", "28", "52")) +
  coord_cartesian(ylim = c(0.25, 0.8)) +
  labs(x = "Week", y = "Shannon diversity") +
  theme_bw() +
  theme(axis.text  = element_text(size = 15, color = "black"),
        axis.title = element_text(size = 15, color = "black"),
        legend.title = element_blank(),
        legend.text  = element_text(size = 13),
        panel.grid.minor = element_blank())
print(p_shannon)

# =====================================================
# 2. BETWEEN arms: A vs B at each time point (Wilcoxon rank-sum, unpaired)
# =====================================================
between <- do.call(rbind, lapply(tps, function(t) {
  d <- df[df$Time_Point == t & !is.na(df$Shannon), ]
  w <- suppressWarnings(wilcox.test(Shannon ~ Group, data = d))
  data.frame(Time_Point = t, nA = sum(d$Group == "A"), nB = sum(d$Group == "B"),
             p = w$p.value)
}))
between$p.adj <- p.adjust(between$p, method = "BH")

cat("\n==== BETWEEN ARMS (A vs B, Wilcoxon rank-sum) ====\n")
print(between, digits = 3, row.names = FALSE)

# =====================================================
# 3. WITHIN each arm: all time-point pairs (Wilcoxon signed-rank, paired by subject)
# =====================================================
wide <- df %>%
  select(Subject_ID, Group, Time_Point, Shannon) %>%
  pivot_wider(names_from = Time_Point, values_from = Shannon)

within <- do.call(rbind, lapply(levels(df$Group), function(g) {
  sub <- wide %>% filter(Group == g)
  do.call(rbind, lapply(combn(tps, 2, simplify = FALSE), function(tp) {
    x <- sub[complete.cases(sub[, tp]), ]
    if (nrow(x) < 2 || all(x[[tp[1]]] == x[[tp[2]]])) return(NULL)
    w <- suppressWarnings(wilcox.test(x[[tp[1]]], x[[tp[2]]], paired = TRUE))
    data.frame(Group = g, group1 = tp[1], group2 = tp[2], n_pairs = nrow(x), p = w$p.value)
  }))
})) %>%
  group_by(Group) %>%
  mutate(p.adj = p.adjust(p, method = "BH")) %>%    # across the 6 pairs within each arm
  ungroup()

cat("\n==== WITHIN ARM (Wilcoxon signed-rank, paired by Subject_ID) ====\n")
print(as.data.frame(within), digits = 3, row.names = FALSE)

# Compact view: each week vs week 0
cat("\n==== WITHIN ARM: each week vs week 0 ====\n")
print(as.data.frame(within %>% filter(group1 == "0_week")), digits = 3, row.names = FALSE)


######  Hacktop 17 lineplot 


library(ggplot2)
library(dplyr)

# =====================================================
# 0. Data
# =====================================================
var <- "hack_top_17"            # change to analyse another score column

df <- CDFMT_75samples_Scores
df$Time_Point <- factor(df$Time_Point, levels = c("0_week", "12_week", "28_week", "52_week"))
df$Group      <- factor(df$Group)
df$value      <- df[[var]]
df            <- df[!is.na(df$value), ]
tps <- levels(df$Time_Point)

# =====================================================
# 1. Plain figure (no p-values on it); delete print(p_plot) if you don't want it
# =====================================================
pd <- position_dodge(width = 0.3)

p_plot <- ggplot(df, aes(x = Time_Point, y = value, color = Group, group = Group)) +
  stat_summary(fun = mean, geom = "line",  position = pd, linewidth = 0.8) +
  stat_summary(fun = mean, geom = "point", size = 5, position = pd) +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.4, position = pd) +
  scale_color_manual(values = c("A" = "#2C7FB8", "B" = "#E64B35"),
                     labels = c("A" = "FMT + CDED", "B" = "Sham + CDED")) +
  scale_x_discrete(labels = c("0", "12", "28", "52")) +
  coord_cartesian(ylim = c(0.05, 0.55)) +
  labs(x = "Week", y = var) +
  theme_bw() +
  theme(axis.text  = element_text(size = 15, color = "black"),
        axis.title = element_text(size = 15, color = "black"),
        legend.title = element_blank(),
        legend.text  = element_text(size = 13),
        panel.grid.minor = element_blank())
print(p_plot)

# =====================================================
# 2. BETWEEN arms: A vs B at each week (unpaired Wilcoxon rank-sum)
# =====================================================
between <- do.call(rbind, lapply(tps, function(t) {
  a <- df$value[df$Time_Point == t & df$Group == "A"]
  b <- df$value[df$Time_Point == t & df$Group == "B"]
  if (length(a) < 2 || length(b) < 2) return(NULL)
  w <- suppressWarnings(wilcox.test(a, b))
  data.frame(Time_Point = t, nA = length(a), nB = length(b), W = unname(w$statistic), p = w$p.value)
}))
between$p.adj <- p.adjust(between$p, method = "BH")      # across the 4 weeks

cat("\n==== BETWEEN ARMS: A vs B at each week (unpaired Wilcoxon rank-sum) ====\n")
print(between, digits = 3, row.names = FALSE)

# =====================================================
# 3. WITHIN each arm: every pair of weeks (unpaired Wilcoxon rank-sum)
# =====================================================
within <- do.call(rbind, lapply(levels(df$Group), function(g) {
  do.call(rbind, lapply(combn(tps, 2, simplify = FALSE), function(tp) {
    x <- df$value[df$Group == g & df$Time_Point == tp[1]]
    y <- df$value[df$Group == g & df$Time_Point == tp[2]]
    if (length(x) < 2 || length(y) < 2) return(NULL)
    w <- suppressWarnings(wilcox.test(x, y))
    data.frame(Group = g, group1 = tp[1], group2 = tp[2],
               n1 = length(x), n2 = length(y), W = unname(w$statistic), p = w$p.value)
  }))
})) %>%
  group_by(Group) %>%
  mutate(p.adj = p.adjust(p, method = "BH")) %>%         # across the 6 pairs within each arm
  ungroup()

cat("\n==== WITHIN ARM: every pair of weeks (unpaired Wilcoxon rank-sum) ====\n")
print(as.data.frame(within), digits = 3, row.names = FALSE)

cat("\n==== WITHIN ARM: each week vs week 0 ====\n")
print(as.data.frame(within %>% filter(group1 == "0_week")), digits = 3, row.names = FALSE)




