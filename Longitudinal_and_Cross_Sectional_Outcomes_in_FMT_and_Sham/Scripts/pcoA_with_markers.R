## ============================================================
## Fig. K  PCoA of post-treatment microbiome change vs baseline
##         + PERMANOVA (exact R2 and P) for each variable
## Source objects come from the workspace 261001_CDFMT (1).RData
## ============================================================
library(vegan)      # adonis2
library(ade4)       # dudi.pco  (only used for the optional re-computation)
library(ggplot2)
library(patchwork)
library(scales)     # squish

load("CDFMT_analysis.RData")   # adjust path / file name if needed

## ---- 1. Data -------------------------------------------------------------
## pco_species_change : A1/A2 = first two PCoA axes (53 post-treatment samples)
##                      + FCP/CRP/CDAI change, response, Group (A = FMT, B = Sham)
## ranked_euclidean_dist_matrix : the 53 x 53 distance matrix the PCoA was built on
d  <- pco_species_change
dm <- as.matrix(ranked_euclidean_dist_matrix)[rownames(d), rownames(d)]

## optional check: the stored A1/A2 are the PCoA of that matrix (up to sign)
# pco <- dudi.pco(as.dist(dm), scannf = FALSE, nf = 3)
# stopifnot(all(abs(abs(cor(pco$li$A1, d$A1)) - 1) < 1e-6))

d$Treatment <- factor(d$Group, levels = c("B", "A"), labels = c("Sham", "FMT"))
d$Response  <- factor(d$response, levels = c("0", "1"),
                      labels = c("No Response", "Response"))

## log2 fold change of CRP (post / baseline), used only for the colour scale
sid          <- sub("-(12|28|52)-week$", "", rownames(d))
crp_base     <- CRP_measurements[paste0(sid, "-0-week"), "CRP"]
crp_post     <- CRP_measurements[rownames(d), "CRP"]
d$logCRP_chg <- log2(crp_post / crp_base)

## ---- 2. PERMANOVA (exact R2 and P) -----------------------------------------
set.seed(1)                       # permutation P-values are reproducible
nperm <- 9999

run_permanova <- function(var, label) {
  keep <- !is.na(d[[var]])
  dat  <- data.frame(x = d[[var]][keep])
  dd   <- as.dist(dm[keep, keep])
  a    <- adonis2(dd ~ x, data = dat, permutations = nperm)
  data.frame(Variable = label, n = sum(keep),
             R2 = a$R2[1], F = a$F[1], P = a$`Pr(>F)`[1])
}

res <- rbind(
  run_permanova("Treatment",   "Treatment arm"),
  run_permanova("Response",    "Response status"),
  run_permanova("CDAI_change", "CDAI change"),
  run_permanova("FCP_change",  "FCP change"),
  run_permanova("CRP_change",  "CRP change")
)
res$R2 <- round(res$R2, 4); res$F <- round(res$F, 3)
print(res)
write.csv(res, "figK_permanova_results.csv", row.names = FALSE)

## NOTE: the 53 samples come from 22 patients (12/28/52 weeks). The numbers above
## use free permutation (matches the published figure). A sensitivity analysis that
## keeps each patient's samples together:
# d$patient <- sid
# adonis2(dd ~ x, data = dat, permutations =
#         how(nperm = 9999, plots = Plots(strata = d$patient[keep], type = "free")))

## ---- 3. Plot ----------------------------------------------------------------
ttl <- function(lbl) {
  r <- res[res$Variable == lbl, ]
  sprintf("R-Squared: %.2f, P = %.4f", r$R2, r$P)
}

base_theme <- theme_bw(base_size = 12) +
  theme(plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
        legend.position = "bottom", legend.title = element_blank(),
        panel.grid.minor = element_blank())

cat_plot <- function(var, lbl, cols) {
  ggplot(d, aes(A1, A2, colour = .data[[var]])) +
    geom_point(size = 3) + scale_colour_manual(values = cols) +
    labs(title = ttl(lbl), x = "A1", y = "A2") + base_theme
}
num_plot <- function(var, lbl, lim, stat_lbl = lbl) {
  ggplot(d, aes(A1, A2, colour = .data[[var]])) +
    geom_point(size = 3) +
    scale_colour_gradient(low = "#66FF33", high = "#A01010",
                          limits = lim, oob = squish, na.value = "grey50") +
    labs(title = ttl(stat_lbl), x = "A1", y = "A2") +
    base_theme + theme(legend.key.width = unit(1.2, "cm"))
}

p1 <- cat_plot("Treatment", "Treatment arm",   c(Sham = "#8B1A5C", FMT = "#A020F0"))
p2 <- cat_plot("Response",  "Response status", c("No Response" = "#8B1A1A", Response = "#6495ED"))
p3 <- num_plot("CDAI_change", "CDAI change", c(-200, 0))
p4 <- num_plot("FCP_change",  "FCP change",  c(-1000, 0))
p5 <- num_plot("logCRP_chg",  "log CRP change", c(-6, 2), stat_lbl = "CRP change")

figK <- (p1 | p2 | p3 | p4 | p5) +
  plot_annotation(title = "Association of microbiome change compared to baseline and treatment, clinical response and change in inflammation markers",
                  theme = theme(plot.title = element_text(size = 11, hjust = 0.5)))
ggsave("figK_regenerated.pdf", figK, width = 20, height = 5)
ggsave("figK_regenerated.png", figK, width = 20, height = 5, dpi = 300)
figK
