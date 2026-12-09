# =====================================================
# 0. Settings
# =====================================================
use_published_50 <- FALSE      # FALSE = all 53 samples (p = 0.0028, 0.003, 0.0063, 0.01)
# TRUE  = 50 samples, drops patient 31 (p = 0.0044, 0.0047, 0.0099, 0.013)

# =====================================================
# 1. Load data and define response groups
# =====================================================
load("260217_CDFMT_Analysis.RData")

eng <- master_engraftment_df
rownames(eng) <- sub("^CDMT", "CDFMT", rownames(eng))           # fix the typo for patient 31
if (use_published_50) eng <- eng[!grepl("^CDFMT31-A-", rownames(eng)), ]

stopifnot(all(rownames(eng) %in% c(Responder, NonResponder)))   # every sample must be classified
response <- factor(ifelse(rownames(eng) %in% Responder, "Responder", "Non-responder"),
                   levels = c("Non-responder", "Responder"))
table(response)

select_strainphlan_markers <- intersect(select_Negative_Markers,
                                        names(which(colSums(eng) != 0)))
select_strainphlan_markers      # Faecalibacterium_sp_CAG_74, Roseburia_faecis, Blautia_wexlerae

# =====================================================
# 2. Scores to plot and P-values
# =====================================================
score_df <- data.frame(
  Overall                    = rowMeans(eng[, select_strainphlan_markers, drop = FALSE]),
  Faecalibacterium_sp_CAG_74 = eng$Faecalibacterium_sp_CAG_74,
  Blautia_wexlerae           = eng$Blautia_wexlerae,
  Roseburia_faecis           = eng$Roseburia_faecis
)

pvals <- sapply(score_df, function(v) wilcox.test(v ~ response, exact = FALSE)$p.value)
round(pvals, 4)

# =====================================================
# 3. Figure
# =====================================================
col_non  <- "firebrick4"
col_resp <- "cornflowerblue"

panel_titles <- c("Overall All Response-\nassociated Taxa",
                  "Faecalibacterium\nsp. CAG_74",
                  "Blautia\nwexlerae",
                  "Roseburia\nfaecis")
title_fonts <- c(1, 3, 3, 3)                       # 3 = italic

leg_text <- c("Responders (CDAI Decrease > 100)", "Non-Responders (CDAI Decrease < 100)")
leg_fill <- c(col_resp, col_non)

draw_figure <- function() {
  # 4 equal panels on top, one full-width legend row below
  layout(matrix(c(1, 2, 3, 4, 5, 5, 5, 5), nrow = 2, byrow = TRUE),
         widths = rep(1, 4), heights = c(4, 1))
  
  for (i in seq_along(score_df)) {
    par(mar = c(2, 4.5, 5.5, 0.5))
    boxplot(score_df[[i]] ~ response,
            col = c(col_non, col_resp),
            at = c(0.3, 0.7), boxwex = 0.3,            # boxes at fixed positions on a 0-1 x scale
            xlim = c(0, 1), xaxs = "i",                # x axis 0.0 to 1.0 in every panel
            ylim = c(0, 1), yaxp = c(0, 1, 5),         # y axis 0.0 to 1.0 in every panel
            xaxt = "n", las = 1, main = "",
            ylab = if (i == 1) "Engraftment Score" else "",
            font.lab = 2, cex.lab = 1.3, cex.axis = 1.2,
            medlwd = 4, whisklty = 2, staplelty = 0)
    axis(1, at = c(0.3, 0.7), labels = FALSE)
    title(main = panel_titles[i], font.main = title_fonts[i], cex.main = 1.2, line = 2.2)
    mtext(paste0("P=", signif(pvals[i], 2)), side = 3, line = 0.4, font = 2, cex = 1.1)
  }
  
  # Legend panel: shrink the text until the whole legend fits inside the panel
  par(mar = c(0, 0, 0, 0))
  plot.new()
  cex_leg <- 1.2
  repeat {
    w <- legend("center", legend = leg_text, fill = leg_fill, horiz = TRUE,
                cex = cex_leg, plot = FALSE)$rect$w
    if (w <= 0.95 || cex_leg <= 0.4) break
    cex_leg <- cex_leg - 0.05
  }
  legend("center", legend = leg_text, fill = leg_fill, horiz = TRUE,
         bty = "o", box.lwd = 2, cex = cex_leg)
}

draw_figure()                                   # show on screen
layout(1)

pdf("Engraftment_Score_Responders_vs_NonResponders.pdf", width = 12, height = 5.5)
draw_figure()
dev.off()