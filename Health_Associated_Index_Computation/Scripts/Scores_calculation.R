
setwd("G:\\My Drive\\CD_FMT")

library(vegan)
library(ggplot2)
library(dplyr)
library(tidyr)

### data is combined_df_donor_patients_dhakan_kaur 

combined_df_donor_patients_dhakan_kaur[is.na(combined_df_donor_patients_dhakan_kaur)] <- 0
dim(combined_df_donor_patients_dhakan_kaur)
which(is.na(combined_df_donor_patients_dhakan_kaur) == T)

combined_df_donor_patients_dhakan_kaur_TSS <-  combined_df_donor_patients_dhakan_kaur/rowSums(combined_df_donor_patients_dhakan_kaur) 


############################
## 1. Shannon Score
############################
ShannonIndexOverall <- as.data.frame(diversity(combined_df_donor_patients_dhakan_kaur_TSS,index = "shannon"))
colnames(ShannonIndexOverall) <- "Shannon"

############################
## 2. Dysbiosis Score
############################

dysbiosis_score <- function(data,control_group)
{
  dist_mat <- as.matrix(vegdist(data,method="bray"))
  diag(dist_mat) <- NA
  dysbiosis_score <- apply(dist_mat[,control_group],1,function(x)(median(x[!is.na(x)])))
  return(dysbiosis_score)
}

dysbiosis_score_overall <- dysbiosis_score(combined_df_donor_patients_dhakan_kaur_TSS,dhakan_kaur_samples)

AllScoresCombined <- data.frame(Shannon = ShannonIndexOverall$Shannon,Dysbiosis_score = dysbiosis_score_overall, row.names = rownames(ShannonIndexOverall))

############################
## 3. HACK-Top17-Score
############################

load("SpeciesScores_20241021.RData")

hack_top_17 <- function(data)
{
  hack_top_17 <- rownames(SpeciesScores_20241021)[1:17]
  
  hack_top_17_score <- rowSums(apply(data[,intersect(colnames(data),hack_top_17)],2,rank_scale))
  
  return(hack_top_17_score)
}

hack_top17_score <- hack_top_17(combined_df_donor_patients_dhakan_kaur_TSS)

AllScoresCombined$HACK_Top17_Score <- hack_top17_score

############################
## 4. CGMS Score
############################

CGMS_overall <- as.data.frame(apply(combined_df_donor_patients_dhakan_kaur_TSS[,intersect(colnames(combined_df_donor_patients_dhakan_kaur_TSS),rownames(DegreeDetectedCorePropertiesAll))],2,rank_scale) %*% as.matrix(DegreeDetectedCorePropertiesAll[intersect(colnames(combined_df_donor_patients_dhakan_kaur_TSS),rownames(DegreeDetectedCorePropertiesAll)),]))

CGMS_filtered <- CGMS_overall[, "Degree", drop = FALSE]
colnames(CGMS_filtered) <- "CGMS"

AllScoresCombined$CGMS <- CGMS_filtered$CGMS

############################
## 5. Butyrate-Score
############################

Combined_df_Butyrate_species <-
  intersect(colnames(combined_df_donor_patients_dhakan_kaur_TSS),
            butyrate_species)

Overall_Butyrate_df <-
  data.frame(
    Sample = rownames(combined_df_donor_patients_dhakan_kaur_TSS),
    Butyrate_rowsum =
      rowSums(
        combined_df_donor_patients_dhakan_kaur_TSS[,Combined_df_Butyrate_species]))

AllScoresCombined$Butyrate_score <- Overall_Butyrate_df$Butyrate_rowsum

############################
## 6. Oscilli–Methano Score
############################
Combined_df_Oscilli_Methano_species <-
  colnames(combined_df_donor_patients_dhakan_kaur_TSS)[
    grepl(paste(Oscilli_Methano_species, collapse="|"),
          colnames(combined_df_donor_patients_dhakan_kaur_TSS),
          ignore.case=TRUE)]

Overall_Oscilli_Methano_df <-
  data.frame(
    Sample = rownames(combined_df_donor_patients_dhakan_kaur_TSS),
    Oscilli_Methano = rowSums(combined_df_donor_patients_dhakan_kaur_TSS[,Combined_df_Oscilli_Methano_species]))

AllScoresCombined$Oscilli_Methano_Score <- Overall_Oscilli_Methano_df$Oscilli_Methano

############################
## 7. Entero-Fuso Score
############################

Combined_df_EnteroFuso_species <-
  colnames(combined_df_donor_patients_dhakan_kaur_TSS)[
    grep(paste(Entero_Fuso_species, collapse="|"),
         colnames(combined_df_donor_patients_dhakan_kaur_TSS),
         ignore.case=TRUE)]

Overall_EnteroFuso_df <-
  data.frame(
    Sample = rownames(combined_df_donor_patients_dhakan_kaur_TSS),
    Entero_Fuso = rowSums(combined_df_donor_patients_dhakan_kaur_TSS[,Combined_df_EnteroFuso_species]))

AllScoresCombined$Entero_Fuso_Score <- Overall_EnteroFuso_df$Entero_Fuso

############################
## 8. GMWI2 
############################

GMWI2_overall <- read.csv("combined_df_donor_patients_dhakan_kaur_TSS_GMWI2_scores.csv", row.names = 1)

AllScoresCombined$GMWI2 <- GMWI2_overall$GMWI2

AllScoresCombined$category <- NA
AllScoresCombined$category[1:24] <- "donor"
AllScoresCombined$category[25:99] <- "patient"
AllScoresCombined$category[100:217] <- "reference_controls"

save(AllScoresCombined, file = "AllScoresCombined_Donor_Patient_RefControls.RData")

####################################
## Combined df All Scores Rank Scaled
######################################

AllScoresCombined_RankScaled <- as.data.frame(apply(AllScoresCombined,2,rank_scale))

AllScoresCombined_RankScaled$category <- NA
AllScoresCombined_RankScaled$category[1:24] <- "donor"
AllScoresCombined_RankScaled$category[25:99] <- "patient"
AllScoresCombined_RankScaled$category[100:217] <- "reference_controls"

save(AllScoresCombined_RankScaled, file = "AllScoresCombined_RankScaled.RData")



