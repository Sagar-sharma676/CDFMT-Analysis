library(vegan)
library(psych)
library(pcaPP)
library(beanplot)
library(adegraphics)

FMT_CDED <- rownames(CDFMT_75samples_Scores[CDFMT_75samples_Scores$Group == "A",])
SHAM_CDED <- rownames(CDFMT_75samples_Scores[CDFMT_75samples_Scores$Group == "B",])
Remission <- rownames(post_treatment_samples_scores[post_treatment_samples_scores$CDAI_Score<=150,])
NonRemission <- rownames(post_treatment_samples_scores[post_treatment_samples_scores$CDAI_Score>150,])

v_GroupRename <- c("FMT+CDED (Pre)","FMT+CDED (Post)","SHAM+CDED (Pre)","SHAM+CDED (Post)")
names(v_GroupRename) <- c("A_Pre","A_Post","B_Pre","B_Post")

kendall_dist_all_samples <- as.matrix(1-cor.fk(t(df_mpa3_species_profile[,setdiff(colnames(df_mpa3_species_profile),"Consortia_Score")])))
bray_dist_all_samples <- as.matrix(vegdist(df_mpa3_species_profile[,setdiff(colnames(df_mpa3_species_profile),"Consortia_Score")],method="bray"))

kendall_dist_CDAI_negative <- as.matrix(1-cor.fk(t(df_mpa3_species_profile[,CDAI_Negative_AllSample_Markers])))
bray_dist_CDAI_negative <- as.matrix(vegdist(df_mpa3_species_profile[,CDAI_Negative_AllSample_Markers],method="bray"))

kendall_dist_Response_Group <- as.matrix(1-cor.fk(t(df_mpa3_species_profile[,select_Negative_Markers])))
bray_dist_Response_Group <- as.matrix(vegdist(df_mpa3_species_profile[,select_Negative_Markers],method="bray"))

sample_baseline_donor_mapping$donor_1_bray_distance <- NA
sample_baseline_donor_mapping$donor_2_bray_distance <- NA
sample_baseline_donor_mapping$b_donor_1_bray_distance <- NA
sample_baseline_donor_mapping$b_donor_2_bray_distance <- NA

sample_baseline_donor_mapping$donor_1_kendall_distance <- NA
sample_baseline_donor_mapping$donor_2_kendall_distance <- NA
sample_baseline_donor_mapping$b_donor_1_kendall_distance <- NA
sample_baseline_donor_mapping$b_donor_2_kendall_distance <- NA

sample_baseline_donor_mapping$donor_1_bray_distance_CDAI_negative <- NA
sample_baseline_donor_mapping$donor_2_bray_distance_CDAI_negative <- NA
sample_baseline_donor_mapping$b_donor_1_bray_distance_CDAI_negative <- NA
sample_baseline_donor_mapping$b_donor_2_bray_distance_CDAI_negative <- NA

sample_baseline_donor_mapping$donor_1_kendall_distance_CDAI_negative <- NA
sample_baseline_donor_mapping$donor_2_kendall_distance_CDAI_negative <- NA
sample_baseline_donor_mapping$b_donor_1_kendall_distance_CDAI_negative <- NA
sample_baseline_donor_mapping$b_donor_2_kendall_distance_CDAI_negative <- NA

sample_baseline_donor_mapping$donor_1_bray_distance_Response_Group <- NA
sample_baseline_donor_mapping$donor_2_bray_distance_Response_Group<- NA
sample_baseline_donor_mapping$b_donor_1_bray_distance_Response_Group <- NA
sample_baseline_donor_mapping$b_donor_2_bray_distance_Response_Group <- NA

sample_baseline_donor_mapping$donor_1_kendall_distance_Response_Group <- NA
sample_baseline_donor_mapping$donor_2_kendall_distance_Response_Group <- NA
sample_baseline_donor_mapping$b_donor_1_kendall_distance_Response_Group <- NA
sample_baseline_donor_mapping$b_donor_2_kendall_distance_Response_Group <- NA

for(i in 1:nrow(sample_baseline_donor_mapping))
{
	print(i)
	sample_baseline_donor_mapping[i,"donor_1_kendall_distance"] <- kendall_dist_all_samples[rownames(sample_baseline_donor_mapping)[i],sample_baseline_donor_mapping[i,2]]
	sample_baseline_donor_mapping[i,"donor_2_kendall_distance"] <- kendall_dist_all_samples[
	rownames(sample_baseline_donor_mapping)[i],sample_baseline_donor_mapping[i,3]]
	sample_baseline_donor_mapping[i,"b_donor_1_kendall_distance"] <- kendall_dist_all_samples[sample_baseline_donor_mapping[i,1],sample_baseline_donor_mapping[i,2]]
	sample_baseline_donor_mapping[i,"b_donor_2_kendall_distance"] <- kendall_dist_all_samples[sample_baseline_donor_mapping[i,1],sample_baseline_donor_mapping[i,3]]
	
	sample_baseline_donor_mapping[i,"donor_1_bray_distance"] <- bray_dist_all_samples[rownames(sample_baseline_donor_mapping)[i],sample_baseline_donor_mapping[i,2]]
	sample_baseline_donor_mapping[i,"donor_2_bray_distance"] <- bray_dist_all_samples[
	rownames(sample_baseline_donor_mapping)[i],sample_baseline_donor_mapping[i,3]]
	sample_baseline_donor_mapping[i,"b_donor_1_bray_distance"] <- bray_dist_all_samples[sample_baseline_donor_mapping[i,1],sample_baseline_donor_mapping[i,2]]
	sample_baseline_donor_mapping[i,"b_donor_2_bray_distance"] <- bray_dist_all_samples[sample_baseline_donor_mapping[i,1],sample_baseline_donor_mapping[i,3]]
	
	sample_baseline_donor_mapping[i,"donor_1_kendall_distance_CDAI_negative"] <- kendall_dist_CDAI_negative[rownames(sample_baseline_donor_mapping)[i],sample_baseline_donor_mapping[i,2]]
	sample_baseline_donor_mapping[i,"donor_2_kendall_distance_CDAI_negative"] <- kendall_dist_CDAI_negative[
	rownames(sample_baseline_donor_mapping)[i],sample_baseline_donor_mapping[i,3]]
	sample_baseline_donor_mapping[i,"b_donor_1_kendall_distance_CDAI_negative"] <- kendall_dist_CDAI_negative[sample_baseline_donor_mapping[i,1],sample_baseline_donor_mapping[i,2]]
	sample_baseline_donor_mapping[i,"b_donor_2_kendall_distance_CDAI_negative"] <- kendall_dist_CDAI_negative[sample_baseline_donor_mapping[i,1],sample_baseline_donor_mapping[i,3]]
	
	sample_baseline_donor_mapping[i,"donor_1_bray_distance_CDAI_negative"] <- bray_dist_CDAI_negative[rownames(sample_baseline_donor_mapping)[i],sample_baseline_donor_mapping[i,2]]
	sample_baseline_donor_mapping[i,"donor_2_bray_distance_CDAI_negative"] <- bray_dist_CDAI_negative[
	rownames(sample_baseline_donor_mapping)[i],sample_baseline_donor_mapping[i,3]]
	sample_baseline_donor_mapping[i,"b_donor_1_bray_distance_CDAI_negative"] <- bray_dist_CDAI_negative[sample_baseline_donor_mapping[i,1],sample_baseline_donor_mapping[i,2]]
	sample_baseline_donor_mapping[i,"b_donor_2_bray_distance_CDAI_negative"] <- bray_dist_CDAI_negative[sample_baseline_donor_mapping[i,1],sample_baseline_donor_mapping[i,3]]
	
	sample_baseline_donor_mapping[i,"donor_1_kendall_distance_Response_Group"] <- kendall_dist_all_samples[rownames(sample_baseline_donor_mapping)[i],sample_baseline_donor_mapping[i,2]]
	sample_baseline_donor_mapping[i,"donor_2_kendall_distance_Response_Group"] <- kendall_dist_all_samples[
	rownames(sample_baseline_donor_mapping)[i],sample_baseline_donor_mapping[i,3]]
	sample_baseline_donor_mapping[i,"b_donor_1_kendall_distance_Response_Group"] <- kendall_dist_all_samples[sample_baseline_donor_mapping[i,1],sample_baseline_donor_mapping[i,2]]
	sample_baseline_donor_mapping[i,"b_donor_2_kendall_distance_Response_Group"] <- kendall_dist_all_samples[sample_baseline_donor_mapping[i,1],sample_baseline_donor_mapping[i,3]]
	
	sample_baseline_donor_mapping[i,"donor_1_bray_distance_Response_Group"] <- kendall_dist_all_samples[rownames(sample_baseline_donor_mapping)[i],sample_baseline_donor_mapping[i,2]]
	sample_baseline_donor_mapping[i,"donor_2_bray_distance_Response_Group"] <- kendall_dist_all_samples[
	rownames(sample_baseline_donor_mapping)[i],sample_baseline_donor_mapping[i,3]]
	sample_baseline_donor_mapping[i,"b_donor_1_bray_distance_Response_Group"] <- kendall_dist_all_samples[sample_baseline_donor_mapping[i,1],sample_baseline_donor_mapping[i,2]]
	sample_baseline_donor_mapping[i,"b_donor_2_bray_distance_Response_Group"] <- kendall_dist_all_samples[sample_baseline_donor_mapping[i,1],sample_baseline_donor_mapping[i,3]]
	
}

sample_baseline_donor_mapping$donor_proximity_all_taxa_kendall <- apply(sample_baseline_donor_mapping[,c("donor_1_kendall_distance","donor_2_kendall_distance","b_donor_1_kendall_distance","b_donor_2_kendall_distance")],1,function(x)(min(x[3],x[4])-min(x[1],x[2])))

sample_baseline_donor_mapping$donor_proximity_all_taxa_bray <- apply(sample_baseline_donor_mapping[,c("donor_1_bray_distance","donor_2_bray_distance","b_donor_1_bray_distance","b_donor_2_bray_distance")],1,function(x)(min(x[3],x[4])-min(x[1],x[2])))

sample_baseline_donor_mapping$donor_proximity_all_taxa_kendall_CDAI_negative <- apply(sample_baseline_donor_mapping[,c("donor_1_kendall_distance_CDAI_negative","donor_2_kendall_distance_CDAI_negative","b_donor_1_kendall_distance_CDAI_negative","b_donor_2_kendall_distance_CDAI_negative")],1,function(x)(min(x[3],x[4])-min(x[1],x[2])))

sample_baseline_donor_mapping$donor_proximity_all_taxa_bray_CDAI_negative <- apply(sample_baseline_donor_mapping[,c("donor_1_bray_distance_CDAI_negative","donor_2_bray_distance_CDAI_negative","b_donor_1_bray_distance_CDAI_negative","b_donor_2_bray_distance_CDAI_negative")],1,function(x)(min(x[3],x[4])-min(x[1],x[2])))

boxplot(apply(bray_dist_all_samples[intersect(FMT_CDED,week_0),intersect(FMT_CDED,week_0)],1,function(x)(mean(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(FMT_CDED,week_12),intersect(FMT_CDED,week_12)],1,function(x)(mean(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(FMT_CDED,week_28),intersect(FMT_CDED,week_28)],1,function(x)(mean(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(FMT_CDED,week_28),intersect(FMT_CDED,week_52)],1,function(x)(mean(x[!is.na(x)]))))

boxplot(apply(bray_dist_all_samples[intersect(SHAM_CDED,week_0),intersect(SHAM_CDED,week_0)],1,function(x)(mean(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(SHAM_CDED,week_12),intersect(SHAM_CDED,week_12)],1,function(x)(mean(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(SHAM_CDED,week_28),intersect(SHAM_CDED,week_28)],1,function(x)(mean(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(SHAM_CDED,week_28),intersect(SHAM_CDED,week_52)],1,function(x)(mean(x[!is.na(x)]))))

beanplot(apply(bray_dist_all_samples[intersect(FMT_CDED,week_0),intersect(FMT_CDED,week_0)],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(SHAM_CDED,week_0),intersect(SHAM_CDED,week_0)],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(FMT_CDED,week_12),intersect(FMT_CDED,week_12)],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(SHAM_CDED,week_12),intersect(SHAM_CDED,week_12)],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(FMT_CDED,week_28),intersect(FMT_CDED,week_28)],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(SHAM_CDED,week_28),intersect(SHAM_CDED,week_28)],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(FMT_CDED,week_52),intersect(FMT_CDED,week_52)],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(SHAM_CDED,week_52),intersect(SHAM_CDED,week_52)],1,function(x)(median(x[!is.na(x)]))),side="both",what=c(1,1,1,0),col=list("cornflowerblue","firebrick4"),border="black")

boxplot(apply(bray_dist_all_samples[intersect(Responder,week_0),intersect(Responder,week_0)],1,function(x)(mean(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(Responder,week_12),intersect(Responder,week_12)],1,function(x)(mean(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(Responder,week_28),intersect(Responder,week_28)],1,function(x)(mean(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(Responder,week_28),intersect(Responder,week_52)],1,function(x)(mean(x[!is.na(x)]))))

boxplot(apply(bray_dist_all_samples[intersect(NonResponder,week_0),intersect(NonResponder,week_0)],1,function(x)(mean(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(NonResponder,week_12),intersect(NonResponder,week_12)],1,function(x)(mean(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(NonResponder,week_28),intersect(NonResponder,week_28)],1,function(x)(mean(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(NonResponder,week_28),intersect(NonResponder,week_52)],1,function(x)(mean(x[!is.na(x)]))))

library(beanplot)
beanplot(apply(bray_dist_all_samples[intersect(Responder,week_12),intersect(Responder,week_12)],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(NonResponder,week_12),intersect(NonResponder,week_12)],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(Responder,week_28),intersect(Responder,week_28)],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(NonResponder,week_28),intersect(NonResponder,week_28)],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(Responder,week_52),intersect(Responder,week_52)],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(NonResponder,week_52),intersect(NonResponder,week_52)],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[Responder,Responder],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[NonResponder,NonResponder],1,function(x)(median(x[!is.na(x)]))),side="both",what=c(1,1,1,0),col=list("cornflowerblue","firebrick4"),border="black",cex.axis=1.5,names=c("","","",""))

wilcox.test(apply(bray_dist_all_samples[Responder,Responder],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[NonResponder,NonResponder],1,function(x)(median(x[!is.na(x)]))))

wilcox.test(apply(bray_dist_all_samples[intersect(Responder,week_52),intersect(Responder,week_52)],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(NonResponder,week_52),intersect(NonResponder,week_52)],1,function(x)(median(x[!is.na(x)]))))

wilcox.test(apply(bray_dist_all_samples[intersect(Responder,week_28),intersect(Responder,week_28)],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(NonResponder,week_28),intersect(NonResponder,week_28)],1,function(x)(median(x[!is.na(x)]))))

wilcox.test(apply(bray_dist_all_samples[intersect(Responder,week_12),intersect(Responder,week_12)],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(NonResponder,week_12),intersect(NonResponder,week_12)],1,function(x)(median(x[!is.na(x)]))))

beanplot(apply(bray_dist_all_samples[intersect(Remission,week_12),intersect(Remission,week_12)],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(NonRemission,week_12),intersect(NonRemission,week_12)],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(Remission,week_28),intersect(Remission,week_28)],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(NonRemission,week_28),intersect(NonRemission,week_28)],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(Remission,week_52),intersect(Remission,week_52)],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[intersect(NonRemission,week_52),intersect(NonRemission,week_52)],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[Remission,Remission],1,function(x)(median(x[!is.na(x)]))),apply(bray_dist_all_samples[NonRemission,NonRemission],1,function(x)(median(x[!is.na(x)])))
,side="both",what=c(1,1,1,0),col=list("aquamarine","brown"),border="black",overalline="median",cex.axis=1.5,names=c("","","",""))

pco_bray_75samples$Group_New <- as.character(v_GroupRename[pco_bray_75samples$Group])

s.class(pco_bray_75samples[pco_bray_75samples$Group %in% c("A_Pre","A_Post"),1:2],as.factor(pco_bray_75samples[pco_bray_75samples$Group %in% c("A_Pre","A_Post"),"Group_New"]),col=c("cornflowerblue","chocolate3"),plabels.col="black",plabels.cex=1.5)

s.class(pco_bray_75samples[pco_bray_75samples$Group %in% c("B_Pre","B_Post"),1:2],as.factor(pco_bray_75samples[pco_bray_75samples$Group %in% c("B_Pre","B_Post"),"Group_New"]),col=c("cornflowerblue","chocolate3"),plabels.col="black",plabels.cex=2)

pco_Kendall_75Samples$Group_New <- as.character(v_GroupRename[pco_Kendall_75Samples$Group])

s.class(pco_Kendall_75Samples[pco_Kendall_75Samples$Group %in% c("A_Pre","A_Post"),1:2],as.factor(pco_Kendall_75Samples[pco_Kendall_75Samples$Group %in% c("A_Pre","A_Post"),"Group_New"]),col=c("cornflowerblue","chocolate3"),plabels.col="black",plabels.cex=1.5)