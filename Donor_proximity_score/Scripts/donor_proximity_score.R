load("G:\\My Drive\\Lab\\Projects\\IBD_CAR_Project\\CD_ED_FMT\\260131_CDFMT_Analysis.RData")
load("G:\\My Drive\\Lab\\Projects\\IBD_CAR_Project\\CD_ED_FMT\\sample_distance_baseline_donor.RData")
library(vegan)
library(ade4)


sample_baseline_donor_mapping$cluster <- pco_bray_75samples[rownames(sample_baseline_donor_mapping),"cluster"]

sample_baseline_donor_mapping <- sample_baseline_donor_mapping[grep("CDFMT18|CDFMT4",rownames(sample_baseline_donor_mapping),value=TRUE,invert=TRUE),]

dist_bray_all_samples <- as.matrix(vegdist(df_mpa3_species_profile,method="bray"))

sample_baseline_donor_mapping$donor_proximity_post_treatment <- NA

for(i in 1:nrow(sample_baseline_donor_mapping))
{
	print(i)
	sample_baseline_donor_mapping[i,"donor_proximity_post_treatment"] <- min(dist_bray_all_samples[as.character(sample_baseline_donor_mapping[i,1]),as.character(sample_baseline_donor_mapping[i,c(2,3)])])-min(dist_bray_all_samples[rownames(sample_baseline_donor_mapping)[i],as.character(sample_baseline_donor_mapping[i,c(2,3)])])
}

load("G:\\My Drive\\Lab\\Projects\\IBD_CAR_Project\\CD_ED_FMT\\Engraftment_score_of_15_neg_taxa_for_all_Timepoints.RData")

sample_baseline_donor_mapping$mean_engraftment_score <- apply(master_engraftment_df[rownames(sample_baseline_donor_mapping),],1,function(x)(mean(x[(x!=0)&(!is.na(x))])))

sample_baseline_donor_mapping$CDAI_Score <- CDFMT_75samples_Scores[rownames(sample_baseline_donor_mapping),"CDAI_Score"]

sample_baseline_donor_mapping$subject_id <- as.character(sapply(rownames(sample_baseline_donor_mapping),function(x)(unlist(strsplit(x,"-"))[1])))

df_patient_scores <- aggregate(sample_baseline_donor_mapping[,c("donor_proximity_post_treatment","mean_engraftment_score","CDAI_Score")],by=list(sample_baseline_donor_mapping$subject_id),FUN=function(x)(mean(ifelse(is.nan(x),0,x))))

ggplot(df_patient_scores,aes(x=donor_proximity_post_treatment,y=CDAI_Score))+geom_point(size=5,col="coral4")+geom_smooth(method='lm',level=0.25)+theme_bw()+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15))+geom_text_repel(label=df_patient_scores[,1])

df_corr_donor_scores <- corr.test(aggregate(sample_baseline_donor_mapping[,c("donor_proximity_post_treatment","mean_engraftment_score","CDAI_Score")],by=list(sample_baseline_donor_mapping$subject_id),FUN=function(x)(mean(ifelse(is.nan(x),0,x))))[,c(2,3,4)],method="spearman",adjust="none")

df_CDAI_Negative_Donor_Link <- as.data.frame(matrix(NA,length(CDAI_Negative_AllSample_Markers),3))
rownames(df_CDAI_Negative_Donor_Link) <- CDAI_Negative_AllSample_Markers
colnames(df_CDAI_Negative_Donor_Link) <- c("Baseline_Prevalence","Donor1_Prevalence","Donor2_Prevalence")

for(i in 1:length(CDAI_Negative_AllSample_Markers))
{
	df_CDAI_Negative_Donor_Link[i,1] <- sum(ifelse(df_mpa3_species_profile_ranked[sample_baseline_donor_mapping[,1],CDAI_Negative_AllSample_Markers[i]]!=0,1,0))/length(ifelse(df_mpa3_species_profile_ranked[sample_baseline_donor_mapping[,1],CDAI_Negative_AllSample_Markers[i]]!=0,1,0))

	df_CDAI_Negative_Donor_Link[i,2] <- sum(ifelse(df_mpa3_species_profile_ranked[sample_baseline_donor_mapping[,2],CDAI_Negative_AllSample_Markers[i]]!=0,1,0))/length(ifelse(df_mpa3_species_profile_ranked[sample_baseline_donor_mapping[,2],CDAI_Negative_AllSample_Markers[i]]!=0,1,0))
	
	df_CDAI_Negative_Donor_Link[i,3] <- sum(ifelse(df_mpa3_species_profile_ranked[sample_baseline_donor_mapping[,3],CDAI_Negative_AllSample_Markers[i]]!=0,1,0))/length(ifelse(df_mpa3_species_profile_ranked[sample_baseline_donor_mapping[,3],CDAI_Negative_AllSample_Markers[i]]!=0,1,0))
}

df_CDAI_Negative_Donor_Link$Max_Donor_Mean <- apply(df_CDAI_Negative_Donor_Link[,c(2,3)],1,mean)
	
#heatmap.2(t(mat),density="none",trace="none",margins=c(30,10),col=brewer.pal(8,"Blues"),cexCol=2,lhei=c(0.5,5))


summary_df <- CDFMT_75samples_Scores[,c("Shannon","hack_top_17","Dysbiosis_Score","Time_Point")] %>% group_by(Time_Point) %>% summarise(mean = mean(Shannon, na.rm = TRUE),se = sd(Shannon, na.rm = TRUE) / sqrt(n()))


ggplot(CDFMT_75samples_Scores, aes(x = Time_Point, y = Shannon, color = Group)) +
  stat_summary(
    fun = mean,
    geom = "point",
    size = 3,
    position = position_dodge(width = 0.4)
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.2,
    position = position_dodge(width = 0.4)
  ) +
  theme_classic()
  
pd <- position_dodge(width = 0.4)

ggplot(CDFMT_75samples_Scores, aes(x = Time_Point, y = Dysbiosis_Score, color = Group, group = Group)) +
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
      "A" = "cornflowerblue",
      "B" = "firebrick4"
    )
  ) + theme_bw() + theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15))


response_status <- read.table("G:\\My Drive\\Lab\\Projects\\IBD_CAR_Project\\CD_ED_FMT\\Response_Status.txt",sep="\t",row.names=1,header=TRUE)

post_treatment_samples_scores <- CDFMT_75samples_Scores[intersect(rownames(response_status),rownames(CDFMT_75samples_Scores)),]

pd <- position_dodge(width = 0.4)

ggplot(post_treatment_samples_scores, aes(x = Time_Point, y = CGMS, color = response, group = response)) +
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
      "0" = "darkslateblue",
      "1" = "deeppink2"
    )
  ) + theme_bw() + theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15))
  
ggplot(post_treatment_samples_scores, aes(x = Time_Point, y = CGMS, color = Group2, group = Group2)) +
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
      "A_1" = "darkslateblue",
      "A_0" = "deeppink2",
	  "B_1" = "cyan",
      "B_0" = "firebrick4"
    )
  ) + theme_bw() + theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15))
  
ranked_euclidean_dist_matrix <- as.matrix(vegdist(apply(df_delta_b_species_profile,2,rank_scale),method="euclidean"))

FCP_measurements <- read.table("G:\\My Drive\\Lab\\Projects\\IBD_CAR_Project\\CD_ED_FMT\\FCP_Status.txt",sep="\t",row.names=1,header=TRUE)
post_treatment_samples_scores$FCP_change <- FCP_measurements[rownames(post_treatment_samples_scores),1]-FCP_measurements[sub("-52-week","-0-week",sub("-28-week","-0-week",sub("-12-week","-0-week",rownames(post_treatment_samples_scores)))),1]

CRP_measurements <- read.table("G:\\My Drive\\Lab\\Projects\\IBD_CAR_Project\\CD_ED_FMT\\CRP_Status.txt",sep="\t",row.names=1,header=TRUE)
post_treatment_samples_scores$CRP_change <- CRP_measurements[rownames(post_treatment_samples_scores),1]-CRP_measurements[sub("-52-week","-0-week",sub("-28-week","-0-week",sub("-12-week","-0-week",rownames(post_treatment_samples_scores)))),1]

FCP_available <- rownames(post_treatment_samples_scores)[which(!is.na(post_treatment_samples_scores$FCP_change))]

CRP_available <- rownames(post_treatment_samples_scores)[which(!is.na(post_treatment_samples_scores$CRP_change))]

pco_delta_species_comp <- as.data.frame(cbind(pco_ranked_euclidean_dist_matrix$li[rownames(post_treatment_samples_scores),c(1:2)],post_treatment_samples_scores[,c("FCP_change","CRP_change","ResponseGroupIncrease","response","Group")]))

ggplot(pco_delta_species_comp[FCP_available,],aes(x=A1,y=A2,color=FCP_change))+geom_point(size=4)+scale_color_gradient(low="green",high="red4")+theme_bw()+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15))

ggplot(pco_delta_species_comp[CRP_available,],aes(x=A1,y=A2,color=sign(CRP_change)*log(abs(CRP_change))))+geom_point(size=4)+scale_color_gradient(low="green",high="red4")+theme_bw()+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15))

ggplot(pco_delta_species_comp,aes(x=A1,y=A2,color=ResponseGroupIncrease))+geom_point(size=4)+scale_color_gradient(low="green",high="red4")+theme_bw()+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15))

ggplot(pco_delta_species_comp,aes(x=A1,y=A2,color=response))+geom_point(size=4)+scale_color_manual(values=c("0"="firebrick4","1"="cornflowerblue"))+theme_bw()+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15))

ggplot(pco_delta_species_comp,aes(x=A1,y=A2,color=Group))+geom_point(size=4)+scale_color_manual(values=c("0"="firebrick4","1"="cornflowerblue"))+theme_bw()+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15))

adonis2(as.dist(ranked_euclidean_dist_matrix[FCP_available,FCP_available])~post_treatment_samples_scores[FCP_available,"FCP_change"])

adonis2(as.dist(ranked_euclidean_dist_matrix[CRP_available,CRP_available])~post_treatment_samples_scores[CRP_available,"CRP_change"])

adonis2(as.dist(ranked_euclidean_dist_matrix)~post_treatment_samples_scores[,"ResponseGroupIncrease"])

adonis2(as.dist(ranked_euclidean_dist_matrix)~post_treatment_samples_scores[,"Group"])

adonis2(as.dist(ranked_euclidean_dist_matrix)~post_treatment_samples_scores[,"response"])

Diet_Adherence <- read.table("G:\\My Drive\\Lab\\Projects\\IBD_CAR_Project\\CD_ED_FMT\\Diet_Adherence.txt",sep="\t",row.names=1,header=TRUE)

post_treatment_samples_scores$Diet_Adherence <- Diet_Adherence[rownames(post_treatment_samples_scores),1]

Diet_available <- rownames(post_treatment_samples_scores)[which(!is.na(post_treatment_samples_scores$Diet_Adherence))]

adonis2(as.dist(ranked_euclidean_dist_matrix[Diet_available,Diet_available])~post_treatment_samples_scores[Diet_available,"Diet_Adherence"])

pco_delta_species_comp$Diet_Adherence <- post_treatment_samples_scores[rownames(pco_delta_species_comp),"Diet_Adherence"]

ggplot(pco_delta_species_comp[Diet_available,],aes(x=A1,y=A2,color=Diet_Adherence))+geom_point(size=4)+scale_color_gradient(low="green",high="red4")+theme_bw()+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15))

m_fit <- lm(hack_top_17_change ~ Diet_Adherence, data = post_treatment_sample_scores[Diet_available,])          # mediator model
y_fit <- lm(ResponseGroupIncrease_status ~ T + M + age + sex, data = df)

#med <- mediate(model.m = m_fit, model.y = y_fit, treat = "Diet_Adherence", mediator= "hack_top_17_change", boot = TRUE, sims = 1000)

df_delta_Scores <- post_treatment_samples_scores[,c("hack_top_17_change","shannon_change","cgms_change","dysbiosis_score_change","gmwi2_score_change","ResponseGroupIncrease_status")]

df_delta_links <- as.data.frame(matrix(NA,5,2))
rownames(df_delta_links) <- c("hack_top_17_change","shannon_change","cgms_change","dysbiosis_score_change","gmwi2_score_change")
colnames(df_delta_links) <- c("R","P")

temp_lm <- lm(hack_top_17_change~ResponseGroupIncrease_status,df_delta_Scores)
summary_temp_lm <- summary(temp_lm)
df_delta_links["hack_top_17_change",1] <- summary_temp_lm$coefficients[2,1]
df_delta_links["hack_top_17_change",2] <- summary_temp_lm$coefficients[2,4]

temp_lm <- lm(shannon_change~ResponseGroupIncrease_status,df_delta_Scores)
summary_temp_lm <- summary(temp_lm)
df_delta_links["shannon_change",1] <- summary_temp_lm$coefficients[2,1]
df_delta_links["shannon_change",2] <- summary_temp_lm$coefficients[2,4]

temp_lm <- lm(cgms_change~ResponseGroupIncrease_status,df_delta_Scores)
summary_temp_lm <- summary(temp_lm)
df_delta_links["cgms_change",1] <- summary_temp_lm$coefficients[2,1]
df_delta_links["cgms_change",2] <- summary_temp_lm$coefficients[2,4]

temp_lm <- lm(dysbiosis_score_change~ResponseGroupIncrease_status,df_delta_Scores)
summary_temp_lm <- summary(temp_lm)
df_delta_links["dysbiosis_score_change",1] <- summary_temp_lm$coefficients[2,1]
df_delta_links["dysbiosis_score_change",2] <- summary_temp_lm$coefficients[2,4]

temp_lm <- lm(gmwi2_score_change~ResponseGroupIncrease_status,df_delta_Scores)
summary_temp_lm <- summary(temp_lm)
df_delta_links["gmwi2_score_change",1] <- summary_temp_lm$coefficients[2,1]
df_delta_links["gmwi2_score_change",2] <- summary_temp_lm$coefficients[2,4]

ggplot(df_delta_links,aes(x=R,y=-log(P,10)))+geom_point()+geom_hline(yintercept=0)+geom_vline(xintercept=0)+geom_hline(yintercept=(-log(0.05,10)),col="red")+theme_bw()+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15))+geom_text_repel(label=df_delta_links$Label,col=ifelse(df_delta_links$R<0,"red","blue"),size=ifelse(df_delta_links$P<=0.05,10,4))

post_treatment_samples_scores$Roseburia_faecis <- df_delta_b_species_profile[rownames(post_treatment_samples_scores),"Roseburia_faecis"]
CDFMT_75samples_Scores$Faecalibacterium_sp_CAG_74 <- df_mpa3_species_profile_ranked[rownames(CDFMT_75samples_Scores),"Faecalibacterium_sp_CAG_74"]
ggplot(CDFMT_75samples_Scores, aes(x = Time_Point, y = Consortia_Score, color = Group, group = Group)) +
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
      "A" = "darkslateblue",
      "B" = "deeppink2"
    )
  ) + theme_bw() + theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15))

c("Faecalibacterium_sp_CAG_74","Roseburia_faecis","Oscillibacter_sp_CAG_241","Blautia_wexlerae","Subdoligranulum_sp_APC924_74","Blautia_sp_CAG_52","Eubacterium_eligens","Prevotella_sp_CAG_386")


post_treatment_samples_scores$delta_Faecalibacterium_sp_CAG_74 <- df_mpa3_species_profile_ranked[rownames(post_treatment_samples_scores),"Faecalibacterium_sp_CAG_74"]-df_mpa3_species_profile_ranked[sub("-52-week","-0-week",sub("-28-week","-0-week",sub("-12-week","-0-week",rownames(post_treatment_samples_scores)))),"Faecalibacterium_sp_CAG_74"]

post_treatment_samples_scores$delta_Roseburia_faecis <- df_mpa3_species_profile_ranked[rownames(post_treatment_samples_scores),"Roseburia_faecis"]-df_mpa3_species_profile_ranked[sub("-52-week","-0-week",sub("-28-week","-0-week",sub("-12-week","-0-week",rownames(post_treatment_samples_scores)))),"Roseburia_faecis"]

post_treatment_samples_scores$delta_Oscillibacter_sp_CAG_241 <- df_mpa3_species_profile_ranked[rownames(post_treatment_samples_scores),"Oscillibacter_sp_CAG_241"]-df_mpa3_species_profile_ranked[sub("-52-week","-0-week",sub("-28-week","-0-week",sub("-12-week","-0-week",rownames(post_treatment_samples_scores)))),"Oscillibacter_sp_CAG_241"]

post_treatment_samples_scores$delta_Blautia_wexlerae <- df_mpa3_species_profile_ranked[rownames(post_treatment_samples_scores),"Blautia_wexlerae"]-df_mpa3_species_profile_ranked[sub("-52-week","-0-week",sub("-28-week","-0-week",sub("-12-week","-0-week",rownames(post_treatment_samples_scores)))),"Blautia_wexlerae"]

post_treatment_samples_scores$delta_Subdoligranulum_sp_APC924_74 <- df_mpa3_species_profile_ranked[rownames(post_treatment_samples_scores),"Subdoligranulum_sp_APC924_74"]-df_mpa3_species_profile_ranked[sub("-52-week","-0-week",sub("-28-week","-0-week",sub("-12-week","-0-week",rownames(post_treatment_samples_scores)))),"Subdoligranulum_sp_APC924_74"]

post_treatment_samples_scores$delta_Blautia_sp_CAG_52 <- df_mpa3_species_profile_ranked[rownames(post_treatment_samples_scores),"Blautia_sp_CAG_52"]-df_mpa3_species_profile_ranked[sub("-52-week","-0-week",sub("-28-week","-0-week",sub("-12-week","-0-week",rownames(post_treatment_samples_scores)))),"Blautia_sp_CAG_52"]

post_treatment_samples_scores$delta_Eubacterium_eligens <- df_mpa3_species_profile_ranked[rownames(post_treatment_samples_scores),"Eubacterium_eligens"]-df_mpa3_species_profile_ranked[sub("-52-week","-0-week",sub("-28-week","-0-week",sub("-12-week","-0-week",rownames(post_treatment_samples_scores)))),"Eubacterium_eligens"]

post_treatment_samples_scores$delta_Prevotella_sp_CAG_386 <- df_mpa3_species_profile_ranked[rownames(post_treatment_samples_scores),"Prevotella_sp_CAG_386"]-df_mpa3_species_profile_ranked[sub("-52-week","-0-week",sub("-28-week","-0-week",sub("-12-week","-0-week",rownames(post_treatment_samples_scores)))),"Prevotella_sp_CAG_386"]


#heatmap.2(mat_delta,density="none",trace="none",col=brewer.pal(8,"RdYlBu"),margins=c(10,10),sepcolor="black",sepwidth=c(0.05,0.05),rowsep=c(0:nrow(mat_delta)),colsep=c(0:ncol(mat_delta)),ColSideColors=c("Cornflowerblue","Pink4")[as.factor(post_treatment_samples_scores[,"Group"])])

df_donor_baseline_abundance_diff <- matrix(NA,99,9)
rownames(df_donor_baseline_abundance_diff) < c(1:9)
colnames(df_donor_baseline_abundance_diff) <- c(select_Negative_markers,"Group")

#Faecalibacterium_sp_CAG_74
donor_baseline_abundance_diff$Faecalibacterium_sp_CAG_74 <- c(apply(apply(sample_baseline_donor_mapping[,c(2,3)],1,function(x)(df_mpa3_species_profile_ranked[as.character(x),"Faecalibacterium_sp_CAG_74"])),2,max),df_mpa3_species_profile_ranked[sample_baseline_donor_mapping[,1],"Faecalibacterium_sp_CAG_74"],df_mpa3_species_profile_ranked[rownames(sample_baseline_donor_mapping[sample_baseline_donor_mapping$ResponseGroupIncrease_status==1,]),"Faecalibacterium_sp_CAG_74"],df_mpa3_species_profile_ranked[rownames(sample_baseline_donor_mapping[sample_baseline_donor_mapping$ResponseGroupIncrease_status==0,]),"Faecalibacterium_sp_CAG_74"])

#Roseburia_faecis
donor_baseline_abundance_diff$Roseburia_faecis <- c(apply(apply(sample_baseline_donor_mapping[,c(2,3)],1,function(x)(df_mpa3_species_profile_ranked[as.character(x),"Roseburia_faecis"])),2,max),df_mpa3_species_profile_ranked[sample_baseline_donor_mapping[,1],"Roseburia_faecis"],df_mpa3_species_profile_ranked[rownames(sample_baseline_donor_mapping[sample_baseline_donor_mapping$ResponseGroupIncrease_status==1,]),"Roseburia_faecis"],df_mpa3_species_profile_ranked[rownames(sample_baseline_donor_mapping[sample_baseline_donor_mapping$ResponseGroupIncrease_status==0,]),"Roseburia_faecis"])

#Oscillibacter_sp_CAG_241
donor_baseline_abundance_diff$Oscillibacter_sp_CAG_241 <- c(apply(apply(sample_baseline_donor_mapping[,c(2,3)],1,function(x)(df_mpa3_species_profile_ranked[as.character(x),"Oscillibacter_sp_CAG_241"])),2,max),df_mpa3_species_profile_ranked[sample_baseline_donor_mapping[,1],"Oscillibacter_sp_CAG_241"],df_mpa3_species_profile_ranked[rownames(sample_baseline_donor_mapping[sample_baseline_donor_mapping$ResponseGroupIncrease_status==1,]),"Oscillibacter_sp_CAG_241"],df_mpa3_species_profile_ranked[rownames(sample_baseline_donor_mapping[sample_baseline_donor_mapping$ResponseGroupIncrease_status==0,]),"Oscillibacter_sp_CAG_241"])

baseline_mpa3_profile <- df_mpa3_species_profile[sample_baseline_donor_mapping[,1],intersect(select_baseline_taxa,colnames(df_mpa3_species_profile))]

baseline_mpa3_profile <- as.data.frame(baseline_mpa3_profile[,setdiff(colnames(baseline_mpa3_profile),select_Negative_Markers)]/rowSums(baseline_mpa3_profile[,setdiff(colnames(baseline_mpa3_profile),select_Negative_Markers)]))

baseline_mpa3_profile <- as.data.frame(apply(baseline_mpa3_profile,2,rank_scale))

donor_sum_mpa3_profile <- df_mpa3_species_profile[sample_baseline_donor_mapping[,2],intersect(select_donor_baseline_taxa,colnames(df_mpa3_species_profile))]+df_mpa3_species_profile[sample_baseline_donor_mapping[,3],intersect(select_donor_baseline_taxa,colnames(df_mpa3_species_profile))]

donor_sum_mpa3_profile <- as.data.frame(donor_sum_mpa3_profile[,setdiff(colnames(donor_sum_mpa3_profile),select_Negative_Markers)]/rowSums(donor_sum_mpa3_profile[,setdiff(colnames(donor_sum_mpa3_profile),select_Negative_Markers)]))

donor_sum_mpa3_profile <- as.data.frame(apply(donor_sum_mpa3_profile,2,rank_scale))

colnames(baseline_mpa3_profile) <- paste0("b__",colnames(baseline_mpa3_profile))
colnames(donor_sum_mpa3_profile) <- paste0("d__",colnames(donor_sum_mpa3_profile))

baseline_donor_mpa3_profile <- as.data.frame(cbind(baseline_mpa3_profile,donor_sum_mpa3_profile))
rownames(baseline_donor_mpa3_profile) <- rownames(sample_baseline_donor_mapping)

corr_donor_baseline_ResponseGroupIncrease <- corr.test(baseline_donor_mpa3_profile[intersect(rownames(sample_baseline_donor_mapping),rownames(baseline_donor_mpa3_profile)),],post_treatment_samples_scores[intersect(rownames(sample_baseline_donor_mapping),rownames(baseline_donor_mpa3_profile)),"ResponseGroupIncrease"],method="spearman",use="pairwise.complete",adjust="fdr")

df_corr_donor_baseline_ResponseGroupIncrease <- data.frame("r"=corr_donor_baseline_ResponseGroupIncrease$r,"p"=corr_donor_baseline_ResponseGroupIncrease$p.adj)

df_corr_donor_baseline_ResponseGroupIncrease <- df_corr_donor_baseline_ResponseGroupIncrease[!is.na(rowSums(df_corr_donor_baseline_ResponseGroupIncrease)),]
df_corr_donor_baseline_ResponseGroupIncrease[df_corr_donor_baseline_ResponseGroupIncrease$p<=0.15,]

corr_donor_baseline_ResponseGroupIncrease <- corr.test(baseline_donor_mpa3_profile[intersect(rownames(sample_baseline_donor_mapping),rownames(baseline_donor_mpa3_profile)),],post_treatment_samples_scores[intersect(rownames(sample_baseline_donor_mapping),rownames(baseline_donor_mpa3_profile)),"ResponseGroupIncrease"],method="spearman",use="pairwise.complete",adjust="fdr")

df_corr_donor_baseline_ResponseGroupIncrease <- data.frame("r"=corr_donor_baseline_ResponseGroupIncrease$r,"p"=corr_donor_baseline_ResponseGroupIncrease$p.adj)

df_corr_donor_baseline_ResponseGroupIncrease <- df_corr_donor_baseline_ResponseGroupIncrease[!is.na(rowSums(df_corr_donor_baseline_ResponseGroupIncrease)),]
df_corr_donor_baseline_ResponseGroupIncrease[df_corr_donor_baseline_ResponseGroupIncrease$p<=0.15,]

rf_Oscillibacter_sp_CAG_241 <- randomForest(post_treatment_samples_scores[intersect(rownames(sample_baseline_donor_mapping),rownames(post_treatment_samples_scores)),"delta_Oscillibacter_sp_CAG_241"]~.,baseline_donor_mpa3_profile[intersect(rownames(sample_baseline_donor_mapping),rownames(post_treatment_samples_scores)),])

rf_Faecalibacterium_sp_CAG_74 <- randomForest(post_treatment_samples_scores[intersect(rownames(sample_baseline_donor_mapping),rownames(post_treatment_samples_scores)),"delta_Faecalibacterium_sp_CAG_74"]~.,baseline_donor_mpa3_profile[intersect(rownames(sample_baseline_donor_mapping),rownames(post_treatment_samples_scores)),])

rf_Roseburia_faecis <- randomForest(post_treatment_samples_scores[intersect(rownames(sample_baseline_donor_mapping),rownames(post_treatment_samples_scores)),"delta_Roseburia_faecis"]~.,baseline_donor_mpa3_profile[intersect(rownames(sample_baseline_donor_mapping),rownames(post_treatment_samples_scores)),])

rf_Blautia_wexlerae <- randomForest(post_treatment_samples_scores[intersect(rownames(sample_baseline_donor_mapping),rownames(post_treatment_samples_scores)),"delta_Blautia_wexlerae"]~.,baseline_donor_mpa3_profile[intersect(rownames(sample_baseline_donor_mapping),rownames(post_treatment_samples_scores)),])

rf_Blautia_sp_CAG_52 <- randomForest(post_treatment_samples_scores[intersect(rownames(sample_baseline_donor_mapping),rownames(post_treatment_samples_scores)),"delta_Blautia_sp_CAG_52"]~.,baseline_donor_mpa3_profile[intersect(rownames(sample_baseline_donor_mapping),rownames(post_treatment_samples_scores)),])

rf_Eubacterium_eligens <- randomForest(post_treatment_samples_scores[intersect(rownames(sample_baseline_donor_mapping),rownames(post_treatment_samples_scores)),"delta_Eubacterium_eligens"]~.,baseline_donor_mpa3_profile[intersect(rownames(sample_baseline_donor_mapping),rownames(post_treatment_samples_scores)),])

rf_Subdoligranulum_sp_APC924_74 <- randomForest(post_treatment_samples_scores[intersect(rownames(sample_baseline_donor_mapping),rownames(post_treatment_samples_scores)),"delta_Subdoligranulum_sp_APC924_74"]~.,baseline_donor_mpa3_profile[intersect(rownames(sample_baseline_donor_mapping),rownames(post_treatment_samples_scores)),])

rf_Prevotella_sp_CAG_386 <- randomForest(post_treatment_samples_scores[intersect(rownames(sample_baseline_donor_mapping),rownames(post_treatment_samples_scores)),"delta_Prevotella_sp_CAG_386"]~.,baseline_donor_mpa3_profile[intersect(rownames(sample_baseline_donor_mapping),rownames(post_treatment_samples_scores)),])

rf_performance <- data.frame(matrix(NA,8,2))
rownames(rf_performance) <- select_Negative_Markers
colnames(rf_performance) <- c("R","P")

rf_performance["Prevotella_sp_CAG_386","R"] <- as.numeric(cor.test(rf_Prevotella_sp_CAG_386$y,rf_Prevotella_sp_CAG_386$predicted)$est)
rf_performance["Prevotella_sp_CAG_386","P"] <- as.numeric(cor.test(rf_Prevotella_sp_CAG_386$y,rf_Prevotella_sp_CAG_386$predicted)$p.value)

rf_performance["Subdoligranulum_sp_APC924_74","R"] <- as.numeric(cor.test(rf_Subdoligranulum_sp_APC924_74$y,rf_Subdoligranulum_sp_APC924_74$predicted)$est)
rf_performance["Subdoligranulum_sp_APC924_74","P"] <- as.numeric(cor.test(rf_Subdoligranulum_sp_APC924_74$y,rf_Subdoligranulum_sp_APC924_74$predicted)$p.value)

rf_performance["Eubacterium_eligens","R"] <- as.numeric(cor.test(rf_Eubacterium_eligens$y,rf_Eubacterium_eligens$predicted)$est)
rf_performance["Eubacterium_eligens","P"] <- as.numeric(cor.test(rf_Eubacterium_eligens$y,rf_Eubacterium_eligens$predicted)$p.value)

rf_performance["Blautia_sp_CAG_52","R"] <- as.numeric(cor.test(rf_Blautia_sp_CAG_52$y,rf_Eubacterium_eligens$predicted)$est)
rf_performance["Blautia_sp_CAG_52","P"] <- as.numeric(cor.test(rf_Blautia_sp_CAG_52$y,rf_Blautia_sp_CAG_52$predicted)$p.value)

rf_performance["Blautia_wexlerae","R"] <- as.numeric(cor.test(rf_Blautia_wexlerae$y,rf_Eubacterium_eligens$predicted)$est)
rf_performance["Blautia_wexlerae","P"] <- as.numeric(cor.test(rf_Blautia_wexlerae$y,rf_Blautia_wexlerae$predicted)$p.value)

rf_performance["Roseburia_faecis","R"] <- as.numeric(cor.test(rf_Roseburia_faecis$y,rf_Eubacterium_eligens$predicted)$est)
rf_performance["Roseburia_faecis","P"] <- as.numeric(cor.test(rf_Roseburia_faecis$y,rf_Roseburia_faecis$predicted)$p.value)

rf_performance["Faecalibacterium_sp_CAG_74","R"] <- as.numeric(cor.test(rf_Faecalibacterium_sp_CAG_74$y,rf_Eubacterium_eligens$predicted)$est)
rf_performance["Faecalibacterium_sp_CAG_74","P"] <- as.numeric(cor.test(rf_Faecalibacterium_sp_CAG_74$y,rf_Faecalibacterium_sp_CAG_74$predicted)$p.value)

rf_performance["Oscillibacter_sp_CAG_241","R"] <- as.numeric(cor.test(rf_Oscillibacter_sp_CAG_241$y,rf_Eubacterium_eligens$predicted)$est)
rf_performance["Oscillibacter_sp_CAG_241","P"] <- as.numeric(cor.test(rf_Oscillibacter_sp_CAG_241$y,rf_Oscillibacter_sp_CAG_241$predicted)$p.value)

rf_Combined_Feature_Importance <- data.frame("Faecalibacterium_sp_CAG_74"=rank_scale(rf_Faecalibacterium_sp_CAG_74$importance),"Oscillibacter_sp_CAG_241"=rank_scale(rf_Oscillibacter_sp_CAG_241$importance),"Blautia_wexlerae"=rank_scale(rf_Blautia_wexlerae$importance),"Roseburia_faecis"=rank_scale(rf_Roseburia_faecis$importance),"Eubacterium_eligens"=rank_scale(rf_Eubacterium_eligens$importance),"Blautia_sp_CAG_52"=rank_scale(rf_Blautia_sp_CAG_52$importance),"Subdoligranulum_sp_APC924_74"=rank_scale(rf_Subdoligranulum_sp_APC924_74$importance),"Prevotella_sp_CAG_386"=rank_scale(rf_Prevotella_sp_CAG_386$importance),row.names=rownames(rf_Roseburia_faecis$importance))

corr_donor_baseline_response_taxa <- corr.test(baseline_donor_mpa3_profile[rownames(sample_baseline_donor_mapping),names(which(apply(rf_Combined_Feature_Importance,1,function(x)(length(x[x>=0.75])))>4))],post_treatment_samples_scores[rownames(sample_baseline_donor_mapping),paste0("delta_",select_Negative_Markers)],adjust="fdr")

mat_r <- corr_donor_baseline_response_taxa$r
mat_p <- corr_donor_baseline_response_taxa$p.adj

all_donor_samples <- grep("^D",rownames(df_mpa3_species_profile_ranked),value=TRUE)

donor_scores_response_taxa_increase <- as.data.frame(as.matrix(df_mpa3_species_profile_ranked[all_donor_samples,sub("d__","",grep("d__",intersect(select_donor_baseline_markers,rownames(corr_donor_baseline_response_taxa$r)),value=TRUE))]) %*% as.matrix(corr_donor_baseline_response_taxa$r[intersect(grep("^d__",select_donor_baseline_markers,value=TRUE),rownames(corr_donor_baseline_response_taxa$r)),]))

donor_scores_response_taxa_increase$mean_post_treatment_CDAI_decrease <- NA
donor_scores_response_taxa_increase$median_post_treatment_CDAI_decrease <- NA

for(i in 1:length(all_donor_samples))
{
	donor_scores_response_taxa_increase[i,"mean_post_treatment_CDAI_decrease"] <- mean(sample_baseline_donor_mapping[(rownames(donor_scores_response_taxa_increase)[i] == sample_baseline_donor_mapping[,2]) | (rownames(donor_scores_response_taxa_increase)[i] == sample_baseline_donor_mapping[,4]),"CDAI_change"])
	
	donor_scores_response_taxa_increase[i,"median_post_treatment_CDAI_decrease"] <- median(sample_baseline_donor_mapping[(rownames(donor_scores_response_taxa_increase)[i] == sample_baseline_donor_mapping[,2]) | (rownames(donor_scores_response_taxa_increase)[i] == sample_baseline_donor_mapping[,4]),"CDAI_change"])
}