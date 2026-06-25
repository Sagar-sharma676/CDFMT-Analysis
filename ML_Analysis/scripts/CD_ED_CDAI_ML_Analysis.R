library(randomForest)
library(ggplot2)
library(psych)
library(ggrepel)

detected_species <- names(which(apply(CDFMT_75patients_sp_tss,2,function(x)(length(x[x>0])))>=5))

overall_RF_taxa_CDAI <- randomForest(CDFMT_75samples_Scores$CDAI_Score~.,CDFMT_75patients_sp_tss[,detected_species])

df_RF_overall_predictions <- data.frame("Actual"=overall_RF_taxa_CDAI$y,"Predicted"=overall_RF_taxa_CDAI$predicted)

ggplot(df_RF_overall_predictions,aes(x=Actual,y=Predicted))+geom_point(size=2)+geom_smooth(method='lm')+theme_bw()+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15))

select_features <- names(tail(overall_RF_taxa_CDAI$importance[order(overall_RF_taxa_CDAI$importance),],70))

select_RF_taxa_CDAI <- randomForest(CDFMT_75samples_Scores$CDAI_Score~.,CDFMT_75patients_sp_tss[,select_features])

df_RF_select_predictions <- data.frame("Actual"=select_RF_taxa_CDAI$y,"Predicted"=select_RF_taxa_CDAI$predicted)

corr.test(df_RF_select_predictions,method="spearman")

ggplot(df_RF_select_predictions,aes(x=Actual,y=Predicted))+geom_point(size=2)+geom_smooth(method='lm')+theme_bw()+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15))

corr_CDAI_select_features <- corr.test(log(CDFMT_75patients_sp_tss[,select_features]+0.0001,10),CDFMT_75samples_Scores$CDAI)

df_Corr_CDAI_select_features <- data.frame("r"=corr_CDAI_select_features$r,"p"=corr_CDAI_select_features$p)

ggplot(df_Corr_CDAI_select_features,aes(x=r,y=-log(p,10)))+geom_point()+geom_hline(yintercept=0)+geom_vline(xintercept=0)+theme_bw()+geom_text_repel(label=ifelse(df_Corr_CDAI_select_features$p<=0.10,rownames(df_Corr_CDAI_select_features),""),color=ifelse((df_Corr_CDAI_select_features$p<=0.10)&(df_Corr_CDAI_select_features$r>0),"chocolate4",ifelse((df_Corr_CDAI_select_features$p<=0.10)&(df_Corr_CDAI_select_features$r<0),"chartreuse4","grey")),box.padding=0.01,max.overlaps=20,size=4)+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15))

#subject_list <- unique(unlist(lapply(strsplit(rownames(CDED_AllSamples_9_Scores),"_"),function(x)(paste0(x[1],"_",x[2])))))

#subject_list <- setdiff(subject_list,c("CDFMT7_B","CDFMT5_B"))

df_CDAI_AllTimePoints <- data.frame("week_0"=CDFMT_75samples_Scores[paste0(subject_list,"-0-week"),"CDAI_Score"],"week_12"=CDFMT_75samples_Scores[paste0(subject_list,"-12-week"),"CDAI_Score"],"week_28"=CDFMT_75samples_Scores[paste0(subject_list,"-28-week"),"CDAI_Score"],"week_52"=CDFMT_75samples_Scores[paste0(subject_list,"-52-week"),"CDAI_Score"],row.names=subject_list)

#rownames(CDFMT_73patients_sp) <- paste0(unlist(lapply(strsplit(rownames(CDFMT_73patients_sp),"-"),function(x)(paste0(x[1],"_",x[2])))),"_",unlist(lapply(strsplit(rownames(CDFMT_73patients_sp),"-"),function(x)(paste0(x[3],"_",x[4])))))

rank_scale=function(x)
{
	x <- rank(x);
	y <- (rank(x)-min(rank(x)))/(max(rank(x))-min(rank(x)));
	y <- ifelse(is.nan(y),0,y)
	return(y);
}

CDFMT_75patients_sp_tss_ranked <- apply(CDFMT_75patients_sp_tss,2,rank_scale)

df_delta_select_features <- as.data.frame(matrix(NA,length(subject_list),length(select_features)))
rownames(df_delta_select_features) <- subject_list
colnames(df_delta_select_features) <- select_features

for(i in 1:length(select_features))
{
	taxa <- select_features[i]
	temp_df <- data.frame("week_0"=CDFMT_75patients_sp_tss_ranked[paste0(subject_list,"-0-week"),taxa],"week_12"=CDFMT_75patients_sp_tss_ranked[paste0(subject_list,"-12-week"),taxa],"week_28"=ifelse(paste0(subject_list,"-28-week") %in% rownames(CDFMT_75patients_sp_tss_ranked),CDFMT_75patients_sp_tss_ranked[intersect(paste0(subject_list,"-28-week"),rownames(CDFMT_75patients_sp_tss_ranked)),taxa],NA),"week_52"=ifelse(paste0(subject_list,"-28-week") %in% rownames(CDFMT_75patients_sp_tss_ranked),CDFMT_75patients_sp_tss_ranked[intersect(paste0(subject_list,"-28-week"),rownames(CDFMT_75patients_sp_tss_ranked)),taxa],NA))
	df_delta_select_features[,i] <- apply(temp_df[,2:4],1,function(x)(mean(x[!is.na(x)])))-temp_df[,1]
}

select_features_2 <- rownames(df_Corr_CDAI_select_features[df_Corr_CDAI_select_features$p<=0.10,])

df_delta_select_features <- df_delta_select_features[,select_features_2]

Corr_CDAI_delta_select_features <- corr.test(df_delta_select_features,apply(df_CDAI_AllTimePoints[,c(2:4)],1,function(x)(mean(x[!is.na(x)])))-df_CDAI_AllTimePoints[,1],method="spearman",use="pairwise.complete",adjust="fdr")

df_Corr_delta_CDAI_select_features <- data.frame("r"=Corr_CDAI_delta_select_features$r,"p"=Corr_CDAI_delta_select_features$p)

ggplot(df_Corr_delta_CDAI_select_features,aes(x=r,y=-log(p,10)))+geom_point()+geom_hline(yintercept=0)+geom_vline(xintercept=0)+theme_bw()+geom_text_repel(label=ifelse(df_Corr_delta_CDAI_select_features$p<=0.15,rownames(df_Corr_delta_CDAI_select_features),""),color=ifelse((df_Corr_delta_CDAI_select_features$p<=0.15)&(df_Corr_delta_CDAI_select_features$r>0),"chocolate4",ifelse((df_Corr_delta_CDAI_select_features$p<=0.15)&(df_Corr_delta_CDAI_select_features$r<0),"chartreuse4","grey")),box.padding=0.01,max.overlaps=20,size=4)

CDFMT_73patients_sp_ranked <- as.data.frame(apply(CDFMT_73patients_sp,2,rank_scale))

taxa <- "Faecalibacterium_sp_CAG_74"
df_AllTimepoints_Faecalibacterium_sp_CAG_74 <- data.frame("week_0"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_0_week"),taxa],"week_12"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_12_week"),taxa],"week_28"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_28_week"),taxa],"week_52"=CDFMT_73patients_sp[paste0(subject_list,"_52_week"),taxa],row.names=subject_list)

taxa <- "Oscillibacter_sp_CAG_241"
df_AllTimepoints_Oscillibacter_sp_CAG_241 <- data.frame("week_0"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_0_week"),taxa],"week_12"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_12_week"),taxa],"week_28"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_28_week"),taxa],"week_52"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_52_week"),taxa],row.names=subject_list)

taxa <- "Coprococcus_eutactus"
df_AllTimepoints_Coprococcus_eutactus <- data.frame("week_0"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_0_week"),taxa],"week_12"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_12_week"),taxa],"week_28"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_28_week"),taxa],"week_52"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_52_week"),taxa],row.names=subject_list)

library(gplots)
library(RColorBrewer)

df_CDAI_AllTimePoints$delta_score <- apply(df_CDAI_AllTimePoints[,c(2:4)],1,function(x)mean(x[!is.na(x)]))-df_CDAI_AllTimePoints[,1]

CDFMT_73patients_sp_ranked <- as.data.frame(apply(CDFMT_73patients_sp,2,rank_scale))

df_CDAI_AllTimePoints$mean_post_score <- apply(df_CDAI_AllTimePoints[,c(2:4)],1,function(x)mean(x[!is.na(x)]))

sorted_subject_list <- rownames(df_CDAI_AllTimePoints[order(df_CDAI_AllTimePoints$mean_post_score),])

taxa <- "Faecalibacterium_sp_CAG_74"
df_AllTimepoints_Faecalibacterium_sp_CAG_74 <- data.frame("week_0"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_0_week"),taxa],"week_12"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_12_week"),taxa],"week_28"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_28_week"),taxa],"week_52"=CDFMT_73patients_sp[paste0(subject_list,"_52_week"),taxa],row.names=subject_list)

taxa <- "Oscillibacter_sp_CAG_241"
df_AllTimepoints_Oscillibacter_sp_CAG_241 <- data.frame("week_0"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_0_week"),taxa],"week_12"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_12_week"),taxa],"week_28"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_28_week"),taxa],"week_52"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_52_week"),taxa],row.names=subject_list)

taxa <- "Coprococcus_eutactus"
df_AllTimepoints_Coprococcus_eutactus <- data.frame("week_0"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_0_week"),taxa],"week_12"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_12_week"),taxa],"week_28"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_28_week"),taxa],"week_52"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_52_week"),taxa],row.names=subject_list)

taxa <- "Agathobaculum_butyriciproducens"
df_AllTimepoints_Agathobaculum_butyriciproducens <- data.frame("week_0"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_0_week"),taxa],"week_12"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_12_week"),taxa],"week_28"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_28_week"),taxa],"week_52"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_52_week"),taxa],row.names=subject_list)


CDFMT_73patients_sp_ranked$combined_good_score <- rowSums(CDFMT_73patients_sp_ranked[,c("Faecalibacterium_sp_CAG_74","Oscillibacter_sp_CAG_241","Coprococcus_eutactus")])

taxa <- "combined_good_score"

df_AllTimepoints_combined_good_score <- data.frame("week_0"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_0_week"),taxa],"week_12"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_12_week"),taxa],"week_28"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_28_week"),taxa],"week_52"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_52_week"),taxa],row.names=subject_list)

t_mat <- as.matrix(df_AllTimepoints_combined_good_score[sorted_subject_list,])
heatmap.2(t_mat,density="none",trace="none",col=brewer.pal(8,"Blues"),Rowv=FALSE,Colv=FALSE,margins=c(2,10),sepcolor="black",sepwidth=c(0.05,0.05),rowsep=c(0:nrow(t_mat)),colsep=c(0:ncol(t_mat)))

t_mat <- as.matrix(df_AllTimepoints_Faecalibacterium_sp_CAG_74[sorted_subject_list,])
heatmap.2(t_mat,density="none",trace="none",col=brewer.pal(8,"Blues"),Rowv=FALSE,Colv=FALSE,margins=c(2,10),sepcolor="black",sepwidth=c(0.05,0.05),rowsep=c(0:nrow(t_mat)),colsep=c(0:ncol(t_mat)))

t_mat <- as.matrix(df_AllTimepoints_Coprococcus_eutactus[sorted_subject_list,])
heatmap.2(t_mat,density="none",trace="none",col=brewer.pal(8,"Blues"),Rowv=FALSE,Colv=FALSE,margins=c(2,10),sepcolor="black",sepwidth=c(0.05,0.05),rowsep=c(0:nrow(t_mat)),colsep=c(0:ncol(t_mat)))

t_mat <- as.matrix(df_AllTimepoints_Oscillibacter_sp_CAG_241[sorted_subject_list,])
heatmap.2(t_mat,density="none",trace="none",col=brewer.pal(8,"Blues"),Rowv=FALSE,Colv=FALSE,margins=c(2,10),sepcolor="black",sepwidth=c(0.05,0.05),rowsep=c(0:nrow(t_mat)),colsep=c(0:ncol(t_mat)))

t_mat <- as.matrix(df_AllTimepoints_Agathobaculum_butyriciproducens[sorted_subject_list,])
heatmap.2(t_mat,density="none",trace="none",col=brewer.pal(8,"Blues"),Rowv=FALSE,Colv=FALSE,margins=c(2,10),sepcolor="black",sepwidth=c(0.05,0.05),rowsep=c(0:nrow(t_mat)),colsep=c(0:ncol(t_mat)))


df_delta_select_features_ranked <- as.data.frame(matrix(NA,length(subject_list),length(select_features)))
rownames(df_delta_select_features_ranked) <- subject_list
colnames(df_delta_select_features_ranked) <- select_features

for(i in 1:length(select_features))
{
	taxa <- select_features[i]
	temp_df <- data.frame("week_0"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_0_week"),taxa],"week_12"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_12_week"),taxa],"week_28"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_28_week"),taxa],"week_52"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_52_week"),taxa],row.names=subject_list)
	df_delta_select_features_ranked[,i] <- apply(temp_df[,2:4],1,function(x)(mean(x[!is.na(x)])))-temp_df[,1]
}

Corr_CDAI_post_select_features <- corr.test(df_delta_select_features_ranked,apply(df_CDAI_AllTimePoints[,c(2:4)],1,function(x)(mean(x[!is.na(x)]))),method="spearman",use="pairwise.complete",adjust="fdr")

df_Corr_CDAI_post_select_features <- data.frame("r"=Corr_CDAI_post_select_features$r,"p"=Corr_CDAI_post_select_features$p)

ggplot(df_Corr_CDAI_post_select_features,aes(x=r,y=-log(p,10)))+geom_point()+geom_hline(yintercept=0)+geom_vline(xintercept=0)+theme_bw()+geom_text_repel(label=ifelse(df_Corr_CDAI_post_select_features$p<=0.10,rownames(df_Corr_CDAI_post_select_features),""),color=ifelse((df_Corr_CDAI_post_select_features$p<=0.10)&(df_Corr_CDAI_post_select_features$r>0),"chocolate4",ifelse((df_Corr_CDAI_post_select_features$p<=0.10)&(df_Corr_CDAI_post_select_features$r<0),"chartreuse4","grey")),box.padding=0.01,max.overlaps=20,size=4)

taxa <- "Eubacterium_rectale"
df_AllTimepoints_Eubacterium_rectale <- data.frame("week_0"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_0_week"),taxa],"week_12"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_12_week"),taxa],"week_28"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_28_week"),taxa],"week_52"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_52_week"),taxa],row.names=subject_list)

Consortia_Response_1 <- c("Roseburia_inulinivorans","Faecalibacterium_prausnitzii","Eubacterium_rectale","Blautia_sp_AF19_10LB","Faecalibacterium_sp_CAG_74","Subdoligranulum_sp","Blautia_sp_CAG_52","Clostridium_sp_AM22_11AC","Faecalibacterium_sp_CAG_74_58_120","Gemmiger_formicilis","Fusicatenibacter_saccharivorans","Clostridium_sp_CAG_245")
CDFMT_73patients_sp_ranked$Consortia_Response_1 <- rowSums(CDFMT_73patients_sp_ranked[,Consortia_Response_1])
taxa <- "Consortia_Response_1"
df_AllTimepoints_Consortia_Response_1 <- data.frame("week_0"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_0_week"),taxa],"week_12"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_12_week"),taxa],"week_28"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_28_week"),taxa],"week_52"=CDFMT_73patients_sp_ranked[paste0(subject_list,"_52_week"),taxa],row.names=subject_list)
t_mat <- as.matrix(df_AllTimepoints_Consortia_Response_1[sorted_subject_list,])
heatmap.2(t_mat,density="none",trace="none",col=brewer.pal(8,"Blues"),Rowv=FALSE,Colv=FALSE,margins=c(2,10),sepcolor="black",sepwidth=c(0.05,0.05),rowsep=c(0:nrow(t_mat)),colsep=c(0:ncol(t_mat)))

t_mat <- as.matrix(df_AllTimepoints_Eubacterium_rectale[sorted_subject_list,])
heatmap.2(t_mat,density="none",trace="none",col=brewer.pal(8,"Blues"),Rowv=FALSE,Colv=FALSE,margins=c(2,10),sepcolor="black",sepwidth=c(0.05,0.05),rowsep=c(0:nrow(t_mat)),colsep=c(0:ncol(t_mat)))