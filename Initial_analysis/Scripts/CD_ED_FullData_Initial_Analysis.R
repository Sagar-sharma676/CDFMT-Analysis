library(vegan)
library(ade4)
library(ggrepel)
library(ggplot2)
library(pcaPP)
library(psych)

load("G:\\My Drive\\Lab\\Projects\\IBD_CAR_Project\\CDFMT_75patients_DhakanKaur_species_profile.RData")

CDFMT_75samples_Scores <- read.table("G:\\My Drive\\Lab\\Projects\\IBD_CAR_Project\\CD_ED_FMT\\CDED_75Samples_AllScores.txt",sep="\t",row.names=1,header=TRUE) 

CDFMT_75samples_Scores$Subject_ID <- sapply(strsplit(rownames(CDFMT_75samples_Scores),"-"),function(x)(x[1]))
CDFMT_75samples_Scores$Time_Point <- sapply(strsplit(rownames(CDFMT_75samples_Scores),"-"),function(x)(paste0(x[length(x)-1],"_",x[length(x)])))

A_group <- grep("-A",rownames(CDFMT_75samples_Scores),value=TRUE)
B_group <- grep("-B",rownames(CDFMT_75samples_Scores),value=TRUE)

CDFMT_75samples_Scores$Group <- ifelse(rownames(CDFMT_75samples_Scores) %in% A_group,"A",ifelse(rownames(CDFMT_75samples_Scores) %in% B_group,"B","Others"))

week_0 <- rownames(CDFMT_75samples_Scores[CDFMT_75samples_Scores$Time_Point=="0_week",])
week_12 <- rownames(CDFMT_75samples_Scores[CDFMT_75samples_Scores$Time_Point=="12_week",])
week_28 <- rownames(CDFMT_75samples_Scores[CDFMT_75samples_Scores$Time_Point=="28_week",])
week_52 <- rownames(CDFMT_75samples_Scores[CDFMT_75samples_Scores$Time_Point=="52_week",])

subject_list <- sub("-0-week","",week_0)

subject_list_A <- unique(CDFMT_75samples_Scores[A_group,"Subject_ID"])
subject_list_B <- unique(CDFMT_75samples_Scores[B_group,"Subject_ID"])

df_Dysbiosis_Score_AllTimePoints <- data.frame("week_0"=CDFMT_75samples_Scores[paste0(subject_list,"-0-week"),"Dysbiosis_Score"],"week_12"=CDFMT_75samples_Scores[paste0(subject_list,"-12-week"),"Dysbiosis_Score"],"week_28"=CDFMT_75samples_Scores[paste0(subject_list,"-28-week"),"Dysbiosis_Score"],"week_52"=CDFMT_75samples_Scores[paste0(subject_list,"-52-week"),"Dysbiosis_Score"],row.names=subject_list)

df_Dysbiosis_Score_AllTimePoints$Delta_Dysbiosis_Score <- apply(df_Dysbiosis_Score_AllTimePoints[,2:4],1,function(x)(mean(x[!is.na(x)]))) - df_Dysbiosis_Score_AllTimePoints[,"week_0"]

boxplot(df_Dysbiosis_Score_AllTimePoints[paste0(subject_list_A,"-A"),"Delta_Dysbiosis_Score"],df_Dysbiosis_Score_AllTimePoints[paste0(subject_list_B,"-B"),"Delta_Dysbiosis_Score"],names=c("FMT+Diet","Sham+Diet"),col=c("aquamarine","antiquewhite"),outline=FALSE,cex.axis=2)

df_hack_top_17_AllTimePoints <- data.frame("week_0"=CDFMT_75samples_Scores[paste0(subject_list,"-0-week"),"hack_top_17"],"week_12"=CDFMT_75samples_Scores[paste0(subject_list,"-12-week"),"hack_top_17"],"week_28"=CDFMT_75samples_Scores[paste0(subject_list,"-28-week"),"hack_top_17"],"week_52"=CDFMT_75samples_Scores[paste0(subject_list,"-52-week"),"hack_top_17"],row.names=subject_list)

df_hack_top_17_AllTimePoints$Delta_hack_top_17 <- apply(df_hack_top_17_AllTimePoints[,2:4],1,function(x)(mean(x[!is.na(x)]))) - df_hack_top_17_AllTimePoints[,"week_0"]

df_hack_top_17_AllTimePoints$Delta_hack_top_17 <- apply(df_hack_top_17_AllTimePoints[,2:4],1,function(x)(mean(x[!is.na(x)]))) - df_hack_top_17_AllTimePoints[,"week_0"]

boxplot(df_hack_top_17_AllTimePoints[paste0(subject_list_A,"-A"),"Delta_hack_top_17"],df_hack_top_17_AllTimePoints[paste0(subject_list_B,"-B"),"Delta_hack_top_17"],names=c("FMT+Diet","Sham+Diet"),col=c("aquamarine","antiquewhite"),outline=FALSE,cex.axis=2)

df_CGMS_AllTimePoints <- data.frame("week_0"=CDFMT_75samples_Scores[paste0(subject_list,"-0-week"),"CGMS"],"week_12"=CDFMT_75samples_Scores[paste0(subject_list,"-12-week"),"CGMS"],"week_28"=CDFMT_75samples_Scores[paste0(subject_list,"-28-week"),"CGMS"],"week_52"=CDFMT_75samples_Scores[paste0(subject_list,"-52-week"),"CGMS"],row.names=subject_list)

df_CGMS_AllTimePoints$Delta_CGMS <- apply(df_CGMS_AllTimePoints[,2:4],1,function(x)(mean(x[!is.na(x)]))) - df_CGMS_AllTimePoints[,"week_0"]

boxplot(df_CGMS_AllTimePoints[paste0(subject_list_A,"-A"),"Delta_CGMS"],df_CGMS_AllTimePoints[paste0(subject_list_B,"-B"),"Delta_CGMS"],names=c("FMT+Diet","Sham+Diet"),col=c("aquamarine","antiquewhite"),outline=FALSE,cex.axis=2)

df_Response <- data.frame("CGMS_Response"=ifelse(df_CGMS_AllTimePoints$Delta_CGMS>0,1,0),"hack_top_17_Response"=ifelse(df_hack_top_17_AllTimePoints$Delta_hack_top_17>0,1,0),"Dysbiosis_Score_Response"=ifelse(df_Dysbiosis_Score_AllTimePoints$Delta_Dysbiosis_Score<0,1,0),row.names=subject_list)



#ggplot(CDFMT_75samples_Scores,aes(x=Time_Point,y=Butyrate_rowsum,fill=ifelse(Group=="A","A","B")))+geom_boxplot(colour = "black",size=1)+theme_bw()+xlab("Time-points")+ylab("Butyrate Producers")+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15),axis.title.x=element_text(size=15),axis.title.y=element_text(size=15))

#ggplot(CDFMT_75samples_Scores,aes(x=Time_Point,y=Entero_Fuso,fill=ifelse(Group=="A","A","B")))+geom_boxplot(colour = "black",size=1)+theme_bw()+xlab("Time-points")+ylab("Entero + Fuso")+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15),axis.title.x=element_text(size=15),axis.title.y=element_text(size=15))

#ggplot(CDFMT_75samples_Scores,aes(x=Time_Point,y=Dysbiosis_Score,fill=ifelse(Group=="A","A","B")))+geom_boxplot(colour = "black",size=1)+theme_bw()+xlab("Time-points")+ylab("Dysbiosis Score")+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15),axis.title.x=element_text(size=15),axis.title.y=element_text(size=15))

#ggplot(CDFMT_75samples_Scores,aes(x=Time_Point,y=hack_top_17,fill=ifelse(Group=="A","A","B")))+geom_boxplot(colour = "black",size=1)+theme_bw()+xlab("Time-points")+ylab("HACK-top-17")+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15),axis.title.x=element_text(size=15),axis.title.y=element_text(size=15))

#ggplot(CDFMT_75samples_Scores,aes(x=Time_Point,y=CGMS,fill=ifelse(Group=="A","A","B")))+geom_boxplot(colour = "black",size=1)+theme_bw()+xlab("Time-points")+ylab("CGMS")+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15),axis.title.x=element_text(size=15),axis.title.y=element_text(size=15))

#ggplot(CDFMT_75samples_Scores,aes(x=Time_Point,y=Shannon,fill=ifelse(Group=="A","A","B")))+geom_boxplot(colour = "black",size=1)+theme_bw()+xlab("Time-points")+ylab("Shannon")+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15),axis.title.x=element_text(size=15),axis.title.y=element_text(size=15))

#ggplot(CDFMT_75samples_Scores,aes(x=Time_Point,y=Kendall_Uniqueness,fill=ifelse(Group=="A","A","B")))+geom_boxplot(colour = "black",size=1)+theme_bw()+xlab("Time-points")+ylab("Kendall Uniqueness")+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15),axis.title.x=element_text(size=15),axis.title.y=element_text(size=15))

#ggplot(CDFMT_75samples_Scores,aes(x=Time_Point,y=Oscilli_Methano,fill=ifelse(Group=="A","A","B")))+geom_boxplot(colour = "black",size=1)+theme_bw()+xlab("Time-points")+ylab("CMO-tropic Network")+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15),axis.title.x=element_text(size=15),axis.title.y=element_text(size=15))
library(rospca)
library(vegan)
library(ade4)
library(adegraphics)

rownames(CDFMT_75patients_sp_tss) <- sub("CDMT","CDFMT",rownames(CDFMT_75patients_sp_tss))

bray_dist_species <- as.matrix(vegdist(CDFMT_75patients_sp_tss,method="bray"))

kendall_dist_species <- 1-cor.fk(t(CDFMT_75patients_sp_tss))

pco_Bray_all_samples <- dudi.pco(as.dist(bray_dist_species),scannf=FALSE,nf=3)
s.class(pco_Bray_all_samples$li[rownames(CDFMT_75samples_Scores),1:2],as.factor(CDFMT_75samples_Scores[rownames(CDFMT_75samples_Scores),"Group"]),col=c("blue","orange","blue","orange","blue","orange","blue","orange"),plabels.col="black")

pco_Kendall_all_samples <- dudi.pco(as.dist(kendall_dist_species),scannf=FALSE,nf=3)
pco_Kendall_75Samples <- pco_Kendall_all_samples$li[rownames(pco_bray_75samples),]
pco_Kendall_75Samples$Group <- pco_bray_75samples[,"Group"]
s.class(pco_Kendall_75Samples[pco_Kendall_75Samples$Group %in% c("A_Pre","A_Post"),1:2],as.factor(pco_Kendall_75Samples[pco_Kendall_75Samples$Group %in% c("A_Pre","A_Post"),"Group"]),col=c("cornflowerblue","chocolate3"),plabels.col="black",plabels.cex=1.5)
adonis2(vegdist(pco_Kendall_75Samples[pco_Kendall_75Samples$Group %in% c("A_Pre","A_Post"),1:2],method="euclidean")~as.factor(pco_Kendall_75Samples[pco_Kendall_75Samples$Group %in% c("A_Pre","A_Post"),"Group"]))

s.class(pco_Kendall_75Samples[pco_Kendall_75Samples$Group %in% c("B_Pre","B_Post"),1:2],as.factor(pco_Kendall_75Samples[pco_Kendall_75Samples$Group %in% c("B_Pre","B_Post"),"Group"]),col=c("cornflowerblue","chocolate3"),plabels.col="black",plabels.cex=1.5)
adonis2(vegdist(pco_Kendall_75Samples[pco_Kendall_75Samples$Group %in% c("B_Pre","B_Post"),1:2],method="euclidean")~as.factor(pco_Kendall_75Samples[pco_Kendall_75Samples$Group %in% c("B_Pre","B_Post"),"Group"]))

s.class(pco_bray_75samples[pco_bray_75samples$Group %in% c("A_Pre","A_Post"),1:2],as.factor(pco_bray_75samples[pco_bray_75samples$Group %in% c("A_Pre","A_Post"),"Group"]),col=c("cornflowerblue","chocolate3"),plabels.col="black",plabels.cex=1.5)
adonis2(vegdist(pco_bray_75samples[pco_bray_75samples$Group %in% c("A_Pre","A_Post"),1:2],method="euclidean")~as.factor(pco_bray_75samples[pco_bray_75samples$Group %in% c("A_Pre","A_Post"),"Group"]))

s.class(pco_bray_75samples[pco_bray_75samples$Group %in% c("B_Pre","B_Post"),1:2],as.factor(pco_bray_75samples[pco_bray_75samples$Group %in% c("B_Pre","B_Post"),"Group"]),col=c("cornflowerblue","chocolate3"),plabels.col="black",plabels.cex=1.5)
adonis2(vegdist(pco_bray_75samples[pco_bray_75samples$Group %in% c("B_Pre","B_Post"),1:2],method="euclidean")~as.factor(pco_bray_75samples[pco_bray_75samples$Group %in% c("B_Pre","B_Post"),"Group"]))

ggplot(pco_bray_75samples[pco_bray_75samples$Group == "A_Post",],aes(x=A1,y=A2))+geom_point()+geom_text_repel(label=rownames(pco_bray_75samples[pco_bray_75samples$Group == "A_Post",]),max.overlaps=20,box.padding=0.001,point.padding=1e-10)+theme_bw()

pco_bray_75samples$CDAI_Score <- CDFMT_75samples_Scores[rownames(pco_bray_75samples),"CDAI_Score"]

ggplot(pco_bray_75samples[pco_bray_75samples$Group == "A_Post",],aes(x=A1,y=A2))+geom_point()+geom_text_repel(label=rownames(pco_bray_75samples[pco_bray_75samples$Group == "A_Post",]),max.overlaps=20,box.padding=0.001,point.padding=1e-10)+scale_color_viridis_c(name = "CDAI_Score") +theme_bw()

s.class(pco_bray_75samples[pco_bray_75samples$Group %in% c("A_Pre","A_Post"),1:2],as.factor(pco_bray_75samples[pco_bray_75samples$Group %in% c("A_Pre","A_Post"),"Subject_ID"]),col=brewer.pal(8,"PiYG"),plabels.col="black",plabels.cex=1.5)

set.seed(49);pco_bray_75samples$cluster <- kmeans(as.matrix(pco_bray_75samples[,c(1:2)]),3)$cluster

#s.class(pco_bray_75samples[pco_bray_75samples$Group %in% c("A_Pre","A_Post"),1:2],as.factor(pco_bray_75samples[pco_bray_75samples$Group %in% c("A_Pre","A_Post"),"cluster"]),col=c("blue","chocolate3","coral2"),plabels.col="black",plabels.cex=1)

s.class(pco_bray_75samples[pco_bray_75samples$Group == "A_Post",1:2],as.factor(pco_bray_75samples[pco_bray_75samples$Group == "A_Post","cluster"]),col=c("blue","chocolate3","coral2"),plabels.col="black",plabels.cex=1)

ClusterInfo <- pco_bray_75samples$cluster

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

df_CDAI_AllTimePoints$mean_post_score <- apply(df_CDAI_AllTimePoints[,c(2:4)],1,function(x)mean(x[!is.na(x)]))

sorted_subject_list <- rownames(df_CDAI_AllTimePoints[order(df_CDAI_AllTimePoints$mean_post_score),])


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

taxa <- "Faecalibacterium_sp_CAG_74"
df_AllTimepoints_Faecalibacterium_sp_CAG_74 <- data.frame("week_0"=CDFMT_75patients_sp_tss_ranked[paste0(subject_list,"-0-week"),taxa],"week_12"=CDFMT_75patients_sp_tss_ranked[paste0(subject_list,"-12-week"),taxa],"week_28"=ifelse(paste0(subject_list,"-28-week") %in% rownames(CDFMT_75patients_sp_tss_ranked),CDFMT_75patients_sp_tss_ranked[intersect(paste0(subject_list,"-28-week"),rownames(CDFMT_75patients_sp_tss_ranked)),taxa],NA),"week_52"=ifelse(paste0(subject_list,"-28-week") %in% rownames(CDFMT_75patients_sp_tss_ranked),CDFMT_75patients_sp_tss_ranked[intersect(paste0(subject_list,"-28-week"),rownames(CDFMT_75patients_sp_tss_ranked)),taxa],NA))
t_mat <- as.matrix(df_AllTimepoints_Faecalibacterium_sp_CAG_74[sorted_subject_list,])
heatmap.2(t_mat,density="none",trace="none",col=brewer.pal(8,"Blues"),Rowv=FALSE,Colv=FALSE,margins=c(2,10),sepcolor="black",sepwidth=c(0.05,0.05),rowsep=c(0:nrow(t_mat)),colsep=c(0:ncol(t_mat)))

taxa <- "Oscillibacter_sp_CAG_241"
df_AllTimepoints_Oscillibacter_sp_CAG_241 <- data.frame("week_0"=CDFMT_75patients_sp_tss_ranked[paste0(subject_list,"-0-week"),taxa],"week_12"=CDFMT_75patients_sp_tss_ranked[paste0(subject_list,"-12-week"),taxa],"week_28"=ifelse(paste0(subject_list,"-28-week") %in% rownames(CDFMT_75patients_sp_tss_ranked),CDFMT_75patients_sp_tss_ranked[intersect(paste0(subject_list,"-28-week"),rownames(CDFMT_75patients_sp_tss_ranked)),taxa],NA),"week_52"=ifelse(paste0(subject_list,"-28-week") %in% rownames(CDFMT_75patients_sp_tss_ranked),CDFMT_75patients_sp_tss_ranked[intersect(paste0(subject_list,"-28-week"),rownames(CDFMT_75patients_sp_tss_ranked)),taxa],NA))
t_mat <- as.matrix(df_AllTimepoints_Oscillibacter_sp_CAG_241[sorted_subject_list,])
heatmap.2(t_mat,density="none",trace="none",col=brewer.pal(8,"Blues"),Rowv=FALSE,Colv=FALSE,margins=c(2,10),sepcolor="black",sepwidth=c(0.05,0.05),rowsep=c(0:nrow(t_mat)),colsep=c(0:ncol(t_mat)))

taxa <- "Roseburia_faecis"
df_AllTimepoints_Roseburia_faecis <- data.frame("week_0"=CDFMT_75patients_sp_tss_ranked[paste0(subject_list,"-0-week"),taxa],"week_12"=CDFMT_75patients_sp_tss_ranked[paste0(subject_list,"-12-week"),taxa],"week_28"=ifelse(paste0(subject_list,"-28-week") %in% rownames(CDFMT_75patients_sp_tss_ranked),CDFMT_75patients_sp_tss_ranked[intersect(paste0(subject_list,"-28-week"),rownames(CDFMT_75patients_sp_tss_ranked)),taxa],NA),"week_52"=ifelse(paste0(subject_list,"-28-week") %in% rownames(CDFMT_75patients_sp_tss_ranked),CDFMT_75patients_sp_tss_ranked[intersect(paste0(subject_list,"-28-week"),rownames(CDFMT_75patients_sp_tss_ranked)),taxa],NA))
t_mat <- as.matrix(df_AllTimepoints_Roseburia_faecis[sorted_subject_list,])
heatmap.2(t_mat,density="none",trace="none",col=brewer.pal(8,"Blues"),Rowv=FALSE,Colv=FALSE,margins=c(2,10),sepcolor="black",sepwidth=c(0.05,0.05),rowsep=c(0:nrow(t_mat)),colsep=c(0:ncol(t_mat)))

taxa <- "Prevotella_sp_CAG_386"
df_AllTimepoints_Prevotella_sp_CAG_386 <- data.frame("week_0"=CDFMT_75patients_sp_tss_ranked[paste0(subject_list,"-0-week"),taxa],"week_12"=CDFMT_75patients_sp_tss_ranked[paste0(subject_list,"-12-week"),taxa],"week_28"=ifelse(paste0(subject_list,"-28-week") %in% rownames(CDFMT_75patients_sp_tss_ranked),CDFMT_75patients_sp_tss_ranked[intersect(paste0(subject_list,"-28-week"),rownames(CDFMT_75patients_sp_tss_ranked)),taxa],NA),"week_52"=ifelse(paste0(subject_list,"-28-week") %in% rownames(CDFMT_75patients_sp_tss_ranked),CDFMT_75patients_sp_tss_ranked[intersect(paste0(subject_list,"-28-week"),rownames(CDFMT_75patients_sp_tss_ranked)),taxa],NA))
t_mat <- as.matrix(df_AllTimepoints_Prevotella_sp_CAG_386[sorted_subject_list,])
heatmap.2(t_mat,density="none",trace="none",col=brewer.pal(8,"Blues"),Rowv=FALSE,Colv=FALSE,margins=c(2,10),sepcolor="black",sepwidth=c(0.05,0.05),rowsep=c(0:nrow(t_mat)),colsep=c(0:ncol(t_mat)))

combined_good_score <- rowSums(CDFMT_75patients_sp_tss_ranked[,c("Faecalibacterium_sp_CAG_74","Oscillibacter_sp_CAG_241","Roseburia_faecis","Prevotella_sp_CAG_386")])

CDFMT_75patients_sp_tss_ranked_2 <- cbind(CDFMT_75patients_sp_tss_ranked,combined_good_score)

taxa <- "combined_good_score"

df_AllTimepoints_combined_good_score <- data.frame("week_0"=CDFMT_75patients_sp_tss_ranked_2[paste0(subject_list,"-0-week"),taxa],"week_12"=CDFMT_75patients_sp_tss_ranked_2[paste0(subject_list,"-12-week"),taxa],"week_28"=ifelse(paste0(subject_list,"-28-week") %in% rownames(CDFMT_75patients_sp_tss_ranked_2),CDFMT_75patients_sp_tss_ranked_2[intersect(paste0(subject_list,"-28-week"),rownames(CDFMT_75patients_sp_tss_ranked_2)),taxa],NA),"week_52"=ifelse(paste0(subject_list,"-28-week") %in% rownames(CDFMT_75patients_sp_tss_ranked_2),CDFMT_75patients_sp_tss_ranked_2[intersect(paste0(subject_list,"-28-week"),rownames(CDFMT_75patients_sp_tss_ranked_2)),taxa],NA))

t_mat <- as.matrix(df_AllTimepoints_combined_good_score[sorted_subject_list,])
heatmap.2(t_mat,density="none",trace="none",col=brewer.pal(8,"Blues"),Rowv=FALSE,Colv=FALSE,margins=c(2,10),sepcolor="black",sepwidth=c(0.05,0.05),rowsep=c(0:nrow(t_mat)),colsep=c(0:ncol(t_mat)))

