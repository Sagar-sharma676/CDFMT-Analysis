load("G:\\My Drive\\Lab\\Projects\\IBD_CAR_Project\\CD_ED_FMT\\faecalibacterium_dis_matrix_corrected.RData")

library(psych)
library(ggplot2)
library(ggrepel)

load("G:\\My Drive\\Lab\\Projects\\IBD_CAR_Project\\CD_ED_FMT\\faecalibacterium_dis_matrix_corrected.RData")


load("G:\\My Drive\\Lab\\Projects\\IBD_CAR_Project\\CD_ED_FMT\\CDFMT_75samples_Scores.RData")


compute_distance_profile <- function(dist_mat,CDFMT_75samples_Scores)
{
	all_samples <- grep("-B-",grep("0-week$",rownames(dist_mat),value=TRUE,invert=TRUE),value=TRUE,invert=TRUE)
	
	subject_info <- sapply(all_samples,function(x)(unlist(strsplit(x,"-"))[1]))
	
	same_subject_distances <- c()
	other_subject_distances <- c()
	
	diag(dist_mat) <- NA
	
	for(i in 1:length(all_samples))
	{
		sample_id <- all_samples[i]
		same_subject <- as.numeric(dist_mat[sample_id,which(subject_info == subject_info[sample_id])])
		same_subject_distances <- c(same_subject_distances,mean(same_subject[!is.na(same_subject)]))
		
		other_subject <- as.numeric(dist_mat[sample_id,which(subject_info != subject_info[sample_id])])
		other_subject_distances <- c(other_subject_distances,mean(other_subject[!is.na(other_subject)]))
		
	}

	patient_samples <- grep("-B-",grep("^CD",all_samples,value=TRUE),value=TRUE,invert=TRUE)

	patient_engraftment_score <- c(1:length(patient_samples))
	names(patient_engraftment_score) <- patient_samples
	
	for(i in 1:length(patient_samples))
	{
		patient_sample <- patient_samples[i]
		patient_engraftment_score[patient_sample] <- as.numeric(table(min(dist_mat[patient_sample,grep("^D",grep(as.character(subject_info[patient_sample]),rownames(dist_mat),value=TRUE),value=TRUE)])<=same_subject_distances)[2])/length(same_subject_distances)
	}

	df_sample_scores <- data.frame("CDAI"=CDFMT_75samples_Scores[names(patient_engraftment_score),"CDAI_Score"],"Engraftment"=patient_engraftment_score,"SubjectInfo"=subject_info[names(patient_engraftment_score)])
	
	df_sample_scores[,1] <- ifelse(is.na(df_sample_scores[,1]),0, df_sample_scores[,1])
	df_sample_scores[,2] <- ifelse(is.na(df_sample_scores[,2]),0, df_sample_scores[,2])

	df_patient_scores <- aggregate(df_sample_scores[,c(1,2)],by=list(df_sample_scores$SubjectInfo),FUN=mean)[,c(2:3)]
	rownames(df_patient_scores) <- aggregate(df_sample_scores[,c(1,2)],by=list(df_sample_scores$SubjectInfo),FUN=mean)[,1]
	
	df_patient_scores[,1] <- ifelse(is.na(df_patient_scores[,1]),0,df_patient_scores[,1])
	df_patient_scores[,2] <- ifelse(is.na(df_patient_scores[,2]),0,df_patient_scores[,2])
	
	r <- corr.test(df_patient_scores)$r[1,2]
	p <- corr.test(df_patient_scores)$p[1,2]
	
	return_list <- list("same_subject_distances"=same_subject_distances,"other_subject_distances"=other_subject_distances,"sample_scores"=df_sample_scores,"patient_scores"=df_patient_scores,"r"=r,"p"=p)
	
	return(return_list)
}

compute_distance_profile_2 <- function(dist_mat,CDFMT_75samples_Scores)
{
	all_samples <- grep("-B-",grep("0-week$",rownames(dist_mat),value=TRUE,invert=TRUE),value=TRUE,invert=TRUE)
	
	subject_info <- sapply(all_samples,function(x)(unlist(strsplit(x,"-"))[1]))
	
	same_subject_distances <- c()
	other_subject_distances <- c()
	
	diag(dist_mat) <- NA
	
	for(i in 1:length(all_samples))
	{
		sample_id <- all_samples[i]
		same_subject <- as.numeric(dist_mat[sample_id,which(subject_info == subject_info[sample_id])])
		same_subject_distances <- c(same_subject_distances,mean(same_subject[!is.na(same_subject)]))
		
		other_subject <- as.numeric(dist_mat[sample_id,which(subject_info != subject_info[sample_id])])
		other_subject_distances <- c(other_subject_distances,mean(other_subject[!is.na(other_subject)]))
		
	}

	patient_samples <- grep("-B-",grep("^CD",all_samples,value=TRUE),value=TRUE,invert=TRUE)

	patient_engraftment_score <- c(1:length(patient_samples))
	names(patient_engraftment_score) <- patient_samples
	
	for(i in 1:length(patient_samples))
	{
		patient_sample <- patient_samples[i]
		val_same <- (as.numeric(table(min(dist_mat[patient_sample,grep("^D",grep(as.character(subject_info[patient_sample]),rownames(dist_mat),value=TRUE),value=TRUE)])<=same_subject_distances)[2])/length(same_subject_distances))
		val_other <- (as.numeric(table(min(dist_mat[patient_sample,grep("^D",grep(as.character(subject_info[patient_sample]),rownames(dist_mat),value=TRUE),value=TRUE)])>=other_subject_distances)[2])/length(other_subject_distances))
		
		final_score <- val_same/(val_other+1)
		
		patient_engraftment_score[patient_sample] <- final_score
		
	}

	df_sample_scores <- data.frame("CDAI"=CDFMT_75samples_Scores[names(patient_engraftment_score),"CDAI_Score"],"Engraftment"=patient_engraftment_score,"SubjectInfo"=subject_info[names(patient_engraftment_score)])
	
	df_sample_scores[,1] <- ifelse(is.na(df_sample_scores[,1]),0, df_sample_scores[,1])
	df_sample_scores[,2] <- ifelse(is.na(df_sample_scores[,2]),0, df_sample_scores[,2])

	df_patient_scores <- aggregate(df_sample_scores[,c(1,2)],by=list(df_sample_scores$SubjectInfo),FUN=mean)[,c(2:3)]
	rownames(df_patient_scores) <- aggregate(df_sample_scores[,c(1,2)],by=list(df_sample_scores$SubjectInfo),FUN=mean)[,1]
	
	df_patient_scores[,1] <- ifelse(is.na(df_patient_scores[,1]),0,df_patient_scores[,1])
	df_patient_scores[,2] <- ifelse(is.na(df_patient_scores[,2]),0,df_patient_scores[,2])
	
	r <- corr.test(df_patient_scores)$r[1,2]
	p <- corr.test(df_patient_scores)$p[1,2]
	
	return_list <- list("same_subject_distances"=same_subject_distances,"other_subject_distances"=other_subject_distances,"sample_scores"=df_sample_scores,"patient_scores"=df_patient_scores,"r"=r,"p"=p)
	
	return(return_list)
}

diag(faecalibacterium_dis_matrix) <- NA

load("G:\\My Drive\\Lab\\Projects\\IBD_CAR_Project\\CD_ED_FMT\\neg_13_taxa_r_p_values.RData")

faecalibacterium_distances <- compute_distance_profile(faecalibacterium_dis_matrix,CDFMT_75samples_Scores)

ggplot(faecalibacterium_distances$patient_scores,aes(x=Engraftment,y=CDAI))+geom_point(size=5)+geom_smooth(method='lm',level=0.25)+theme_bw()+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15),axis.title.x=element_text(size=15),axis.title.y=element_text(size=15))+xlab("Mean Post-treatment Engraftment Score")+ylab("Mean Post Treatment CDAI Score")+geom_text_repel(label=rownames(faecalibacterium_distances$patient_score))

roseburia_distances <- all_species_distance_list$Roseburia_faecis

ggplot(roseburia_distances$patient_scores,aes(x=Engraftment,y=CDAI))+geom_point(size=5)+geom_smooth(method='lm',level=0.25)+theme_bw()+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15),axis.title.x=element_text(size=15),axis.title.y=element_text(size=15))+xlab("Mean Post-treatment Engraftment Score")+ylab("Mean Post Treatment CDAI Score")+geom_text_repel(label=rownames(roseburia_distances$patient_score))

agathobaculum_distances <- all_species_distance_list$Agathobaculum_butyriciproducens

ggplot(agathobaculum_distances$patient_scores,aes(x=Engraftment,y=CDAI))+geom_point(size=5)+geom_smooth(method='lm',level=0.25)+theme_bw()+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15),axis.title.x=element_text(size=15),axis.title.y=element_text(size=15))+xlab("Mean Post-treatment Engraftment Score")+ylab("Mean Post Treatment CDAI Score")+geom_text_repel(label=rownames(agathobaculum_distances$patient_score))

faecalibacterium_distance_profile <- data.frame("Distance"=c(faecalibacterium_distances$same_subject_distances,faecalibacterium_distances$other_subject_distances),"Group"=c(rep("Same_Subject",length(faecalibacterium_distances$same_subject_distances)),rep("Other_Subject",length(faecalibacterium_distances$same_subject_distances))))

ggplot(faecalibacterium_distance_profile,aes(x=Distance,group=Group,color=Group))+geom_density(size=2)+theme_bw()+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15))+geom_vline(xintercept=0.188,color="green",size=2)

roseburia_distance_profile <- data.frame("Distance"=c(roseburia_distances$same_subject_distances,roseburia_distances$other_subject_distances),"Group"=c(rep("Same_Subject",length(roseburia_distances$same_subject_distances)),rep("Other_Subject",length(roseburia_distances$same_subject_distances))))

ggplot(roseburia_distance_profile,aes(x=Distance,group=Group,color=Group))+geom_density(size=2)+theme_bw()+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15))

agathobaculum_distance_profile <- data.frame("Distance"=c(agathobaculum_distances$same_subject_distances,agathobaculum_distances$other_subject_distances),"Group"=c(rep("Same_Subject",length(agathobaculum_distances$same_subject_distances)),rep("Other_Subject",length(agathobaculum_distances$same_subject_distances))))

ggplot(agathobaculum_distance_profile,aes(x=Distance,group=Group,color=Group))+geom_density(size=2)+theme_bw()+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15))

load("G:\\My Drive\\Lab\\Projects\\IBD_CAR_Project\\CD_ED_FMT\\neg_13_taxa_r_p_values.RData")

all_patients <- unique(as.character(sapply(grep("-A-",rownames(CDFMT_75samples_Scores),value=TRUE),function(x)(unlist(strsplit(x,"-"))[1]))))


load("G:\\My Drive\\Lab\\Projects\\IBD_CAR_Project\\CD_ED_FMT\\Donor_Patients_DhakanKaur_combined_mpa3_ranked.RData")

load("G:\\My Drive\\Lab\\Projects\\IBD_CAR_Project\\CD_ED_FMT\\260131_CDFMT_Analysis.RData")

CDAI_Positive_AllSample_Markers <- rownames(df_Corr_CDAI_select_features[(df_Corr_CDAI_select_features[,1]>0)&(df_Corr_CDAI_select_features[,2]<=0.10),])

CDAI_Negative_AllSample_Markers <- rownames(df_Corr_CDAI_select_features[(df_Corr_CDAI_select_features[,1]<0)&(df_Corr_CDAI_select_features[,2]<=0.10),])

df_species_variation <- as.data.frame(matrix(NA,length(all_patients),length(c(CDAI_Negative_AllSample_Markers))))

rownames(df_species_variation) <- all_patients
colnames(df_species_variation) <- c(CDAI_Negative_AllSample_Markers)

taxa_to_check <- c(CDAI_Negative_AllSample_Markers)

for(i in 1:ncol(df_species_variation))
{
	taxa <- taxa_to_check[i]
	temp_taxa <- data.frame("delta_Species_1"=Donor_Patients_DhakanKaur_combined_mpa3_ranked[paste0(all_patients,"-A-12-week"),taxa]-Donor_Patients_DhakanKaur_combined_mpa3_ranked[paste0(all_patients,"-A-0-week"),taxa],"delta_Species_2"=Donor_Patients_DhakanKaur_combined_mpa3_ranked[paste0(all_patients,"-A-28-week"),taxa]-Donor_Patients_DhakanKaur_combined_mpa3_ranked[paste0(all_patients,"-A-12-week"),taxa],"delta_Species_3"=Donor_Patients_DhakanKaur_combined_mpa3_ranked[paste0(all_patients,"-A-52-week"),taxa]-Donor_Patients_DhakanKaur_combined_mpa3_ranked[paste0(all_patients,"-A-28-week"),taxa],row.names=all_patients)

	temp_score <- data.frame("delta_Score_1"=CDFMT_75samples_Scores[paste0(all_patients,"-A-12-week"),"CDAI_Score"]-CDFMT_75samples_Scores[paste0(all_patients,"-A-0-week"),"CDAI_Score"],"delta_Score_2"=CDFMT_75samples_Scores[paste0(all_patients,"-A-28-week"),"CDAI_Score"]-CDFMT_75samples_Scores[paste0(all_patients,"-A-12-week"),"CDAI_Score"],"delta_Score_3"=CDFMT_75samples_Scores[paste0(all_patients,"-A-52-week"),"CDAI_Score"]-CDFMT_75samples_Scores[paste0(all_patients,"-A-28-week"),"CDAI_Score"],row.names=all_patients)
	
	df_species_variation[,taxa] <- diag(corr.test(t(temp_taxa),t(temp_score),method="kendall",use="pairwise.complete")$r)

}

library(ade4)
library(vegan)

ClusterInfo




