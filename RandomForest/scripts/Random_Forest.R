###### Random forest


subject_list <- sort(unique(
  sub("-[0-9]+-week.*$", "", rownames(CDFMT_75samples_Scores))
))

subject_list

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

df_CDAI_AllTimePoints <- data.frame("week_0"=CDFMT_75samples_Scores[paste0(subject_list,"-0-week"),"CDAI_Score"],"week_12"=CDFMT_75samples_Scores[paste0(subject_list,"-12-week"),"CDAI_Score"],"week_28"=CDFMT_75samples_Scores[paste0(subject_list,"-28-week"),"CDAI_Score"],"week_52"=CDFMT_75samples_Scores[paste0(subject_list,"-52-week"),"CDAI_Score"],row.names=subject_list)

