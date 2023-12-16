#训练集的全部时间点的热图可视化
time <- factor(discoverycohort_time_info$Factor.Value.Time., levels = c( "Day1", "Day2", "Day7", "Day14"))
Heatmatrix <- as.matrix(eset[IPA_finalgenes ,discoverycohort_time_info$Array.Data.File])

legend_col = data.frame( row.names  = discoverycohort_time_info$Array.Data.File,
                         Group = discoverycohort_time_info$Factor.Value.MRAC.,
                         time= factor(discoverycohort_time_info$Factor.Value.Time., levels = c( "Day1", "Day2", "Day7", "Day14"))) 
legend_col$Group <- factor(legend_col$Group,level= c("Mild","Severe")) 


column_ha = HeatmapAnnotation(Severity = legend_col$Group,
                              Time = legend_col$time,
                              col = list(Severity = c("Mild" =  "#CC79A7", "Severe" = "#D55E00"),
                                         Time = c("Day1" =  "#E69F00", "Day2" = "#56B4E9", "Day7" = "#009E73", "Day14" = "#F0E442")
                                         )
)


row_ha <- rowAnnotation(link = anno_mark(at = which(rownames(Heatmatrix) %in% consistent_genes),
                                         link_width = unit(6, "mm"), link_height = unit(1, "mm"),
                                     labels = rownames(Heatmatrix)[which(rownames(Heatmatrix) %in% consistent_genes)], labels_gp = gpar(fontsize = 8),
                                     lines_gp = gpar(fontsize = 1)))

col_fun = colorRamp2(c(-2, 0, 2), c("#0072B2", "white", "#D55E00"))
col_fun(seq(-2, 2))
ht <- ComplexHeatmap::pheatmap(Heatmatrix,
                         scale = 'row', 
                         top_annotation = column_ha,
                         column_order = order(legend_col$time),
                         col = col_fun,
                         cluster_cols = F,cluster_rows = T,
                         cellwidth = 1,cellheight = 1,treeheight_row = 5,border_color = NA,fontsize=20,
                         show_colnames = F,show_rownames = F,
                         #right_annotation = row_ha,
                         column_split = legend_col$Group , column_gap = unit(4, "mm"),
                         name = 'Row Z-score')
ht




#只给第一天的96个差异基因做热图
finalgenes <- IPA_finalgenes
Heatmatrix <- as.matrix(eset_OneDay[IPA_finalgenes,])

individual <-
  as.character(Biobase::pData(palmieri_final)$Characteristics.individual.)

time <-
  as.character(Biobase::pData(palmieri_final)$Factor.Value.Time.)
Batch <- 
  as.character(Biobase::pData(palmieri_final)$Batch)

i_OneDay <- individual[time == "Day1"]
severity_OneDay <- as.factor(severity[time == "Day1"])

patientsinfo<- patientsinfo[i_OneDay,]
rownames(patientsinfo)==i_OneDay

patientsinfo <- readxl::read_excel('Admission.xlsx') %>% as.data.frame()


legend_col = data.frame(row.names  = patientsinfo$Array.Data.File,
                         Group = patientsinfo$Factor.Value.MRAC.,
                         gender=factor(patientsinfo$gender),
                         #age=patientsinfo$age,
                         outcome=factor(patientsinfo$type),
                        etiology=factor(patientsinfo$aetiology,levels = unique(patientsinfo$aetiology)),
                        CTSI=factor(patientsinfo$ct1_mctsi_score),
                        infection= factor(patientsinfo$`Multiple organisms`))
legend_col <- legend_col[colnames(Heatmatrix),]
legend_col$Group <- factor(legend_col$Group,level= c("Mild","Severe")) 
column_ha = HeatmapAnnotation(Severity = legend_col$Group,
                              #Age=anno_points(legend_col$age),
                              #Age=anno_barplot(legend_col$age),
                              Gender=legend_col$gender,
                              outcome=legend_col$outcome,
                              etiology = legend_col$etiology,
                              #CTSI=legend_col$CTSI,
                              #infection=legend_col$infection,
                              col = list(Severity = c("Mild" =  "#E69F00", "Severe" = "#56B4E9"),
                                         Gender = c("Female" =  "#D55E00", "Male" = "#0072B2"),
                                         outcome = c("Death" =  "#000000", "Survival" = "white"),
                                         etiology = c("Other" =  "#E69F00", "Biliary" = "#56B4E9", "Alcohol" = "#009E73", "Idiopathic" = "#F0E442", "ERCP" = "#0072B2", "Drug-Induced" = "#D55E00",
                                                      "Infections" = "#CC79A7", "Genetic Predisposition" = "#aaffc3"))
                              )



col_fun = colorRamp2(c(-3, 0, 3), c("#0072B2", "white", "#D55E00"))
col_fun(seq(-3, 3))
ComplexHeatmap::pheatmap(Heatmatrix,
                         scale = 'row', 
                         #annotation_col = legend_col,
                         top_annotation = column_ha,
                         #column_order = order(legend_col$Group),
                         col = col_fun,
                         cluster_cols = T,cluster_rows = T,
                         cellwidth = 7,cellheight = 15,treeheight_row = 10,border_color = 'BLACK',fontsize=15,
                         show_colnames = F,show_rownames = T,
                         column_split = legend_col$Group,column_gap = unit(c(2, 4), "mm"), 
                         name = 'Row Z-score')



#所有病人的Day1显著差异的top500基因的全部时间点的热图可视化
time <- factor(pData(palmieri_final)$Factor.Value.Time., levels = c( "Day1", "Day2", "Day7", "Day14"))
Heatmatrix <- as.matrix(eset[top_500_genes$SYMBOL ,pData(palmieri_final)$Array.Data.File])###这时候衔接DEG里面的第一次差异基因产生的top500基因

legend_col = data.frame( row.names  = pData(palmieri_final)$Array.Data.File,
                         Group = pData(palmieri_final)$Factor.Value.MRAC.,
                         time= factor(pData(palmieri_final)$Factor.Value.Time., levels = c( "Day1", "Day2", "Day7", "Day14"))) 
legend_col$Group <- factor(legend_col$Group,level= c("Mild","Severe")) 


column_ha = HeatmapAnnotation(Time = legend_col$time,
                              col = list(Time = c("Day1" = "#D55E00", "Day2" = "#F0E442", "Day7" = "#009E73", "Day14" = "#0072B2")))
col_fun = colorRamp2(c(-3, 0, 3), c("#0072B2", "white", "#D55E00"))
col_fun(seq(-2, 2))
ht <- ComplexHeatmap::pheatmap(Heatmatrix,
                               scale = 'row', 
                               top_annotation = column_ha,
                               column_order = order(legend_col$time),
                               col = col_fun,
                               cluster_cols = F,cluster_rows = T,
                               cellwidth = 1,cellheight = 1,treeheight_row = 5,border_color = NA,fontsize=20,
                               show_colnames = F,show_rownames = F,
                               column_split = legend_col$Group , column_gap = unit(4, "mm"),
                               name = 'Row Z-score')
ht
