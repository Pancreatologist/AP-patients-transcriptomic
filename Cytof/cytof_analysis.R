library(readxl)
library(ComplexHeatmap)
library(CATALYST)
library(diffcyt)
library(ggpubr)
library(aplot)
ls()
rm()
gc()
md <- read_excel('day1&2_metadata_wothoutHV.xlsx') 
panel <- read_excel('PBMC_panel.xlsx')
# specify levels for conditions & sample IDs to assure desired ordering
md$condition <- factor(md$condition, levels = c("Mild","Severe",
                                                'Mild_Day2','Severe_Day2'
                                                ))
md$sample_id <- factor(md$sample_id, 
                       levels = md$sample_id[order(md$condition)])
rownames(md) <- md$file_name


Sys.setenv("VROOM_CONNECTION_SIZE" = 131072*10 ) # 读取文件报错时，提高缓存大小
p1='E:/Full_FCS_Cytof_files_24_and_48/Normed12.13with20barcode'
fs1=list.files(p1,'*fcs')
md <- md[fs1,]

#fs1 <- fs1[!fs1 %in% md$file_name]
fs <- read.flowSet(files = fs1,path = p1)

all(panel$fcs_colname %in% colnames(fs))

# construct SingleCellExperiment
sce <- prepData(fs, panel, md,features = panel$fcs_colname)

# Diagnostic plots
p <- plotExprs(sce, color_by = "condition")
p$facet$params$ncol <- 12
n_cells(sce)

MDS <- pbMDS(sce, color_by = "condition",label_by = "sample_id")
ggsave(MDS ,filename = "MDS.pdf",width = 26,height = 25)
mycol3 <-rep(c("#223D6C","#D20A13","#FFD121","#088247","#431A3D",'#6E568C',"#7A142C","#11AA4D","#58CDD9","#7A142C","#5D90BA","#029149","#91612D",'#E0367A',"#D8D155","#64495D","#7CC767","#223D6C","#D20A13","#FFD121","#088247","#11AA4D","#58CDD9","#7A142C","#5D90BA","#029149","#431A3D","#91612D","#6E568C","#E0367A","#D8D155","#64495D","#7CC767","#223D6C","#D20A13","#FFD121","#088247","#11AA4D","#58CDD9","#7A142C","#5D90BA","#029149","#431A3D","#91612D","#223D6C","#D20A13","#FFD121","#088247","#11AA4D","#58CDD9","#7A142C","#5D90BA","#029149","#431A3D","#91612D","#6E568C","#E0367A","#D8D155","#64495D","#7CC767","#223D6C","#D20A13","#FFD121","#088247","#11AA4D","#58CDD9","#7A142C","#5D90BA","#029149","#431A3D","#91612D","#6E568C","#E0367A","#D8D155","#64495D","#7CC767"),3)

ExprHeatmap <- plotExprHeatmap(sce, scale = "last",
                               row_anno=F, hm_pal = rev(hcl.colors(10, "YlGnBu")))
pdf(file="ExprHeatmap.pdf")
draw(ExprHeatmap)
dev.off()
NRS <- plotNRS(sce, features = "type", color_by = "condition")
ggsave(NRS ,filename = "NRS.pdf",width = 6,height = 5)
dev.off()

# run t-SNE/UMAP on at most 500/1000 cells per sample
set.seed(2023666)
sce <- cluster(sce, features = "type",
               xdim = 10, ydim = 10, maxK = 30, seed = 2023666)
ExprHeatmap_tSNE <- plotExprHeatmap(sce, features = "type",
                by = "cluster_id", k = "meta30", 
                bars = TRUE, perc = TRUE)
pdf(file="ExprHeatmap_tSNE.pdf")
draw(ExprHeatmap_tSNE)
dev.off()
rm(ExprHeatmap_tSNE)
gc()

#ClusterExprs <- plotClusterExprs(sce, k = "meta20", features = "type")
sce <- runDR(sce, "TSNE", cells = 1000, features = "type")
sce <- runDR(sce, "UMAP", cells = 500, features = "type")




p1 <- plotDR(sce, "TSNE", color_by = "meta30", facet_by = "condition")
ggsave('TSNE_condition.pdf',p1,limitsize = F)
p2 <- plotDR(sce, "TSNE", color_by = "meta30", facet_by = "sample_id")
ggsave('TSNE_sample.pdf',p2,limitsize = F)
p3 <- plotDR(sce, "UMAP", color_by = "meta30", facet_by = "condition")
ggsave('UMAP_condition.pdf',p3,limitsize = F)
p4 <- plotDR(sce, "UMAP", color_by = "meta30", facet_by = "sample_id")
ggsave('UMAP_sample.pdf',p4,limitsize = F)



library(patchwork)
plots_list <- list()



DR <- plotDR(sce, color_by = rownames(sce), ncol = 4, 
       a_pal = rev(hcl.colors(10, "Spectral")))+theme_cowplot(font_family = "Arial")

ggsave('DR.pdf',DR,limitsize = F)
ggsave('DR.tiff',DR,limitsize = F)


plotCodes(sce, k = "meta30")
MultiHeatmap= plotMultiHeatmap(sce, 
                               hm1 = "type", k = "meta30", 
                               row_anno = FALSE, bars = TRUE, perc = TRUE)
pdf(file="MultiHeatmap.pdf",width=16,height=6)
draw(MultiHeatmap)
dev.off()

save(sce, file = "date_sce.rdata" )
### anonotaion for clusters
load("date_sce.rdata")
merging_table1 <- read_excel('PBMC8_cluster_merging1.xlsx')
head(data.frame(merging_table1))
merging_table1$new_cluster <- factor(merging_table1$new_cluster, 
                                     #levels = unique(merging_table1$new_cluster))
                                     levels = c('CD4+/CD95+ T cell','CD4+/CD95- T cell','CD8+/CD95+ T cell','CD8+/CD95- T cell','Treg',
                                                'NK cell','DC cell','B cell','Monocyte','Surface-'))

merging_table1$new_cluster 
# apply manual merging
sce <- mergeClusters(sce, k = "meta30", 
                     table = merging_table1, id = "merging1")

TSNE_anno <- plotDR(sce, "TSNE", color_by = "merging1",facet_by = "condition")
ggsave('TSNE_anno.pdf',TSNE_anno,limitsize = F)
UMAP_anno <- plotDR(sce, "UMAP", color_by = "merging1",facet_by = "condition")
ggsave('UMAP_anno.pdf',UMAP_anno,limitsize = F)
#final summary of the annotated cell types
ExprHeatmap_merging1<- plotExprHeatmap(sce, features = "type",
                                       by = "cluster_id", k = "merging1")
pdf(file="ExprHeatmap_merging1.pdf",width=6,height=5)
draw(ExprHeatmap_merging1)
dev.off()


p1 <- plotDR(sce, "TSNE", color_by = "merging1", facet_by = "condition")
ggsave('TSNE_condition_anno.pdf',p1,limitsize = F)
p2 <- plotDR(sce, "TSNE", color_by = "merging1", facet_by = "sample_id")
ggsave('TSNE_sample_anno.pdf',p2,limitsize = F)
p3 <- plotDR(sce, "UMAP", color_by = "merging1", facet_by = "condition")
ggsave('UMAP_condition_anno.pdf',p3,limitsize = F)
p4 <- plotDR(sce, "UMAP", color_by = "merging1", facet_by = "sample_id")
ggsave('UMAP_sample_anno.pdf',p4,limitsize = F)


###Comparison of automated and manual merging
Comparison_of_merging <- plot_grid(labels = c("A", "B"),
                                   plotDR(sce, "TSNE", color_by = "merging1"),
                                   plotDR(sce, "TSNE", color_by = "meta30"))
ggsave('Comparison_of_merging.pdf',Comparison_of_merging,limitsize = F)


annontaion <- plotDR(sce, "TSNE", color_by = "merging1")
ggsave('annontaion.pdf', annontaion,limitsize = F)
###Differential analysis
FDR_cutoff <- 0.05
#plotAbundances(sce, k = "merging1")
plotAbundances(sce, k = "merging1", by = "cluster_id") 

ei <- metadata(sce)$experiment_info
(da_formula1 <- createFormula(ei, 
                              cols_fixed = "condition", 
                              cols_random = "sample_id"))
(da_formula2 <- createFormula(ei, 
                              cols_fixed = "condition", 
                              cols_random = c("sample_id", "patient_id")))
contrastD1 <- createContrast(c(-1,1,0,0)) 
contrastD2 <- createContrast(c(0,0,-1,1))
da_resD1 <- diffcyt(sce, 
                   formula = da_formula1, contrast = contrastD1,
                   analysis_type = "DA", method_DA = "diffcyt-DA-GLMM",
                   clustering_to_use = "merging1", verbose = FALSE)

da_resD2 <- diffcyt(sce, 
                   formula = da_formula1, contrast = contrastD2,
                   analysis_type = "DA", method_DA = "diffcyt-DA-GLMM",
                   clustering_to_use = "merging1", verbose = FALSE)

rowData(da_resD1$res) 
rowData(da_resD2$res) 
table(rowData(da_res1$res)$p_adj < FDR_cutoff)
plotDiffHeatmap(sce, rowData(da_resD1$res),all = TRUE, fdr = FDR_cutoff,sort_by ='none')
plotDiffHeatmap(sce, rowData(da_resD2$res),all = TRUE, fdr = FDR_cutoff,sort_by ='none')

##Differential analysis of marker expression in each cell type
sce_D1 <- filterSCE(sce,condition %in% c('Mild', 'Severe') )
sce_D1@metadata$cluster_codes$merging1

sce_D1_subgroup<- filterSCE(sce_D1,cluster_id %in% c('Naive CD4+ T cell','Memory CD4+ T cell','Effector CD4+ T cell','Naive CD8+ T cell','Memory CD8+ T cell',
                                                     'Treg','Effector CD8+ T cell','NK cell','Monocyte'), k = "merging1" )
#min_cells <- 1e1
#n_cells <- table(sce_D1_subgroup$sample_id)
#samples_keep <- names(which(n_cells > min_cells))
#sce_D1_subgroup <- filterSCE(sce_D1_subgroup, sample_id %in% samples_keep)

p <- plotMedExprs(sce_D1_subgroup, k = "merging1", features = "type",
                  facet_by = "cluster_id")
p$facet$params$ncol <- 2
p

p$data
each_cell <- ggplot(p$data,aes(fct_reorder(antigen,value),value,fill = condition)) + 
  geom_boxplot(outlier.shape = 10,color = "black") + 
  scale_fill_manual(values = c('#C6DEE0','#5B7493'))+ 
  facet_wrap(~cluster_id,ncol =2)+ 
  labs(x = NULL, y = "median expression") + 
  theme(legend.position = "top") + 
  ylim(0, 6) +
  stat_compare_means(aes(group = condition,label = ..p.signif..),na.rm =T,bracket.size = 0.6,
                     method = "t.test",label.y = 5.5)+  
  theme_cowplot(12)+
  theme(axis.text.x = element_text(angle=45,hjust = 1))
ggsave('Comparison_of_markerexpression_each_cell.pdf',each_cell,limitsize = F)


###Differential analysis of overall marker expression
sce <- mergeClusters(sce, k = "meta30", id = "merging_all",
                     table = data.frame(old_cluster = seq_len(20), new_cluster = "all"))
p <- plotPbExprs(sce, features = "type")
p$facet$params$ncol <- 3
p

