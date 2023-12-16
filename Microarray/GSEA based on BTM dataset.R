###BTM 富集分析
BTM<-read.gmt('BTM_for_GSEA_20131008.gmt') ##读取gmt文件得到基因集BTM

alldiff <- degs_temp[order(degs_temp$logFC,decreasing = T),]
genelist <- alldiff$logFC
names(genelist) <- alldiff$SYMBOL
eBTM <- GSEA(genelist,TERM2GENE=BTM,pvalueCutoff=0.05,pAdjustMethod = "BH") 
head(eBTM)
eBTM <- eBTM %>% as.data.frame() 
eBTM$Description
dotplotGsea(data = eBTM,topn = 5,order.by = 'NES',base_size=15,str.width=25,
            add.seg = T,
            line.col = 'orange',
            line.type = 'dashed')
# 获取BTM的terms
Monocytes <- c("enriched in monocytes (I) (M4.15)","enriched in monocytes (II) (M11.0)","enriched in monocytes (III) (M73)",
               "enriched in monocytes (IV) (M118.0)" ,"enriched in myeloid cells and monocytes (M81)")
Neutrophils <- c("enriched in neutrophils (I) (M37.1)","enriched in neutrophils (II) (M163)")
Inflammation <- c("TLR and inflammatory signaling (M16)","mitochondrial cluster (M235)","leukocyte activation and migration (M45)",
                  "type I interferon response (M127)")
DCs <- c("enriched in activated dendritic cells (I) (M119)","enriched in activated dendritic cells (II) (M165)", "enriched in dendritic cells (M168)")
Tcell <- c("enriched in T cells (I) (M7.0)","enriched in T cells (II) (M223)",
           "T cell activation (I) (M7.1)","T cell activation (II) (M7.3)","T cell activation (III) (M7.4)", "T cell activation (IV) (M52)",
           "T cell differentiation (M14)" ,"T cell differentiation (Th2) (M19)","CD4 T cell surface signature Th2-stimulated (S7)",
           "T cell activation and signaling (M5.1)","T cell surface, activation (M36)","signaling in T cells (I) (M35.0)")
Bcell <- c("enriched in B cells (I) (M47.0)","enriched in B cells (II) (M47.1)","enriched in B cells (III) (M47.2)","enriched in B cells (IV) (M47.3)",
           "enriched in B cells (V) (M47.4)","enriched in B cells (VI) (M69)",
           "B cell surface signature (S2)")
NKcell <- c("enriched in NK cells (I) (M7.2)","enriched in NK cells (II) (M61.0)","enriched in NK cells (III) (M157)",
            "enriched in NK cells (KIR cluster) (M61.1)" ,"enriched in NK cells (receptor activation) (M61.2)",
            "NK cell surface signature (S1)")

eBTMtmp <- eBTM[eBTM$ID %in% c(Monocytes,Neutrophils,Inflammation,DCs,Tcell,Bcell,NKcell),c('ID','setSize','NES','p.adjust','core_enrichment')]


GSEA_4time_BTM_GSEA <- read.delim2('GSEA_4time_BTM_GSEA.txt') %>% as.data.frame() 
GSEA_4time_BTM_GSEA$NES <- as.numeric(GSEA_4time_BTM_GSEA$NES)
GSEA_4time_BTM_GSEA$p.adjust <- as.numeric(GSEA_4time_BTM_GSEA$p.adjust)
unique(GSEA_4time_BTM_GSEA$ID)

GSEA_4time_BTM_GSEA$ID <- factor(GSEA_4time_BTM_GSEA$ID, levels = rev(c(Monocytes, Neutrophils, DCs, Inflammation, Tcell, Bcell, NKcell)))


head(GSEA_4time_BTM_GSEA)
ggplot(GSEA_4time_BTM_GSEA, aes(x = Group, y = ID)) +
  geom_point(aes(size = -log10(p.adjust), color = NES)) +
  scale_color_gradient2(low = "#5B7493", mid = "white", high = "#B98A82", midpoint = 0,limits = c(-4, 4)) +
  labs(x = "Group", y = "ID", size = "-log10(p.adjust)", color = "NES") +
  scale_size_continuous(
    breaks = c(-log10(0.01), -log10(0.05)),
    labels = c("<= 0.01", "0.01 - 0.05"),
    range = c(1, 8)
  )+
  geom_text(aes(label = setSize), hjust = 0, vjust = 0.5, size = 3, nudge_x = 0.2) +  # Add text annotations
  cowplot::theme_cowplot(14)
#提取每个细胞对应的基因
cell_types <- c(Monocytes, Neutrophils, DCs, Inflammation, Tcell, Bcell, NKcell)
Monocytesgene <- GSEA_4time_BTM_GSEA$core_enrichment[GSEA_4time_BTM_GSEA$ID %in% Monocytes]
all_genes <- character()
# Iterate through each row in the core_enrichment column
for (row in Monocytesgene) {
  # Extract genes using "/" as delimiter
  genes <- unlist(strsplit(row, "/"))
  all_genes <- c(all_genes, genes)
}
# Remove duplicates and empty strings
unique_genes <- unique(na.omit(all_genes))
Monocytesgene <- unique_genes

# 创建一个空的列表，用于存储每个细胞类型的基因
gene_lists <- list()
# 循环遍历每个细胞类型
for (cell_type in cell_types) {
  # 从 GSEA_4time_BTM_GSEA 数据框中提取与当前细胞类型相关的基因
  cell_genes <- GSEA_4time_BTM_GSEA$core_enrichment[GSEA_4time_BTM_GSEA$ID %in% cell_type]
  
  # 创建一个空的字符向量，用于存储当前细胞类型的所有基因
  all_genes <- character()
  
  # 循环遍历当前细胞类型的每一行
  for (row in cell_genes) {
    genes <- unlist(strsplit(row, "/"))
    all_genes <- c(all_genes, genes)
  }
  
  # 去除重复的基因和空字符串
  unique_genes <- unique(na.omit(all_genes))
  
  # 将当前细胞类型的唯一基因列表添加到 gene_lists 中
  gene_lists[[cell_type]] <- unique_genes
}
gene_lists
all_genes <- unlist(gene_lists)
unique_genes <- sort(unique(all_genes))
intersection_genes <- intersect(degs_temp[!degs_temp$DEG=='ns','SYMBOL'], unique_genes)
BTM_DE_genes <- unique(c(d1, d2, w1))#做差异基因跟


#get the eset_all

exprset1 <-exprs(palmieri_final)
exprset2 = exprset1[rownames(exprset1) %in% fData(palmieri_final)$PROBEID,] 
dim(exprset2)
gpl_anno = fData(palmieri_final)%>% 
  as.data.frame() %>%
  distinct( PROBEID, .keep_all = T ) # 去掉重复探针
rownames(gpl_anno) = gpl_anno$PROBEID
head( gpl_anno )

gpl_anno = fData(palmieri_final)[fData(palmieri_final)$PROBEID %in% rownames(exprset2),]

identical(fData(palmieri_final)$PROBEID, rownames(exprset2))
gpl_anno = gpl_anno[rownames(exprset2),] # 重新排序
identical( gpl_anno$PROBEID, rownames(exprset2))
exprset2 = cbind(gpl_anno,exprset2)

exprset3 = exprset2 %>% 
  group_by( SYMBOL) %>%
  distinct( SYMBOL, .keep_all = T ) # 从上往下
exprset3 <- exprset3[!is.na(exprset3$SYMBOL),] %>% as.data.frame()
table(is.na(exprset3$SYMBOL))
rownames(exprset3) <- exprset3$SYMBOL
eset_all  <- exprset3 [,!colnames(exprset3) %in% c("PROBEID", "SYMBOL", "GENENAME")]


Heatmatrix <- as.matrix(eset_all[BTM_DE_genes,]) 
legend_col = data.frame( row.names = colnames(palmieri_final),
                         Group = as.character(Biobase::pData(palmieri_final)$Factor.Value.MRAC.),
                         Time = as.character(Biobase::pData(palmieri_final)$Factor.Value.Time.)) # 设置分组标签 
legend_col$Group <- factor(legend_col$Group,level= c("Severe","Mild"))
col_fun = colorRamp2(c(-3, 0, 3), c("blue", "white", "red"))
col_fun(seq(-3, 3))

ComplexHeatmap::pheatmap(Heatmatrix,
         scale = 'row',
             annotation_col  = legend_col, fontsize=15,
         col = col_fun,
         cluster_cols = F,cluster_rows = T,
         cellwidth = 7,cellheight = 15,treeheight_row = 10,show_colnames = F,border_color = 'BLACK',
         column_split = legend_col$Time, 
         name = 'Row Z-score')

###针对BTM的GSEA结果进行可视化
gseaplot2(eBTM, geneSetID = 1:5, pvalue_table = T,rel_heights = c(1.5, 0.5, 0.5),base_size = 20,subplots=1:2,
          color = c("#4A475C", "#ACD4D6", "#A6BAAF",'#B98A82','#E4DBD2'), ES_geom = "line")
