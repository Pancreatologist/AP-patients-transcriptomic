#外部数据集验证
#读取GEO数据库进行验证
library(edgeR)
library(DESeq2)
count_data <- read.table(gzfile("GSE194331_HC_PAN_PANSEP_counts.txt.gz"), header = TRUE, row.names = 1) %>% as.data.frame()
count_data  <- count_data [!rownames(count_data)%in% c('ENSG00000206172', 'ENSG00000188536','ENSG00000244734', 'ENSG00000223609', 'ENSG00000213934', 'ENSG00000196565'),!colnames(count_data) %in% "PANWES003"]
sample_metadata <- read.delim2('sampleinfo.txt') %>% as.data.frame() 
sample_metadata$Sample.ID <- gsub("-", ".", sample_metadata$Sample.ID)
sample_metadata <- sample_metadata[!sample_metadata$Sample.ID=="PANWES003",]
table(colnames(count_data)==sample_metadata$Sample.ID)
design_matrix <- model.matrix(~Group, data=sample_metadata)
colnames(design_matrix) <- gsub("Group", "", colnames(design_matrix))

sample_metadata$Group <- factor(sample_metadata$Group)
dds <- DESeqDataSetFromMatrix(countData = count_data,
                              colData = sample_metadata,
                              design = ~Group)

# Starting from count matrices
DEvalidation <- bitr(c(top_up,top_down), fromType = 'SYMBOL',toType = 'ENSEMBL',OrgDb = org.Hs.eg.db,)
dds_DEvalidation <- dds[DEvalidation$ENSEMBL,]
dds_DEvalidation <- DESeq(dds_DEvalidation,test="LRT", reduced=~1)
res_DEvalidation <- results(dds_DEvalidation,contrast=c('Group',"Severe","Mild"),alpha=0.05)
summary(res_DEvalidation)

# 可视化
vsd <- vst(dds, blind=FALSE)
gene_expr <- assay(vsd)
assay(vsd) 
target_info <- sample_metadata[sample_metadata$Group %in% c('Mild','Severe'),]
top_up_validation <- bitr(top_up, fromType = 'SYMBOL',toType = 'ENSEMBL',OrgDb = org.Hs.eg.db)
top_down_validation <- bitr(top_down, fromType = 'SYMBOL',toType = 'ENSEMBL',OrgDb = org.Hs.eg.db)


gene_expr_box <- gene_expr[c(top_up_validation$ENSEMBL,top_down_validation$ENSEMBL),target_info$Sample.ID]

colnames(gene_expr_box)==target_info$Sample.ID
colnames(gene_expr_box) <-  target_info$Group
rownames(gene_expr_box)==c(top_up_validation$ENSEMBL,top_down_validation$ENSEMBL)
rownames(gene_expr_box) <- c(top_up_validation$SYMBOL,top_down_validation$SYMBOL)
gene_expr_long <- reshape2::melt(gene_expr_box, id.vars = "Gene", variable.name = "Group", value.name = "Expression")   
head(gene_expr_long)
gene_expr_long <- gene_expr_long %>%
  mutate(Category = case_when(
    Var1 %in% top_up_validation$SYMBOL ~ "up",
    Var1 %in% top_down_validation$SYMBOL ~ "down" 
    ))
gene_expr_long$Category <- factor(gene_expr_long$Category,levels = c("up","down"))
p <- ggplot(gene_expr_long, aes(x=Var1, y=Expression, color=Var2)) +
  geom_boxplot()+
  scale_color_manual(values = c('#E69F00','#009E73'))+
  theme(axis.text.x = element_text(angle=45,hjust = 1),
        axis.text = element_text(color = "black",size = 12))+
  stat_compare_means(aes(group = Var2,label = ..p.signif..),
                     method = "kruskal.test",label.y = 15,show.legend = FALSE)+
  theme(panel.grid.major = element_blank(),  
        panel.grid.minor = element_blank(),  
        panel.background = element_blank(),  
        axis.line = element_line(color = "black"))+ 
  theme(legend.position = "bottom")+
  facet_wrap(~Category, scales = "free")  # 根据基因类型分开
p
ggsave("rna-seq validation.pdf", plot = p, width = 8, height = 7, units = "in", dpi = 300)


