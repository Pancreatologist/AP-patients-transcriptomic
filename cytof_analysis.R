R_LIBS_USER=“/users/wudi/wudi/volatile/R_libs/4.2.2”
module load apps/R/4.2.2/gcc-11.2.0+lapack-3.5.0+blas-3.6.0

R

.libPaths()
[1] "/users/wudi/gridware/share/R/4.2.2" 
[2] "/opt/gridware/depots/e2b91392/el7/pkg/apps/R/4.2.2/gcc-11.2.0+lapack-3.5.0+blas-3.6.0/lib64/R/library"

library(readxl)
library(CATALYST)
library(cowplot)
library(flowCore)
library(ggplot2)
library(SingleCellExperiment)
library(ComplexHeatmap)


p1='/users/wudi/cytof_Day1'

fs1=list.files(p1,'*fcs')
fs <- read.flowSet(files = fs1,path = p1)



md <- read_excel('day1_metadata.xlsx')
panel <- read_excel('PBMC_panel.xlsx')
md$condition <- factor(md$condition, levels = c('HV',"Mild", "Severe"))
md$sample_id <- factor(md$sample_id, 
                       levels = md$sample_id[order(md$condition)])

all(panel$fcs_colname %in% colnames(fs))

# construct SingleCellExperiment
sce <- prepData(fs, panel, md,features = panel$fcs_colname)

MDS <- pbMDS(sce, color_by = "condition",label_by = "sample_id")
ggsave(MDS ,filename = "MDS.pdf",width = 20,height = 10)

NRS <- plotNRS(sce, features = "type", color_by = "condition")
ggsave(NRS,filename = "NRS.pdf",width = 20,height = 10)
rm(ExprHeatmap，fs，MDS，NRS)

# run t-SNE/UMAP on at most 500/1000 cells per sample
set.seed(2023666)
sce <- cluster(sce, features = "type",
               xdim = 10, ydim = 10, maxK = 20, seed = 2023666)
ExprHeatmap_tSNE <- plotExprHeatmap(sce, features = "type",  
                by = "cluster_id", k = "meta20", 
                bars = TRUE, perc = TRUE)
pdf(file="ExprHeatmap_tSNE.pdf")
draw(ExprHeatmap_tSNE)
dev.off()
rm(ExprHeatmap_tSNE)
gc()

ClusterExprs <- plotClusterExprs(sce, k = "meta20", features = "type")

sce <- runDR(sce, "TSNE", cells = 1000, features = "type")
TSNE_Foxp3 <- plotDR(sce, "TSNE", color_by = "FoxP3")
ggsave('TSNE_Foxp3.pdf',TSNE_Foxp3,limitsize = F)
rm(TSNE_Foxp3)
gc()


p1 <- plotDR(sce, "TSNE", color_by = "meta20", facet_by = "condition")
ggsave('TSNE_condition.pdf',p1,limitsize = F)

p2 <- plotDR(sce, "TSNE", color_by = "meta20", facet_by = "sample_id")
ggsave('TSNE_sample.pdf',p2,limitsize = F)


plotCodes(sce, k = "meta20")
plotMultiHeatmap(sce, 
                 hm1 = "type",  k = "som100", m = "meta20", 
                 row_anno = FALSE, col_anno = FALSE, bars = TRUE, perc = TRUE)
