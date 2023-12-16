#读取IPA数据
IPA <- readxl::read_excel('IPA_top500.xls')
IPA <- IPA[1:20,]
IPA$Molecules
IPA$Molecules<- as.character(IPA$Molecules)
IPA$`z-score`<- as.numeric(IPA$`z-score`)
IPA$`-log(B-H p-value)` <- as.numeric(IPA$`-log(B-H p-value)`)
IPA <- IPA[order(IPA$`-log(B-H p-value)`), ]
IPA_gene_lists <- strsplit(IPA$Molecules, ",")
IPA_finalgenes <- unique(unlist(IPA_gene_lists)) 


ggplot(IPA, aes(x = `-log(B-H p-value)`, y = fct_reorder(`Ingenuity Canonical Pathways`, `-log(B-H p-value)`), fill = `z-score`)) +
  geom_bar(stat = "identity", color = "black", size = 0.5) +
  labs(
    title = "Ingenuity Canonical Pathway Analysis",
    x = "-Log(adj.p)",
    y = "Canonical Pathways"
  ) +
  theme_minimal() +
  scale_fill_gradient2(low = "#56B4E9", mid = "white", high = "#CC79A7", midpoint = 0) +
  scale_y_discrete(labels = function(x) str_wrap(x, width = 30) )+
  theme_cowplot(13)+
  theme(axis.text.y = element_text(hjust = 1,face = "bold"),  # 调整y轴标签位置 
        axis.text.x = element_text(face = "bold"))


###Th1细胞的marker
Th1 <- read.delim2('Th1.txt')
Th1$Molecules<- as.character(Th1$Molecules)
Th1$Molecules <- gsub(' ','',Th1$Molecules)
Th1 <- Th1[3,]
Th1_gene_lists <- strsplit(Th1$Molecules, ",")
Th1_finalgenes <- unique(unlist(Th1_gene_lists))
Th1_finalgenes <-Th1_finalgenes[Th1_finalgenes %in% rownames(eset)]

###Th2细胞的marker
Th2 <- readxl::read_excel('Th2.xls')
Th2$Molecules<- as.character(Th2$Molecules)
Th2$Molecules <- gsub(' ','',Th2$Molecules)
Th2_gene_lists <- strsplit(Th2$Molecules, ",")
Th2_finalgenes <- unique(unlist(Th2_gene_lists))
Th2_finalgenes <-Th2_finalgenes[Th2_finalgenes %in% rownames(eset)]
Th2_finalgenes <- Th2_finalgenes[!Th2_finalgenes %in% Th1_finalgenes ]


###Treg细胞的marker
Treg <- readxl::read_excel('Treg.xls')
Treg$Molecules<- as.character(Treg$Molecules)
Treg$Molecules <- gsub(' ','',Treg$Molecules)
Treg_gene_lists <- strsplit(Treg$Molecules, ",")
Treg_finalgenes <- unique(unlist(Treg_gene_lists))
Treg_finalgenes <- Treg_finalgenes[Treg_finalgenes %in% rownames(eset)]
Treg_finalgenes <- Treg_finalgenes[!Treg_finalgenes %in% Th1_finalgenes]
Treg_finalgenes <- Treg_finalgenes[!Treg_finalgenes %in% Th2_finalgenes]
