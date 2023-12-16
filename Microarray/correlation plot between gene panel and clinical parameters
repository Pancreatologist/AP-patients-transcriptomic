###读取临床指标
library(linkET)
patientsinfo <- readxl::read_excel('Patientsinfo.xlsx') %>% as.data.frame()
rownames(patientsinfo) <-  patientsinfo$Array.Data.File 




patientsinfo_discoverycohort <- patientsinfo[colnames(eset_discoverycohort),]

eset_gene_panel <- t(eset[gene_panel,patientsinfo$Array.Data.File])

rownames(eset_gene_panel)==patientsinfo$Array.Data.File #检查行名是否匹配

eset_gene_panel <- eset_gene_panel %>% as.data.frame() %>% 
  mutate(CRP_Day1 = patientsinfo$crp) %>% 
  mutate(HCT_Day1= patientsinfo$haematocrit) %>% 
  mutate(NLR_Day1 = patientsinfo$neutrophils/patientsinfo$lymphocytes)%>% 
  mutate(Amylase_Day1=patientsinfo$amylase) %>% 
  mutate(SIRS_Day1 = patientsinfo$sirs) %>% 
  mutate(Lactate_Day1=patientsinfo$lactate) %>% 
  mutate(Creatinine_Day1 = patientsinfo$creatinine) %>%  
  mutate(Age=patientsinfo$Age) %>% 
  mutate(Gender = patientsinfo$Gender) %>%
  mutate(Local_complications =patientsinfo$local_complications) %>% 
  mutate(Systemic_complications = patientsinfo$systemic_complications)  %>% 
  mutate(Persistent_organ_failure = patientsinfo$Persistent_organ_failure) 
eset_gene_panel$Age <- as.numeric(eset_gene_panel$Age)
eset_gene_panel$Gender <- as.numeric(case_when(eset_gene_panel$Gender == 'Female'~ 0,eset_gene_panel$Gender == 'Male'~ 1))
eset_gene_panel$Local_complications <- as.numeric(case_when(eset_gene_panel$Local_complications == 'No'~ 0,eset_gene_panel$Local_complications == 'Yes'~ 1))
eset_gene_panel$Systemic_complications <- as.numeric(case_when(eset_gene_panel$Systemic_complications == 'No'~ 0,eset_gene_panel$Systemic_complications == 'Yes'~ 1))
eset_gene_panel$Persistent_organ_failure <- as.numeric(case_when(eset_gene_panel$Persistent_organ_failure == 'No'~ 0,eset_gene_panel$Persistent_organ_failure == 'Yes'~ 1))
summary(eset_gene_panel)
### 基因panel跟临床特征的相关性
eset_gene_panel
which(colnames(eset_gene_panel) %in% gene_panel)
eset_gene_panel[,colnames(eset_gene_panel)[!(colnames(eset_gene_panel) %in% gene_panel)]]
mantel02 <- fortify_mantel(eset_gene_panel[,which(colnames(eset_gene_panel) %in% gene_panel)],eset_gene_panel[,colnames(eset_gene_panel)[!(colnames(eset_gene_panel) %in% gene_panel)]])%>% 
  mutate(r = cut(r, breaks = c(-Inf, 0.25, 0.5, Inf), 
                 labels = c("<0.25", "0.25-0.5", ">=0.5"),
                 right = FALSE),
         p.value = cut(p.value, breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
                       labels = c("<0.001", "0.001-0.01", "0.01-0.05", ">=0.05"),
                       right = FALSE))

qcorrplot(correlate(eset_gene_panel[,colnames(eset_gene_panel)[!(colnames(eset_gene_panel) %in% gene_panel)]]), type = "upper", diag = FALSE) +
  geom_colour() +
  geom_couple(aes(colour = p.value, size = r), 
              data = mantel02, 
              curvature = nice_curvature()) +
  scale_size_manual(values = c(0.5, 1, 2)) +
  scale_colour_manual(values = color_pal(3)) +
  guides(size = guide_legend(title = "Mantel's r",
                             override.aes = list(colour = "grey35"), 
                             order = 2),
         colour = guide_legend(title = "Mantel's p", 
                               override.aes = list(size = 3), 
                               order = 1))+
  scale_fill_gradient2(low = "#9483E1",mid = "white",high = "#E11953",midpoint=0,limits = c(-1, 1)) +
  theme_cowplot(10)+
  remove_axis("x")




### 基因与BTM富集分析的相关性
immunesignature <- eBTM[eBTM$ID %in%c(Monocytes,Neutrophils,Inflammation,DCs,Tcell,Bcell,NKcell),'core_enrichment'] %>% as.data.frame()
rownames(immunesignature) <- eBTM[eBTM$ID %in%c(Monocytes,Neutrophils,Inflammation,DCs,Tcell,Bcell,NKcell),'ID']
colnames(immunesignature) <- 'Genes'
summary(immunesignature)
immunesignature_list <- list()
# 遍历每一行，将基因列表作为子列表添加到大列表中
for (i in 1:nrow(immunesignature)) {
  row_name <- rownames(immunesignature)[i]
  genes_vector <- strsplit(immunesignature$Genes[i], "/")[[1]]
  gene_list <- list(genes_vector)
  names(gene_list) <- row_name
  immunesignature_list <- c(immunesignature_list, gene_list)
}


eset_discoverycohort[gene_panel,]
immune.score <- gsva(expr =  as.matrix(eset_discoverycohort),
                     immunesignature_list, 
                     method = "ssgsea")

immune.score <- t(immune.score)[colnames(eset_discoverycohort),]
table(rownames(immune.score) == rownames(t(eset_discoverycohort[gene_panel,])))
immune_cor <- cbind(t(eset_discoverycohort[gene_panel,]),immune.score) %>% as.data.frame()

colnames(immune_cor)[!(colnames(immune_cor) %in% gene_panel)] 

mante_gene <- fortify_mantel(immune_cor[gene_panel],immune_cor[,colnames(immune_cor)[!(colnames(immune_cor) %in% gene_panel)]])%>% 
  mutate(r = cut(r, breaks = c(-Inf, 0.25, 0.5, Inf), 
                 labels = c("<0.25", "0.25-0.5", ">=0.5"),
                 right = FALSE),
         p.value = cut(p.value, breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
                       labels = c("<0.001", "0.001-0.01", "0.01-0.05", ">=0.05"),
                       right = FALSE))

qcorrplot(correlate(immune_cor[,colnames(immune_cor)[!(colnames(immune_cor) %in% gene_panel)]]), type = "lower", diag = FALSE) +
  geom_colour() +
  geom_couple(aes(colour = p.value, size = r), 
              data = mante_gene, 
              curvature = nice_curvature()) +
  scale_size_manual(values = c(0.5, 1, 2)) +
  scale_colour_manual(values = color_pal(3)) +
  guides(size = guide_legend(title = "Mantel's r",
                             override.aes = list(colour = "grey35"), 
                             order = 2),
         colour = guide_legend(title = "Mantel's p", 
                               override.aes = list(size = 3), 
                               order = 1))+
  scale_fill_gradient2(low = "#9483E1",mid = "white",high = "#E11953",midpoint=0,limits = c(-1, 1)) +
  remove_axis("x")


