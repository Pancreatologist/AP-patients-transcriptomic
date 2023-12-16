library(IOBR) 
###免疫浸润分析
eset_withoutbatch <- removeBatchEffect(eset, pData(palmieri_final)$Batch)#先去批次效应

# EPIC 
im_epic <- deconvo_tme(eset = eset_withoutbatch,
                       method = "epic",
                       arrays = T,
                       reference= 'lm22'
)
im_epic <- im_epic %>% 
  mutate(Group=pData(palmieri_final)$Factor.Value.MRAC.) %>% 
  mutate(Time=pData(palmieri_final)$Factor.Value.Time.)

im_epic$Time <- factor(im_epic$Time,levels = c("Day1","Day2","Day7","Day14"))
im_epic <- im_epic %>%
  pivot_longer(cols = -c(ID,Group, Time),
               names_to = "Cell_Type",
               values_to = "Count") 
im_epic$Cell_Type <- gsub('_EPIC','',im_epic$Cell_Type)
im_epic$Cell_Type <- gsub('otherCells','Neutrophils',im_epic$Cell_Type)
im_epic$Cell_Type <- gsub('CAFs','AFs',im_epic$Cell_Type)
ggplot(im_epic,aes(fct_reorder(Cell_Type,Count),Count,fill = Group)) + 
  geom_boxplot(outlier.shape = 21,color = "black") + 
  scale_fill_manual(values = c('#D55E00','#CC79A7'))+ 
  theme_cowplot(12)+ 
  facet_wrap(~Time,nrow = 4)+
  labs(x = NULL, y = "Estimated fractions") +
  theme(legend.position = "top") + 
  theme(axis.text.x = element_text(angle=45,hjust = 1),
        axis.text = element_text(color = "black",size = 12))+
  ylim(0, 1) +
  stat_compare_means(aes(group = Group,label = ..p.signif..),
                     method = "kruskal.test",label.y = 0.75)
