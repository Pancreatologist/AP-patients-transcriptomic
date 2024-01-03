heatmatrix <- read.delim2('CIBERSORT_Results.txt')
sample_group_mapping <- data.frame(
  Sample = colnames(palmieri_final),
  Group = Biobase::pData(palmieri_final)$Factor.Value.MRAC.,
  Time = Biobase::pData(palmieri_final)$Factor.Value.Time.
)
rownames(heatmatrix)=heatmatrix$Mixture 
heatmatrix_mapped <- heatmatrix %>%
  left_join(sample_group_mapping, by = c("Mixture" = "Sample")) 
columns_to_convert <- setdiff(names(heatmatrix_mapped), c("Mixture", "Group", "Time"))
heatmatrix_numeric <- heatmatrix_mapped
heatmatrix_numeric[columns_to_convert] <- lapply(heatmatrix_mapped[columns_to_convert], as.numeric)
heatmatrix <- as_tibble(heatmatrix_numeric)
heatmatrix
heatmatrix<- heatmatrix %>%
  select(-c(Absolute.score..sig.score., P.value, RMSE, Correlation))  


summary(heatmatrix)
heatmatrix_long <- heatmatrix %>%
  mutate(Group_Time = paste(Group, Time, sep = "_")) %>% 
  pivot_longer(
  cols = -c(Mixture, Group, Time,Group_Time),  # 
  names_to = "Property",  
  values_to = "Value"  
)
heatmatrix_long$Group <- factor(heatmatrix_long$Group,levels = c("Mild","Severe"))
heatmatrix_long$Time <- factor(heatmatrix_long$Time,levels = c("Day1",'Day2','Day7',"Day14"))
heatmatrix_long$Group_Time <- factor(heatmatrix_long$Group_Time,levels = c("Mild_Day1",'Severe_Day1','Mild_Day2','Severe_Day2',"Mild_Day7",
                                                                    'Severe_Day7','Mild_Day14','Severe_Day14'))
ggplot(heatmatrix_long, aes(fill=Property, y=Value, x=Group_Time)) + 
  geom_bar(position="fill", stat="identity")+
  scale_fill_manual(values = unique(c(pal_npg("nrc")(10),pal_nejm("default")(8),pal_jama("default")(7))))+
  theme_cowplot()+
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5, hjust=1))
ggsave('cibersort.pdf',limitsize = F,width = 6,height = 4)
