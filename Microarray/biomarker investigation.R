table(pData(palmieri_final)$Characteristics.individual.)
### DEGs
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
eset <- exprset3[,!colnames(exprset3) %in% c("PROBEID", "SYMBOL", "GENENAME")]

###用resample分割数据集
#set.seed(2023)
#pData(palmieri_final)|> glimpse()
#patientsinfo_split <- pData(palmieri_final)[pData(palmieri_final)$Factor.Value.Time.=='Day1',] %>%  
#  initial_split(prop = 0.7, strata = Factor.Value.MRAC.) # split based on Severity with 80:20
#discoverycohort_info  <- training(patientsinfo_split) %>% as.data.frame() #训练集
#table(discoverycohort_info$Factor.Value.MRAC.)
#validationcohort_info  <- testing(patientsinfo_split) %>% as.data.frame()  # 测试集
#table(validationcohort_info$Factor.Value.MRAC.)
#eset_discoverycohort <- eset[discoverycohort_info$Array.Data.File]
#eset_validationcohort <- eset[validationcohort_info$Array.Data.File]

#eset_discoverycohort <- removeBatchEffect(eset_discoverycohort,batch =factor(discoverycohort_info$Batch) )
#eset_validationcohort <- removeBatchEffect(eset_validationcohort,batch =factor(validationcohort_info$Batch))

###读取biomarker的分割数据集后的结果
Day1_total_info <- pData(palmieri_final)[pData(palmieri_final)$Factor.Value.Time.=='Day1',] 
discoverycohort_info  <- Day1_total_info[Day1_total_info$dataset =='discoverycohort',]
validationcohort_info  <- Day1_total_info[Day1_total_info$dataset =='validationcohort',]
eset_discoverycohort <- eset[discoverycohort_info$Array.Data.File]
eset_validationcohort <- eset[validationcohort_info$Array.Data.File]
###根据训练集进行DE分析
table(discoverycohort_info$Factor.Value.MRAC.)
u <- unique(discoverycohort_info$Factor.Value.MRAC.)
u <- c("Mild","Severe")  
f <- factor(discoverycohort_info$Factor.Value.MRAC., levels=u)
Batch <- factor(discoverycohort_info$Batch)
design_discoverycohort <- model.matrix(~Batch+f) #将Batch添加作为block
is.fullrank(design_discoverycohort)
nonEstimable(design_discoverycohort)
col_names <- colnames(design_discoverycohort) %>% gsub("^f", "", .)
colnames(design_discoverycohort) <- col_names
colnames(design_discoverycohort)[1] <- "Intercept"
rownames(design_discoverycohort) <- discoverycohort_info$Array.Data.File
#corfit <- duplicateCorrelation(eset_discoverycohort,design_discoverycohort,block=Batch)
#corfit$consensus#0.5863905
fit <- lmFit(eset_discoverycohort,design_discoverycohort) %>% eBayes()
degs_temp <- topTable(fit, coef=4,adjust="BH", n = Inf,sort.by = 'logFC')%>%na.omit
degs_temp = degs_temp  %>%
  mutate( DEG = factor( ifelse(adj.P.Val < 0.05,
                               ifelse(logFC > 0, 'up','down'),
                               'ns' ), 
                        levels = c("up", "ns", "down" ), ordered = F ) )%>%
  mutate( SYMBOL = rownames(degs_temp))
summary(degs_temp)
#degs_temp <- degs_temp[!degs_temp$DEG=='ns',]
top_up <- rownames(head(degs_temp[degs_temp$DEG != 'ns', ][order(degs_temp[degs_temp$DEG != 'ns','logFC'], decreasing = TRUE), ], 10))
top_down <- rownames(head(degs_temp[degs_temp$DEG != 'ns', ][order(degs_temp[degs_temp$DEG != 'ns','logFC']), ], 10))
degs_temp$delabel <- NA
degs_temp[c(top_up,top_down),'delabel'] <- degs_temp[c(top_up,top_down),'SYMBOL']
ggplot(data=degs_temp, aes(x=logFC, y=-log10(adj.P.Val), col=DEG, label=delabel)) +
  geom_point() + 
  theme_minimal() +
  geom_text_repel() +
  scale_color_manual(values=c("red","black","blue")) +
  theme_cowplot()+
  geom_hline(yintercept=-log10(0.05), col="red")


top_500_genes <- degs_temp %>%
  arrange(adj.P.Val) %>%  # 按照adj.P.Val列降序排列
  head(500)  
#write.csv(top_500_genes,file = 'top_500_genes_discoverycohort.csv')
#读取IPA基因
IPA <- readxl::read_excel('IPA_top500.xls')
IPA <- IPA[1:20,]
IPA$Molecules
IPA_gene_lists <- strsplit(IPA$Molecules, ",")
IPA_finalgenes <- unique(unlist(IPA_gene_lists))

IPA$`z-score`<- as.numeric(IPA$`z-score`)
IPA$`-log(B-H p-value)` <- as.numeric(IPA$`-log(B-H p-value)`)
IPA <- IPA[order(IPA$`-log(B-H p-value)`), ]

ggplot(IPA, aes(x = `-log(B-H p-value)`, y = fct_reorder(`Ingenuity Canonical Pathways`, `-log(B-H p-value)`), fill = `z-score`)) +
  geom_bar(stat = "identity", color = "black", size = 0.5) +
  labs(
    title = "Ingenuity Canonical Pathway Analysis",
    x = "-Log(adj.p)",
    y = "Canonical Pathways"
  ) +
  theme_minimal() +
  scale_fill_gradient2(low = "#56B4E9", mid = "white", high = "#CC79A7", midpoint = 0,limits = c(-2.5, 7)) +
  scale_y_discrete(labels = function(x) str_wrap(x, width = 30) )+
  theme_cowplot(13)+
  theme(axis.text.y = element_text(hjust = 1,face = "bold"),  # 调整y轴标签位置
        axis.text.x = element_text(face = "bold"))


###相关性筛选
library(caret)
df1 <- t(eset_discoverycohort[IPA_finalgenes,])
df2 = cor(df1)
hc = findCorrelation(df2,cutoff = 0.6, verbose = TRUE) # putt any value as a "cutoff" 
hc = sort(hc)
reduced_Data = df1[,-c(hc)]
colnames(reduced_Data)


### 用1000次LASSO进行进一步的筛选
lasso_genes <- function(data, response) {
  # Fit  lasso logistic regression model
  mdl <- cv.glmnet(x = data,
                   y = response,
                   k = 10,
                   #lambda = seq(0.05, 1, by = 0.01),
                   family = "binomial",
                   type.measure = "mse",
                   maxit = 1e7,
  )
  
  # What genes are included in model?
  mdl_genes <- rownames(coef(mdl))[coef(mdl)[,1]!= 0]
  
  # Remove intercept
  mdl_genes <- mdl_genes[-1]
  
  return(mdl_genes)
  
}
overlapGroups <- function (listInput, sort = TRUE) {
  # listInput could look like this:
  # $one
  # [1] "a" "b" "c" "e" "g" "h" "k" "l" "m"
  # $two
  # [1] "a" "b" "d" "e" "j"
  # $three
  # [1] "a" "e" "f" "g" "h" "i" "j" "l" "m"
  listInputmat    <- fromList(listInput) == 1
  #     one   two three
  # a  TRUE  TRUE  TRUE
  # b  TRUE  TRUE FALSE
  #...
  # condensing matrix to unique combinations elements
  listInputunique <- unique(listInputmat)
  grouplist <- list()
  # going through all unique combinations and collect elements for each in a list
  for (i in 1:nrow(listInputunique)) {
    currentRow <- listInputunique[i,]
    myelements <- which(apply(listInputmat,1,function(x) all(x == currentRow)))
    attr(myelements, "groups") <- currentRow
    grouplist[[paste(colnames(listInputunique)[currentRow], collapse = ":")]] <- myelements
    myelements
    # attr(,"groups")
    #   one   two three 
    # FALSE FALSE  TRUE 
    #  f  i 
    # 12 13 
  }
  if (sort) {
    grouplist <- grouplist[order(sapply(grouplist, function(x) length(x)), decreasing = TRUE)]
  }
  attr(grouplist, "elements") <- unique(unlist(listInput))
  return(grouplist)
  # save element list to facilitate access using an index in case rownames are not named
}

eset_discoverycohort_lasso <- eset_discoverycohort[colnames(reduced_Data),] %>% t()%>%  
  as.data.frame() %>% 
  mutate(severity=discoverycohort_info$Factor.Value.MRAC.)
eset_discoverycohort_lasso$severity <- as.numeric(case_when(eset_discoverycohort_lasso$severity == 'Mild'~ 0,eset_discoverycohort_lasso$severity == 'Severe'~ 1))
set.seed(2023)
x <- eset_discoverycohort_lasso[,!colnames(eset_discoverycohort_lasso) %in% 'severity'] %>% as.matrix()
y <- eset_discoverycohort_lasso$severity
lasso_genes <- replicate(1e3, lasso_genes(x,
                                          y))
#saveRDS(lasso_genes,file = "1000_lasso_genes_IPA_top10terms_withCor_discoverycohort.rds")
names(lasso_genes) <- paste0("Sim-", 1:length(lasso_genes))
#lasso_genes <- readRDS("1000_lasso_genes_IPA_top10terms_discoverycohort.rds")
upset_lasso_genes <- upset(fromList(lasso_genes),
                           nsets = length(lasso_genes))
overlap_genes <- overlapGroups(lasso_genes)
for (i in 1:length(overlap_genes)) {
  print(paste(i, sum(attr(overlap_genes[[i]], "groups"))))
}
consistent_genes <- list()
for (i in c(1:8)) {
  # Index of genes belonging to all groups
  idx <- as.numeric(names(overlap_genes[[i]]))
  
  # Identify genes and add to list
  consistent_genes[[i]] <- attr(overlap_genes, "elements")[idx]
}
consistent_genes <- unlist(consistent_genes)
consistent_genes
model_LR <- glm(severity ~ ., 
                data = eset_discoverycohort_lasso[,c("severity",consistent_genes)], 
                family = "binomial")


###用测试集验证
validationcohort_info$Array.Data.File == colnames(eset_validationcohort)
validationcohort <- eset_validationcohort %>% t()%>%  
  as.data.frame() %>% 
  mutate(severity=validationcohort_info$Factor.Value.MRAC.)
validationcohort$severity <- as.numeric(case_when(validationcohort$severity == 'Mild'~ 0,validationcohort$severity == 'Severe'~ 1))


jco <- c("#2874C5","#EABF00")
test_pred_LR <- NULL 
test_pred_LR <- rbind.data.frame(test_pred_LR,
                                 data.frame(prob = predict(model_LR, newdata = validationcohort,type="response"),
                                            group = validationcohort$severity,
                                            stringsAsFactors = F),
                                 stringsAsFactors = F)
plot.roc(test_pred_LR$group,test_pred_LR$prob,ylim=c(0,1),xlim=c(1,0),
         smooth=F, #绘制平滑曲线
         ci=TRUE, 
         main="",
         col=jco[1],#线的颜色
         lwd=2, #线的粗细
         legacy.axes=T,
         print.auc = T)

### 时间队列验证
discoverycohort_time_info <- pData(palmieri_final)[pData(palmieri_final)$Characteristics.individual. %in% discoverycohort_info$Characteristics.individual.,]
eset_discoverycohort_time <- eset[IPA_finalgenes,discoverycohort_time_info$Array.Data.File]
time_discoverycohort <- factor(discoverycohort_time_info$Factor.Value.Time.)
patientsID_discoverycohort <- discoverycohort_time_info$Characteristics.individual.
design_timecompare <- model.matrix(~0 +time_discoverycohort)
colnames(design_timecompare) <- gsub("time_discoverycohort", "",colnames(design_timecompare))
#corfit <- duplicateCorrelation(eset_discoverycohort_time,design_timecompare,block=patientsID_discoverycohort)
#corfit$consensus#0.5820433
fit <- lmFit(eset_discoverycohort_time ,design_timecompare,block=patientsID_discoverycohort,correlation=0.5820433)
contrast <- makeContrasts(Day2-Day1,Day7-Day2,Day14-Day7,levels=design_timecompare)
fit2 <- contrasts.fit(fit, contrast) %>% eBayes()
results <- decideTests(fit2,adjust.method='BH')
vennDiagram(results,include=c("up", "down"),
            counts.col=c("red", "blue"),
            circle.col = c("red", "blue", "green3"))
down <- rownames(results[results[, 1] == -1 &results[, 2] == -1 & results[, 3] == -1, ])
down
up <- rownames(results[results[, 1] == 1 &results[, 2] == 1 & results[, 3] == 1, ])
up
consistent_genes <- c(up,down)

##时间序列
head(eset_discoverycohort_time)
table(discoverycohort_time_info$Time.MRAC)
#计算Day1均值
eset_OneDay_Mild <- eset_discoverycohort_time[,discoverycohort_time_info$Time.MRAC == 'Day1_Mild']
eset_OneDay_Mild_mean <- rowMeans(eset_OneDay_Mild) %>% as.data.frame()
eset_OneDay_Severe <- eset_discoverycohort_time[,discoverycohort_time_info$Time.MRAC == 'Day1_Severe']
eset_OneDay_Severe_mean <- rowMeans(eset_OneDay_Severe) %>% as.data.frame()
#计算Day2均值
eset_TwoDay_Mild <- eset_discoverycohort_time[,discoverycohort_time_info$Time.MRAC == 'Day2_Mild']
eset_TwoDay_Mild_mean <- rowMeans(eset_TwoDay_Mild) %>% as.data.frame()
eset_TwoDay_Severe <- eset_discoverycohort_time[,discoverycohort_time_info$Time.MRAC == 'Day2_Severe']
eset_TwoDay_Severe_mean <- rowMeans(eset_TwoDay_Severe) %>% as.data.frame()
#计算Day7均值
eset_OneWeek_Mild <- eset_discoverycohort_time[,discoverycohort_time_info$Time.MRAC == 'Day7_Mild']
eset_OneWeek_Mild_mean <- rowMeans(eset_OneWeek_Mild) %>% as.data.frame()
eset_OneWeek_Severe <- eset_discoverycohort_time[,discoverycohort_time_info$Time.MRAC == 'Day7_Severe']
eset_OneWeek_Severe_mean <- rowMeans(eset_OneWeek_Severe) %>% as.data.frame()
#计算Day14均值
eset_TwoWeek_Mild <- eset_discoverycohort_time[,discoverycohort_time_info$Time.MRAC == 'Day14_Mild']
eset_TwoWeek_Mild_mean <- rowMeans(eset_TwoWeek_Mild) %>% as.data.frame()
eset_TwoWeek_Severe <- eset_discoverycohort_time[,discoverycohort_time_info$Time.MRAC == 'Day14_Severe']
eset_TwoWeek_Severe_mean <- rowMeans(eset_TwoWeek_Severe) %>% as.data.frame()

table(rownames(eset_OneDay_Mild_mean)==rownames(eset_TwoWeek_Severe_mean))
eset_time_mean <- cbind(eset_OneDay_Mild_mean,eset_TwoDay_Mild_mean,eset_OneWeek_Mild_mean,eset_TwoWeek_Mild_mean,eset_OneDay_Severe_mean,eset_TwoDay_Severe_mean,eset_OneWeek_Severe_mean,eset_TwoWeek_Severe_mean)
colnames(eset_time_mean) <- c('OneDay_Mild','TwoDay_Mild','OneWeek_Mild','TwoWeek_Mild','OneDay_Severe','TwoDay_Severe','OneWeek_Severe','TwoWeek_Severe')
eset_time_mean <- as.matrix(eset_time_mean)
eset_time_mean <- eset_time_mean[IPA_finalgenes,]
mfuzz_class <- new('ExpressionSet',exprs = eset_time_mean )
mfuzz_class <- filter.NA(mfuzz_class, thres = 0.25)
mfuzz_class <- fill.NA(mfuzz_class, mode = 'mean')
mfuzz_class <- filter.std(mfuzz_class, min.std = 0)
mfuzz_class <- standardise(mfuzz_class)
# 基于 fuzzy c-means 的算法进行聚类，详情 ?mfuzz
set.seed(666)
cluster_num <- 2
mfuzz_cluster <- mfuzz(mfuzz_class, c = cluster_num, m = mestimate(mfuzz_class))
mfuzz.plot2(mfuzz_class, cl = mfuzz_cluster, mfrow = c(2, 6), time.labels = colnames(eset_time_mean),xlab="")
table(mfuzz_cluster$cluster)
mfuzz_DEgene <- mfuzz_cluster$cluster
mfuzz_DEgene <- order(mfuzz_DEgene,decreasing = F)
gene_names <- names(mfuzz_cluster$cluster)
sorted_gene_names <- gene_names[order((mfuzz_cluster$cluster),decreasing = F)]
#对cluster富集分析
names(mfuzz_cluster$cluster[mfuzz_cluster$cluster==1])
names(mfuzz_cluster$cluster)

#使用tidymodel发现重要变量
#Train a model
set.seed(666)
eset_discoverycohort_lasso <- eset_discoverycohort[IPA_finalgenes,] %>% t()%>%  
  as.data.frame() %>% 
  mutate(severity=discoverycohort_info$Factor.Value.MRAC.)
eset_discoverycohort_lasso$severity <- as.numeric(case_when(eset_discoverycohort_lasso$severity == 'Mild'~ 0,eset_discoverycohort_lasso$severity == 'Severe'~ 1))
validationcohort_info$Array.Data.File == colnames(eset_validationcohort)
validationcohort <- eset_validationcohort %>% t()%>%  
  as.data.frame() %>% 
  mutate(severity=validationcohort_info$Factor.Value.MRAC.)
validationcohort$severity <- as.numeric(case_when(validationcohort$severity == 'Mild'~ 0,validationcohort$severity == 'Severe'~ 1))
#set.seed(2023)
eset_rec <- recipe(severity ~ ., data = eset_discoverycohort_lasso) %>%
  #update_role(gender, new_role = "gender") %>%
  step_corr(all_predictors(),threshold = 0.7) %>% 
  step_zv(all_numeric(), -all_outcomes()) %>%
  step_dummy(all_nominal(), -all_outcomes()) %>% 
  step_normalize(all_numeric(), -all_outcomes())%>%
  prep(strings_as_factors = FALSE)

lasso_spec <- linear_reg(penalty = 0.1, mixture = 1) %>%
  set_engine("glmnet") %>% 
  set_mode("regression")

wf <- workflow() %>%add_recipe(eset_rec)

lasso_fit <- wf %>%  add_model(lasso_spec) %>%
  fit(data = eset_discoverycohort_lasso)

lasso_fit %>%
  pull_workflow_fit() %>%
  tidy()
#Tune lasso parameters
eset_boot <- bootstraps(eset_discoverycohort_lasso, strata = severity)
tune_spec <- linear_reg(penalty = tune(), mixture = 1) %>%
  set_engine("glmnet")
lambda_grid <- grid_regular(penalty(), levels = 50)
doParallel::registerDoParallel()
set.seed(666)
lasso_grid <- tune_grid(
  wf %>% add_model(tune_spec),
  resamples = eset_boot,
  grid = lambda_grid
)

lasso_grid %>% #visualization of performance with the regularization parameter.
  collect_metrics() %>%
  ggplot(aes(penalty, mean, color = .metric)) +
  geom_errorbar(aes(
    ymin = mean - std_err,
    ymax = mean + std_err
  ),
  alpha = 0.5
  ) +
  geom_line(size = 1.5) +
  facet_wrap(~.metric, scales = "free", nrow = 2) +
  scale_x_log10() +
  theme_cowplot(14)+
  theme(legend.position = "none")
lowest_rmse <- lasso_grid %>%
  select_best("rmse", maximize = FALSE)

final_lasso <- finalize_workflow(
  wf %>% add_model(tune_spec),
  lowest_rmse
) %>% fit(eset_discoverycohort_lasso)

final_lasso  %>%
  pull_workflow_fit() %>%
  vi(lambda = lowest_rmse$penalty) %>%
  mutate(
    Importance = abs(Importance),
    Variable = fct_reorder(Variable, Importance)
  ) %>%
  ggplot(aes(x = Importance, y = Variable, fill = Sign)) +
  geom_col() +
  theme_cowplot(14)+
  scale_x_continuous(expand = c(0, 0)) +
  labs(y = NULL)

test_pred <- validationcohort %>% 
  select(severity) %>% 
  bind_cols(final_lasso %>% predict(new_data = validationcohort))

plot.roc(test_pred$severity,test_pred$.pred,ylim=c(0,1),xlim=c(1,0),
         smooth=F, #绘制平滑曲线
         ci=TRUE, 
         main="",
         col='blue',#线的颜色
         lwd=2, #线的粗细
         legacy.axes=T,
         print.auc = T)

PRROC_obj <- pr.curve(scores.class0 = test_pred$.pred, weights.class0=test_pred$severity, curve=TRUE)
plot(PRROC_obj,color=F)

gene_panel <- final_lasso  %>%
  pull_workflow_fit() %>%
  vi(lambda = lowest_rmse$penalty) %>%
  mutate(
    Importance = abs(Importance),
    Variable = fct_reorder(Variable, Importance)
  ) 
gene_panel <- gene_panel[!gene_panel$Importance==0,]
gene_panel <- gene_panel$Variable
gene_panel <- as.character(gene_panel)


# 引入cibersorts结果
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
    cols = -c(Mixture, Group, Time,Group_Time),  # 保留 Mixture、Group 和 Time 列，其余列转换为长格式
    names_to = "Property",  # 新的列名，表示细胞类型
    values_to = "Value"  # 新的列名，表示测量值
  )
heatmatrix_long$Group <- factor(heatmatrix_long$Group,levels = c("Mild","Severe")) 
heatmatrix_long$Time <- factor(heatmatrix_long$Time,levels = c("Day1",'Day2','Day7',"Day14"))
heatmatrix_long$Group_Time <- factor(heatmatrix_long$Group_Time,levels = c("Mild_Day1",'Severe_Day1','Mild_Day2','Severe_Day2',"Mild_Day7",
                                                                           'Severe_Day7','Mild_Day14','Severe_Day14')) 
heatmatrix_long$Group_Time <- gsub("_", " ", heatmatrix_long$Group_Time)
heatmatrix_long$Property <- gsub("_", " ", heatmatrix_long$Property)
p_immune <- ggplot(heatmatrix_long,aes(fct_reorder(Property,Value),Value,fill = Group_Time)) + 
  geom_boxplot(outlier.shape = 21,color = "black") + 
  scale_fill_npg()+
  #theme_bw() + 
  labs(x = NULL, y = "Estimated fractions") +
  theme(legend.position = "top") + 
  theme(panel.border = element_rect(size = 0.1))+theme_cowplot(14)+ 
  theme(axis.text.x = element_text(angle=45,hjust = 1),
        axis.text = element_text(color = "black",size = 12))+
  stat_compare_means(aes(group = Group_Time,label = ..p.signif..),
                     method = "t.test",label.y = 20)+
  facet_wrap(. ~Time,nrow = 4)
p_immune

###PCA聚类
exp_palmieri <- Biobase::exprs(palmieri_eset_norm) #the min of expr is 1.78, so i add 1 to all the data which can make sure there is no negative number when it log2 transformed 
PCA <- prcomp(t(exp_palmieri), scale = T)
percentVar <- round(100*PCA$sdev^2/sum(PCA$sdev^2),1)
sd_ratio <- sqrt(percentVar[2] / percentVar[1])
#check the batch, timepoint and MRAC
dataGG <- data.frame(PC1 = PCA$x[,1], PC2 = PCA$x[,2],
                     Severity =
                       Biobase ::pData(palmieri_eset_norm)$Factor.Value.MRAC.,
                     Time =
                       factor(Biobase::pData(palmieri_eset_norm)$Factor.Value.Time.,levels = c("Day1","Day2","Day7","Day14")),
                     Batch =
                       as.factor(Biobase ::pData(palmieri_eset_norm)$Batch),
                     Time_MRAC =
                       factor(Biobase::pData(palmieri_eset_norm)$Time.MRAC,levels = c("Day1_Mild","Day1_Severe","Day2_Mild","Day2_Severe","Day7_Mild","Day7_Severe","Day14_Mild","Day14_Severe")))
day1 <- ggplot(dataGG[dataGG$Time=='Day1',], aes(PC1, PC2)) +
  geom_point(aes(shape = Time, colour = Severity)) +
  ggtitle("Day1") +
  xlab(paste0("PC1, VarExp: ", percentVar[1], "%")) +
  ylab(paste0("PC2, VarExp: ", percentVar[2], "%")) +
  theme(plot.title = element_text(hjust = 0.5)) +
  coord_fixed(ratio = sd_ratio) +
  scale_fill_lancet()+
  scale_color_lancet()+
  theme_cowplot(10)+theme(legend.position = "none")
day2 <- ggplot(dataGG[dataGG$Time=='Day2',], aes(PC1, PC2)) +
  geom_point(aes(shape = Time, colour = Severity)) +
  ggtitle("Day2") +
  xlab(paste0("PC1, VarExp: ", percentVar[1], "%")) +
  theme(plot.title = element_text(hjust = 0.5)) +
  coord_fixed(ratio = sd_ratio) +
  scale_fill_lancet()+
  scale_color_lancet()+
  theme_cowplot(10)+theme(legend.position = "none")+
  theme(axis.title.y=element_blank())
day7 <- ggplot(dataGG[dataGG$Time=='Day7',], aes(PC1, PC2)) +
  geom_point(aes(shape = Time, colour = Severity)) +
  ggtitle("Day7") +
  xlab(paste0("PC1, VarExp: ", percentVar[1], "%")) +
  theme(plot.title = element_text(hjust = 0.5)) +
  coord_fixed(ratio = sd_ratio) +
  scale_fill_lancet()+
  scale_color_lancet()+
  theme_cowplot(10)+theme(legend.position = "none")+
  theme(axis.title.y=element_blank())
day14 <- ggplot(dataGG[dataGG$Time=='Day14',], aes(PC1, PC2)) +
  geom_point(aes(shape = Time, colour = Severity)) +
  ggtitle("Day14") +
  xlab(paste0("PC1, VarExp: ", percentVar[1], "%")) +
  theme(plot.title = element_text(hjust = 0.5)) +
  coord_fixed(ratio = sd_ratio) +
  scale_fill_lancet()+
  scale_color_lancet()+
  theme_cowplot(10)+
  #theme(legend.position = "none")+
  theme(axis.title.y=element_blank())
(day1|day2|day7|day14)
ggsave(filename = 'PCA对于4个时间点的严重分型图.pdf',width = 9,height = 3)


###性别的亚组分析 
patientsinfo <- readxl::read_excel('Patientsinfo.xlsx') %>% as.data.frame() 
rownames(patientsinfo) <-  patientsinfo$Array.Data.File 
eset_gender <- eset[,patientsinfo$Array.Data.File]
gender <- factor(patientsinfo$Gender,c("Female","Male"))
table(gender)
batch <- factor(patientsinfo$Batch)
design_gender <- model.matrix(~0 +gender)
colnames(design_gender) <- gsub("gender", "",colnames(design_gender))
#corfit <- duplicateCorrelation(eset_gender,design_gender,block=batch)
#corfit$consensus#0.1063042
fit <- lmFit(eset_gender,design_gender,block=batch,correlation=0.1063042)
contrast <- makeContrasts(Male-Female,levels=design_gender)
fit2 <- contrasts.fit(fit, contrast) %>% eBayes()
results <- decideTests(fit2,adjust.method='BH')
vennDiagram(results,include=c("up", "down"),
            counts.col=c("red", "blue"),
            circle.col = c("red", "blue", "green3"))
degs_temp <- topTable(fit2, coef=1,adjust="BH", n = Inf,sort.by = 'logFC')%>%na.omit
degs_temp = degs_temp  %>%
  mutate( DEG = factor( ifelse(adj.P.Val < 0.05,
                               ifelse(logFC > 0, 'up','down'),
                               'ns' ), 
                        levels = c("up", "ns", "down" ), ordered = F ) )%>%
  mutate( SYMBOL = rownames(degs_temp))
summary(degs_temp)
#degs_temp <- degs_temp[!degs_temp$DEG=='ns',]
degs_temp$delabel <- NA
degs_temp[gene_panel,'delabel'] <- degs_temp[gene_panel,'SYMBOL']
ggplot(data=degs_temp, aes(x=logFC, y=-log10(adj.P.Val), col=DEG, label=delabel)) +
  geom_point() + 
  theme_minimal() +
  theme_cowplot(13)+
  geom_text_repel() +
  scale_color_manual(values=c("red","black","blue")) +
  theme_cowplot()+
  geom_hline(yintercept=-log10(0.05), col="red")
DEG_gender <-degs_temp[gene_panel,c('logFC','adj.P.Val','SYMBOL')] %>% 
  mutate(Group = rep('Gender'))

###local_complications
patientsinfo <- readxl::read_excel('Patientsinfo.xlsx') %>% as.data.frame()
rownames(patientsinfo) <-  patientsinfo$Array.Data.File 
eset_local_complications <- eset[,patientsinfo$Array.Data.File]
local_complications <- factor(patientsinfo$local_complications,c("Yes","No"))
table(local_complications)
batch <- factor(patientsinfo$Batch)
design_local_complications <- model.matrix(~0 +local_complications)
colnames(design_local_complications) <- gsub("local_complications", "",colnames(design_local_complications))
#corfit <- duplicateCorrelation(eset_local_complications,design_local_complications,block=batch)
#corfit$consensus#0.1036383
fit <- lmFit(eset_local_complications,design_local_complications,block=batch,correlation=0.1036383)
contrast <- makeContrasts(Yes-No,levels=design_local_complications)
fit2 <- contrasts.fit(fit, contrast) %>% eBayes()
results <- decideTests(fit2,adjust.method='BH')
degs_temp <- topTable(fit2, coef=1,adjust="BH", n = Inf,sort.by = 'logFC')%>%na.omit
degs_temp = degs_temp  %>%
  mutate( DEG = factor( ifelse(adj.P.Val < 0.05,
                               ifelse(logFC > 0, 'up','down'),
                               'ns' ), 
                        levels = c("up", "ns", "down" ), ordered = F ) )%>%
  mutate( SYMBOL = rownames(degs_temp))
summary(degs_temp)
#degs_temp <- degs_temp[!degs_temp$DEG=='ns',]
degs_temp$delabel <- NA
degs_temp[gene_panel,'delabel'] <- degs_temp[gene_panel,'SYMBOL']
ggplot(data=degs_temp, aes(x=logFC, y=-log10(adj.P.Val), col=DEG, label=delabel)) +
  geom_point() + 
  theme_minimal() +
  geom_text_repel() +
  scale_color_manual(values=c("red","black","blue")) +
  theme_cowplot(15)+
  geom_hline(yintercept=-log10(0.05), col="red")
DEG_local_complications <-degs_temp[gene_panel,c('logFC','adj.P.Val','SYMBOL')] %>% 
  mutate(Group = rep('local_complications'))

###systemic_complications
patientsinfo <- readxl::read_excel('Patientsinfo.xlsx') %>% as.data.frame()
rownames(patientsinfo) <-  patientsinfo$Array.Data.File 
eset_systemic_complications <- eset[,patientsinfo$Array.Data.File]
systemic_complications <- factor(patientsinfo$systemic_complications,c("Yes","No"))
table(systemic_complications)
batch <- factor(patientsinfo$Batch)
design_systemic_complications <- model.matrix(~0 +systemic_complications)
colnames(design_systemic_complications) <- gsub("systemic_complications", "",colnames(design_systemic_complications))
#corfit <- duplicateCorrelation(eset_systemic_complications,design_systemic_complications,block=batch)
#corfit$consensus#0.106659
fit <- lmFit(eset_systemic_complications,design_systemic_complications,block=batch,correlation=0.106659)
contrast <- makeContrasts(Yes-No,levels=design_systemic_complications)
fit2 <- contrasts.fit(fit, contrast) %>% eBayes()
results <- decideTests(fit2,adjust.method='BH')
degs_temp <- topTable(fit2, coef=1,adjust="BH", n = Inf,sort.by = 'logFC')%>%na.omit
degs_temp = degs_temp  %>%
  mutate( DEG = factor( ifelse(adj.P.Val < 0.05,
                               ifelse(logFC > 0, 'up','down'),
                               'ns' ), 
                        levels = c("up", "ns", "down" ), ordered = F ) )%>%
  mutate( SYMBOL = rownames(degs_temp))
summary(degs_temp)
#degs_temp <- degs_temp[!degs_temp$DEG=='ns',]
degs_temp$delabel <- NA
degs_temp[gene_panel,'delabel'] <- degs_temp[gene_panel,'SYMBOL']
ggplot(data=degs_temp, aes(x=logFC, y=-log10(adj.P.Val), col=DEG, label=delabel)) +
  geom_point() + 
  theme_minimal() +
  geom_text_repel() +
  scale_color_manual(values=c("red","black","blue")) +
  theme_cowplot(15)+
  geom_hline(yintercept=-log10(0.05), col="red")
DEG_systemic_complications <-degs_temp[gene_panel,c('logFC','adj.P.Val','SYMBOL')] %>% 
  mutate(Group = rep('systemic_complications'))

###Persistent_organ_failure
patientsinfo <- readxl::read_excel('Patientsinfo.xlsx') %>% as.data.frame()
rownames(patientsinfo) <-  patientsinfo$Array.Data.File 
eset_Persistent_organ_failure <- eset[,patientsinfo$Array.Data.File]
Persistent_organ_failure <- factor(patientsinfo$Persistent_organ_failure,c("Yes","No"))
table(Persistent_organ_failure)
batch <- factor(patientsinfo$Batch)
design_Persistent_organ_failure <- model.matrix(~0 +Persistent_organ_failure)
colnames(design_Persistent_organ_failure) <- gsub("Persistent_organ_failure", "",colnames(design_Persistent_organ_failure))
#corfit <- duplicateCorrelation(eset_Persistent_organ_failure,design_Persistent_organ_failure,block=batch)
#corfit$consensus#0.10546
fit <- lmFit(eset_Persistent_organ_failure,design_Persistent_organ_failure,block=batch,correlation=0.10546)
contrast <- makeContrasts(Yes-No,levels=design_Persistent_organ_failure)
fit2 <- contrasts.fit(fit, contrast) %>% eBayes()
results <- decideTests(fit2,adjust.method='BH')
degs_temp <- topTable(fit2, coef=1,adjust="BH", n = Inf,sort.by = 'logFC')%>%na.omit
degs_temp = degs_temp  %>%
  mutate( DEG = factor( ifelse(adj.P.Val < 0.05,
                               ifelse(logFC > 0, 'up','down'),
                               'ns' ), 
                        levels = c("up", "ns", "down" ), ordered = F ) )%>%
  mutate( SYMBOL = rownames(degs_temp)) 
summary(degs_temp)
#degs_temp <- degs_temp[!degs_temp$DEG=='ns',]
degs_temp$delabel <- NA
degs_temp[gene_panel,'delabel'] <- degs_temp[gene_panel,'SYMBOL']
ggplot(data=degs_temp, aes(x=logFC, y=-log10(adj.P.Val), col=DEG, label=delabel)) +
  geom_point() + 
  theme_minimal() +
  geom_text_repel() +
  scale_color_manual(values=c("red","black","blue")) +
  theme_cowplot(15)+
  geom_hline(yintercept=-log10(0.05), col="red")
DEG_Persistent_organ_failure <-degs_temp[gene_panel,c('logFC','adj.P.Val','SYMBOL')] %>% 
  mutate(Group = rep('Persistent_organ_failure'))
### 将亚组分析的结果可视化
DEsummary <- rbind(DEG_Persistent_organ_failure, DEG_systemic_complications, DEG_local_complications, DEG_gender)
DEsummary$SYMBOL <- factor(DEsummary$SYMBOL,levels = gene_panel)
DEsummary_tidy <- 
  DEsummary |> 
  pivot_longer(cols = -c(Group, adj.P.Val,SYMBOL),  
               names_to = "logFC", 
               values_to = "Value")
DEsummary_tidy$Group <- factor(DEsummary_tidy$Group,levels = c("Persistent_organ_failure","systemic_complications" ,"local_complications","Gender"))
DEsummary_tidy$SYMBOL <- factor(DEsummary_tidy$SYMBOL,levels = gene_panel)
ggplot(DEsummary_tidy, aes(Group, SYMBOL, fill = Value)) +
  geom_tile() +
  scale_fill_gradient2(low = "blue", high = "red", limits = c(-2, 2)) +
  geom_text(aes(label = ifelse(adj.P.Val < 0.001, "<0.001", ifelse(adj.P.Val < 0.05, paste(round(adj.P.Val, 3), "*"), round(adj.P.Val, 3))))) +
              theme(text = element_text(size = 10, family = "Arial", face = "bold"))+
  theme_cowplot(12)
ggsave(filename = '亚组分析结果.pdf',width = 5,height = 6)

            
