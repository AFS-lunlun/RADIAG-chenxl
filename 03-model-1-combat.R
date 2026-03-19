rm(list=ls()) 
getwd()
# options("repos" = c(CRAN="http://mirrors.ustc.edu.cn/CRAN/"))
# options(BioC_mirror="https://mirrors.tuna.tsinghua.edu.cn/bioconductor")
library(limma)
library(parallel)
library(BiocGenerics)
library(Biobase)
library(preprocessCore)
library(affy)
library(edgeR)
library(gcrma)
library(affyPLM)
library(affycoretools)
library(AgiMicroRna)
library(dbplyr)
library(stringr)  
#install_github("jmzeng1314/idmap1")
#install_github("jmzeng1314/idmap2")
#install_github("jmzeng1314/idmap3")

library(usethis)
library(devtools)
# library(idmap1)
# library(idmap2)
# library(idmap3)
# library(GEOquery)
intersects <- function (...) {
  Reduce(intersect, list(...))
}
#intersects(x, y, z,... )
# load(file = './02-bulk_data-deg/output/02-6-gene pool.Rdata')

### 诊断（RA vs HC/Normal；可选 RA vs OA） ----------------------------------------
# A. 滑膜/滑膜组织（Synovial membrane/tissue）诊断
# - 训练集（主训练，样本量大/覆盖面广）
# - GSE89408（Synovial membrane，Normal/OA/RA 都有且 RA 很大）
# - GSE55235（Synovial tissue，Normal/OA/RA）
# - GSE55457（Synovial tissue，Normal/OA/RA）
load(file = './01-bulk_data/output/01-output-GSE89408-ex-phe-group.Rdata')
load(file = './01-bulk_data/output/01-output-GSE55235-ex-phe-group.Rdata')
load(file = './01-bulk_data/output/01-output-GSE55457-ex-phe-group.Rdata')

# - 外部验证集（独立队列，多个小队列做“多外部验证”更可信）
# - GSE12021（Synovial membrane）
# - GSE206848（Synovial membrane）
# - GSE1919（Synovial tissue）
# - GSE7307（Synovial membrane）
# - GSE77298（Synovial membrane）
load(file = './01-bulk_data/output/01-output-GSE12021-ex-phe-group.Rdata')
load(file = './01-bulk_data/output/01-output-GSE206848-ex-phe-group.Rdata')
load(file = './01-bulk_data/output/01-output-GSE1919-ex-phe-group.Rdata')
load(file = './01-bulk_data/output/01-output-GSE7307-ex-phe-group.Rdata')
load(file = './01-bulk_data/output/01-output-GSE77298-ex-phe-group.Rdata')

# B. 外周血诊断（Whole blood）
# - GSE93272（样本更大：Normal 43 / RA 232）
load(file = './01-bulk_data/output/01-output-GSE93272-ex-phe-group.Rdata')
# - GSE120178（Normal 20 / RA 127）
load(file = './01-bulk_data/output/01-output-GSE120178-ex-phe-group.Rdata')


### 去批次效应，诊断 datasets.  ----------------------------------------
## GSE12021 GSE89408 GSE206848 GSE55235 GSE55457 GSE1919 GSE7307 GSE77298 
{
  ### 提取样本
  table(phe_GSE12021$group)
  table(phe_GSE12021[phe_GSE12021$group != 'OA',]$group)
  sample_GSE12021 <- phe_GSE12021[phe_GSE12021$group != 'OA',]$geo_accession
  ex_GSE12021 <- ex_GSE12021[,sample_GSE12021]
  phe_GSE12021 <- phe_GSE12021[sample_GSE12021, ]
  colnames(ex_GSE12021)
  phe_GSE12021$geo_accession
  group_GSE12021 <- phe_GSE12021$group
  group_GSE12021
  
  table(phe_GSE89408$group)
  table(phe_GSE89408[phe_GSE89408$group != 'OA',]$group)
  sample_GSE89408 <- phe_GSE89408[phe_GSE89408$group != 'OA',]$geo_accession
  ex_GSE89408 <- ex_GSE89408[,sample_GSE89408]
  phe_GSE89408 <- phe_GSE89408[sample_GSE89408, ]
  colnames(ex_GSE89408)
  phe_GSE89408$geo_accession
  group_GSE89408 <- phe_GSE89408$group
  group_GSE89408
  
  table(phe_GSE206848$group)
  table(phe_GSE206848[phe_GSE206848$group != 'OA',]$group)
  sample_GSE206848 <- phe_GSE206848[phe_GSE206848$group != 'OA',]$geo_accession
  ex_GSE206848 <- ex_GSE206848[,sample_GSE206848]
  phe_GSE206848 <- phe_GSE206848[sample_GSE206848, ]
  colnames(ex_GSE206848)
  phe_GSE206848$geo_accession
  group_GSE206848 <- phe_GSE206848$group
  group_GSE206848
  
  table(phe_GSE55235$group)
  table(phe_GSE55235[phe_GSE55235$group != 'OA',]$group)
  sample_GSE55235 <- phe_GSE55235[phe_GSE55235$group != 'OA',]$geo_accession
  ex_GSE55235 <- ex_GSE55235[,sample_GSE55235]
  phe_GSE55235 <- phe_GSE55235[sample_GSE55235, ]
  colnames(ex_GSE55235)
  phe_GSE55235$geo_accession
  group_GSE55235 <- phe_GSE55235$group
  group_GSE55235
  
  table(phe_GSE55457$group)
  table(phe_GSE55457[phe_GSE55457$group != 'OA',]$group)
  sample_GSE55457 <- phe_GSE55457[phe_GSE55457$group != 'OA',]$geo_accession
  ex_GSE55457 <- ex_GSE55457[,sample_GSE55457]
  phe_GSE55457 <- phe_GSE55457[sample_GSE55457, ]
  colnames(ex_GSE55457)
  phe_GSE55457$geo_accession
  group_GSE55457 <- phe_GSE55457$group
  group_GSE55457
  
  table(phe_GSE1919$group)
  table(phe_GSE1919[phe_GSE1919$group != 'OA',]$group)
  sample_GSE1919 <- phe_GSE1919[phe_GSE1919$group != 'OA',]$geo_accession
  ex_GSE1919 <- ex_GSE1919[,sample_GSE1919]
  phe_GSE1919 <- phe_GSE1919[sample_GSE1919, ]
  colnames(ex_GSE1919)
  phe_GSE1919$geo_accession
  group_GSE1919 <- phe_GSE1919$group
  group_GSE1919
  
  
  
  # 数据框  行名取交集
  list_geo <- c("GSE12021", "GSE89408", "GSE206848", 'GSE55235', 'GSE55457' ,'GSE1919' ,'GSE7307', 'GSE77298',"GSE93272", "GSE120178")
  list_geo[[1]]
  
  list_ex <- list(ex_GSE12021, ex_GSE89408, ex_GSE206848,ex_GSE55235, ex_GSE55457, ex_GSE1919, ex_GSE7307, ex_GSE77298,ex_GSE93272, ex_GSE120178)
  
  names(list_ex)  <-  list_geo
  list_ex[[1]]
  
  list_group <- list(group_GSE12021, group_GSE89408, group_GSE206848,group_GSE55235, group_GSE55457, group_GSE1919, group_GSE7307, group_GSE77298,group_GSE93272, group_GSE120178)
  
  names(list_group)  <-  list_geo
  list_group[[1]]
  
  dat1 <- list_ex[[1]]; dat1[1:5,1:5];min(dat1);max(dat1)
  dat2 <- list_ex[[2]]; dat2[1:5,1:5];min(dat2);max(dat2)
  dat3 <- list_ex[[3]]; dat3[1:5,1:5];min(dat3);max(dat3)
  dat4 <- list_ex[[4]]; dat4[1:5,1:5];min(dat4);max(dat4)
  dat5 <- list_ex[[5]]; dat5[1:5,1:5];min(dat5);max(dat5)
  dat6 <- list_ex[[6]]; dat6[1:5,1:5];min(dat6);max(dat6)
  dat7 <- list_ex[[7]]; dat7[1:5,1:5];min(dat7);max(dat7)
  dat8 <- list_ex[[8]]; dat8[1:5,1:5];min(dat8);max(dat8)
  dat9 <- list_ex[[9]]; dat9[1:5,1:5];min(dat9);max(dat9)
  dat10 <- list_ex[[10]]; dat10[1:5,1:5];min(dat10);max(dat10)
  

  dat1 <- log(list_ex[[1]]+1); dat1[1:5,1:5];min(dat1);max(dat1)
  dat2 <- log(list_ex[[2]]+1); dat2[1:5,1:5];min(dat2);max(dat2)
  dat3 <- log(list_ex[[3]]+1); dat3[1:5,1:5];min(dat3);max(dat3)
  dat4 <- log(list_ex[[4]]+1); dat4[1:5,1:5];min(dat4);max(dat4)
  dat5 <- log(list_ex[[5]]+1); dat5[1:5,1:5];min(dat5);max(dat5)
  dat6 <- log(list_ex[[6]]+1); dat6[1:5,1:5];min(dat6);max(dat6)
  dat7 <- log(list_ex[[7]]+1); dat7[1:5,1:5];min(dat7);max(dat7)
  dat8 <- log(list_ex[[8]]+1); dat8[1:5,1:5];min(dat8);max(dat8)  
  # dat9 <- log(list_ex[[9]]+1); dat9[1:5,1:5];min(dat9);max(dat9)
  dat10 <- log(list_ex[[10]]+1); dat10[1:5,1:5];min(dat10);max(dat10)
  
  # 使用 normalizeBetweenArrays 去除批次效应
  intersects <- function (...) {
    Reduce(intersect, list(...))
  }
  #intersects(x, y, z,... )
  common_rows <- intersects(rownames(dat1), 
                            rownames(dat2),
                            rownames(dat3),
                            rownames(dat4), 
                            rownames(dat5),
                            rownames(dat6),
                            rownames(dat7), 
                            rownames(dat8),
                            rownames(dat9), 
                            rownames(dat10)
  )
  

  exp_prognosis <- cbind(
    dat1[common_rows, ],dat2[common_rows, ],dat3[common_rows, ], dat4[common_rows, ],dat5[common_rows, ],dat6[common_rows, ],dat7[common_rows, ],dat8[common_rows, ])
  Group_prognosis = c(list_group[[1]],list_group[[2]],list_group[[3]],list_group[[4]],list_group[[5]],list_group[[6]],list_group[[7]],list_group[[8]])
  table(Group_prognosis)

  # Normal     RA 
  #  82        215 
  getwd()
  # save(common_rows,Group_prognosis,exp_prognosis,file = "03-model/output/03-final-combat-prognosis.Rdata")
  
  
  ## 查看批次效应
  ## 各选10各样本，箱线图看批次效应
  exp <- exp_prognosis
  norm_data <- as.data.frame(exp) 
  min(norm_data)
  max(norm_data)
  library(dplyr )
  # "GSE12021", "GSE89408", "GSE206848", 'GSE55235', 'GSE55457' ,'GSE1919' ,'GSE7307', 'GSE77298'
  box_draw <- norm_data %>% select(
    colnames(dat1)[1:5],
    colnames(dat2)[1:5], 
    colnames(dat3)[1:5],
    colnames(dat4)[1:5],
    colnames(dat5)[1:5], 
    colnames(dat6)[1:5] ,
    colnames(dat7)[1:5],
    colnames(dat8)[1:5] 
    
  )
  pdf("03-model/output/03-final-combat.boxplot.before-prognosis.pdf", width = 12, height = 4)  # 单位 in (英寸)
  boxplot(box_draw, col = "lightblue",las = 2)
  dev.off()
  
  ## 去除批次效应
  
  library(sva)
  
  batch <- c(rep(list_geo[[1]], ncol(dat1)), 
             rep(list_geo[[2]], ncol(dat2)),
             rep(list_geo[[3]], ncol(dat3)),
             rep(list_geo[[4]], ncol(dat4)), 
             rep(list_geo[[5]], ncol(dat5)),
             rep(list_geo[[6]], ncol(dat6)),
             rep(list_geo[[7]], ncol(dat7)), 
             rep(list_geo[[8]], ncol(dat8))
  ) #批次信息
  combat_data <- ComBat(norm_data, batch = batch)
  #combat_data2 <- ComBat_seq(counts = as.matrix(norm_data), batch = batch,group = Group)
  
  ####
  
  ## 看一下去除之后的
  combat_data_draw <- combat_data %>% data.frame() %>% 
    select(       colnames(dat1)[1:5],
                  colnames(dat2)[1:5], 
                  colnames(dat3)[1:5],
                  colnames(dat4)[1:5],
                  colnames(dat5)[1:5], 
                  colnames(dat6)[1:5] ,
                  colnames(dat7)[1:5],
                  colnames(dat8)[1:5] 
    )
  pdf("03-model/output/03-final-combat.boxplot.after-prognosis.pdf", width = 12, height = 4)  # 单位 in (英寸)
  boxplot(combat_data_draw, col = "lightblue",las = 2)
  dev.off()
  
  library(FactoMineR)##没有请先安装
  library(factoextra)
  pre.pca <- PCA(t(norm_data),graph = FALSE)
  pdf("03-model/output/03-final-combat.pca.before-prognosis.pdf", width = 5, height = 4)  # 单位 in (英寸)
  fviz_pca_ind(pre.pca,
               geom= "point",
               col.ind = batch,
               addEllipses = TRUE,
               legend.title="Group"  )
  dev.off()
  
  after.pca <- PCA(t(combat_data),graph = FALSE)
  pdf("03-model/output/03-final-combat.pca.after-prognosis.pdf", width = 5, height = 4)  # 单位 in (英寸)
  fviz_pca_ind(after.pca,
               geom= "point", 
               col.ind = batch,
               addEllipses = TRUE,
               legend.title="Group"  )
  dev.off()
  
  ## ##### 去除批次效应后的负值
  library(preprocessCore)
  combat_ex <- normalize.quantiles(combat_data)
  combat_ex[1:4,1:4]
  
  neg_count <- sum(combat_ex < 0, na.rm = TRUE)
  total_count <- length(combat_ex)
  cat("负值比例:", neg_count / total_count * 100, "%\n")
  # 查看负值的分布
  # hist(combat_ex[combat_ex < 0], main = "负值分布", xlab = "负值")
  hist(combat_ex, main = "值分布", xlab = "值")
  combat_ex[combat_ex<0]
  # 假设表达数据为矩阵 combat_ex（行是基因，列是样本）
  combat_ex[combat_ex < 0] <- 0
  rownames(combat_ex) <- rownames(combat_data) 
  colnames(combat_ex) <- colnames(combat_data)
  combat_ex[1:4,1:4]
  
  combat_ex_prognosis <- na.omit(combat_ex)
  combat_group_prognosis <- Group_prognosis
  
  
  save(combat_ex_prognosis,combat_group_prognosis,exp_prognosis,
       file = "03-model/output/03-final-combat-prognosis.Rdata")
  
  write.csv2(as.data.frame(combat_ex_prognosis) ,
             file = '03-model/output/03-final-prognosis.csv' )
  
  meta_synovial <- data.frame(
  sample_id = colnames(combat_ex_prognosis),
  gse = batch,
  diagnosis = as.character(combat_group_prognosis)
)

  head(meta_synovial)
  write.csv(meta_synovial,
          file = "03-model/output/03-synovial_diagnosis_meta.csv",
          row.names = FALSE)

  save(meta_synovial, file = "03-model/output/03-synovial_diagnosis_meta.Rdata")

} 
  

# B. 外周血诊断（Whole blood）
# - GSE93272（样本更大：Normal 43 / RA 232）
# - GSE120178（Normal 20 / RA 127）
{


  exp_prognosis_pbmc <- cbind(dat9[common_rows, ],dat10[common_rows, ])
  Group_prognosis_pbmc <- c(list_group[[9]],list_group[[10]])
  
  table(Group_prognosis_pbmc)
  
  # Normal     RA 
  #    63      359 
  getwd()

  ## 查看批次效应
  ## 各选10各样本，箱线图看批次效应
  exp <- exp_prognosis_pbmc
  norm_data <- as.data.frame(exp) 
  min(norm_data)
  max(norm_data)
  library(dplyr )
  # "GSE12021", "GSE89408", "GSE206848", 'GSE55235', 'GSE55457' ,'GSE1919' ,'GSE7307', 'GSE77298'
  box_draw <- norm_data %>% select(
    colnames(dat9)[1:5],
    colnames(dat10)[1:5]
    
  )
  pdf("03-model/output/03-final-combat.boxplot.before-prognosis_pbmc.pdf", width = 3, height = 4)  # 单位 in (英寸)
  boxplot(box_draw, col = "lightblue",las = 2)
  dev.off()
  
  ## 去除批次效应
  
  library(sva)
  
  batch <- c(rep(list_geo[[9]], ncol(dat9)), 
             rep(list_geo[[10]], ncol(dat10))
  ) #批次信息
  combat_data <- ComBat(norm_data, batch = batch)
  #combat_data2 <- ComBat_seq(counts = as.matrix(norm_data), batch = batch,group = Group)
  
  ####
  
  ## 看一下去除之后的
  combat_data_draw <- combat_data %>% data.frame() %>% 
    select(        colnames(dat9)[1:5],
                   colnames(dat10)[1:5]
    )
  pdf("03-model/output/03-final-combat.boxplot.after-prognosis_pbmc.pdf", width = 3, height = 4)  # 单位 in (英寸)
  boxplot(combat_data_draw, col = "lightblue",las = 2)
  dev.off()
  
  library(FactoMineR)##没有请先安装
  library(factoextra)
  pre.pca <- PCA(t(norm_data),graph = FALSE)
  pdf("03-model/output/03-final-combat.pca.before-prognosis_pbmc.pdf", width = 5, height = 4)  # 单位 in (英寸)
  fviz_pca_ind(pre.pca,
               geom= "point",
               col.ind = batch,
               addEllipses = TRUE,
               legend.title="Group"  )
  dev.off()
  
  after.pca <- PCA(t(combat_data),graph = FALSE)
  pdf("03-model/output/03-final-combat.pca.after-prognosis_pbmc.pdf", width = 5, height = 4)  # 单位 in (英寸)
  fviz_pca_ind(after.pca,
               geom= "point", 
               col.ind = batch,
               addEllipses = TRUE,
               legend.title="Group"  )
  dev.off()
  
  ## ##### 去除批次效应后的负值
  library(preprocessCore)
  combat_ex <- normalize.quantiles(combat_data)
  combat_ex[1:4,1:4]
  
  neg_count <- sum(combat_ex < 0, na.rm = TRUE)
  total_count <- length(combat_ex)
  cat("负值比例:", neg_count / total_count * 100, "%\n")
  # 查看负值的分布
  # hist(combat_ex[combat_ex < 0], main = "负值分布", xlab = "负值")
  hist(combat_ex, main = "值分布", xlab = "值")
  combat_ex[combat_ex<0]
  # 假设表达数据为矩阵 combat_ex（行是基因，列是样本）
  combat_ex[combat_ex < 0] <- 0
  rownames(combat_ex) <- rownames(combat_data) 
  colnames(combat_ex) <- colnames(combat_data)
  combat_ex[1:4,1:4]
  
  combat_ex_prognosis_pbmc <- na.omit(combat_ex)
  combat_group_prognosis_pbmc <- Group_prognosis_pbmc
  
  
  save(combat_ex_prognosis_pbmc,combat_group_prognosis_pbmc,exp_prognosis_pbmc,
       file = "03-model/output/03-final-combat-prognosis-pbmc.Rdata")
  
  write.csv2(as.data.frame(combat_ex_prognosis_pbmc) ,
             file = '03-model/output/03-final-prognosis-pbmc.csv' )
  
  meta_pbmc <- data.frame(
    sample_id = colnames(combat_ex_prognosis_pbmc),
    gse = batch,
    diagnosis = as.character(combat_group_prognosis_pbmc)
  )
  
  head(meta_pbmc)
  write.csv(meta_pbmc,
            file = "03-model/output/03-pbmc_diagnosis_meta.csv",
            row.names = FALSE)
  
  save(meta_pbmc, file = "03-model/output/03-pbmc_diagnosis_meta.Rdata")
}





### 响应（anti‑TNF：R vs NR，用 Pre/BT 做预测） ----------------------------------------
# 主方案：以血液来源为主（更符合临床可用性）
# - 训练集（尽量同域，先做稳）
# - GSE129705（Whole blood，R72/NR56，且有 Pre/Post，infliximab or adalimumab）
# - GSE42296（PBMC，R26/NR12，且有 Pre/Post，adalimumab）
load(file = './01-bulk_data/output/01-output-GSE129705-ex-phe-group.Rdata')
load(file = './01-bulk_data/output/01-output-GSE42296-ex-phe-group.Rdata')

# - 外部验证集（跨队列/跨来源/跨药物的泛化测试）
# - GSE138746（PBMC，R38/NR41，均为pre，adalimumab (ADA) or etanercept (ETN) ）
# - GSE33377（White blood cells，R18/NR24，均为pre，infliximab/adalimumab）
load(file = './01-bulk_data/output/01-output-GSE138746-ex-phe-group.Rdata')
load(file = './01-bulk_data/output/01-output-GSE33377-ex-phe-group.Rdata')

# - 组织外部验证（更难，但很加分）
# - GSE15602（Synovial tissue，R8/NR3，adalimumab） # 均为post，去掉
# - GSE198520（Synovial tissue，R64/NR28，且有 Pre/Post）
# load(file = './01-bulk_data/output/01-output-GSE15602-ex-phe-group.Rdata')
load(file = './01-bulk_data/output/01-output-GSE198520-ex-phe-group.Rdata')

## GSE198520 GSE129705 GSE42296
{
  sample_GSE129705 <- phe_GSE129705[phe_GSE129705$`visit_time:ch1` == 'BASELINE',]$title
  ex_GSE129705 <- ex_GSE129705[,sample_GSE129705]
  phe_GSE129705 <- phe_GSE129705[sample_GSE129705, ]
  colnames(ex_GSE129705)
  phe_GSE129705$title
  group_GSE129705 <- phe_GSE129705$group
  
  sample_GSE198520 <- phe_GSE198520[phe_GSE198520$`timepoint:ch1` == 'Pre',]$title
  ex_GSE198520 <- ex_GSE198520[,sample_GSE198520]
  phe_GSE198520 <- phe_GSE198520[sample_GSE198520, ]
  colnames(ex_GSE198520)
  phe_GSE198520$title
  group_GSE198520 <- phe_GSE198520$group
  
  sample_GSE42296 <- phe_GSE42296[phe_GSE42296$`treatment:ch1` == 'Before treatment',]$geo_accession
  ex_GSE42296 <- ex_GSE42296[,sample_GSE42296]
  phe_GSE42296 <- phe_GSE42296[sample_GSE42296, ]
  colnames(ex_GSE42296)
  phe_GSE42296$geo_accession
  group_GSE42296 <- phe_GSE42296$group
  
  group_GSE33377
  group_GSE138746
  table(group_GSE129705)
  table(group_GSE198520)
  table(group_GSE42296)
  table(group_GSE33377)
  table(group_GSE138746)
  
  # 数据框  行名取交集
  list_geo <- c("GSE198520", "GSE129705", "GSE42296", 'GSE33377', 'GSE138746')
  list_geo[[1]]
  
  list_ex <- list(ex_GSE198520, ex_GSE129705, ex_GSE42296,  ex_GSE33377, ex_GSE138746)
  
  names(list_ex)  <-  list_geo
  list_ex[[1]]
  
  list_group <- list(group_GSE198520, group_GSE129705, group_GSE42296,  group_GSE33377, group_GSE138746)
  
  names(list_group)  <-  list_geo
  list_group[[1]]
  
  dat1 <- list_ex[[1]]; dat1[1:5,1:5];min(dat1);max(dat1)
  dat2 <- list_ex[[2]]; dat2[1:5,1:5];min(dat2);max(dat2)
  dat3 <- list_ex[[3]]; dat3[1:5,1:5];min(dat3);max(dat3)
  dat4 <- list_ex[[4]]; dat4[1:5,1:5];min(dat4);max(dat4)
  dat5 <- list_ex[[5]]; dat5[1:5,1:5];min(dat5);max(dat5)

  
  
  dat1 <- log(list_ex[[1]]+1); dat1[1:5,1:5];min(dat1);max(dat1)
  dat2 <- log(list_ex[[2]]+1); dat2[1:5,1:5];min(dat2);max(dat2)
  # dat3 <- log(list_ex[[3]]+1); dat3[1:5,1:5];min(dat3);max(dat3)
  # dat4 <- log(list_ex[[4]]+1); dat4[1:5,1:5];min(dat4);max(dat4)
  dat5 <- log(list_ex[[5]]+1); dat5[1:5,1:5];min(dat5);max(dat5)

  
  # 使用 normalizeBetweenArrays 去除批次效应
  intersects <- function (...) {
    Reduce(intersect, list(...))
  }
  #intersects(x, y, z,... )
  common_rows <- intersects(rownames(dat1), 
                            rownames(dat2),
                            rownames(dat3),
                            rownames(dat4), 
                            rownames(dat5)
  )
  
  
  # 使用 cbind 合并数据框

  exp_response <- cbind( dat1[common_rows, ],dat2[common_rows, ],dat3[common_rows, ],dat4[common_rows, ],dat5[common_rows,])
  Group_response <- c(list_group[[1]],list_group[[2]],list_group[[3]],list_group[[4]],list_group[[5]])
  
  table(Group_response)
  
  # Non.response     Response 
  #  112          137 
  getwd()
  # save(common_rows,exp_response,Group_response,file = "03-model/output/03-1-combat-external_response.Rdata")
  
  
  ## 查看批次效应
  ## 各选10各样本，箱线图看批次效应
  exp <- exp_response
  norm_data <- as.data.frame(exp) 
  min(norm_data)
  max(norm_data)
  library(dplyr )
  box_draw <- norm_data %>% select(
    colnames(dat1)[1:5],
    colnames(dat2)[1:5], 
    colnames(dat3)[1:5],
    colnames(dat4)[1:5],
    colnames(dat5)[1:5]
    
  )
  pdf("03-model/output/03-final-combat.boxplot.before-external_response.pdf", width = 12, height = 4)  # 单位 in (英寸)
  boxplot(box_draw, col = "lightblue",las = 2)
  dev.off()
  
  ## 去除批次效应
  
  library(sva)
  
  batch <- c(rep(list_geo[[1]], ncol(dat1)), 
             rep(list_geo[[2]], ncol(dat2)),
             rep(list_geo[[3]], ncol(dat3)),
             rep(list_geo[[4]], ncol(dat4)), 
             rep(list_geo[[5]], ncol(dat5))
  ) #批次信息
  combat_data <- ComBat(norm_data, batch = batch)
  #combat_data2 <- ComBat_seq(counts = as.matrix(norm_data), batch = batch,group = Group)
  
  ####
  
  ## 看一下去除之后的
  combat_data_draw <- combat_data %>% data.frame() %>% 
    select(      colnames(dat1)[1:5],
                 colnames(dat2)[1:5], 
                 colnames(dat3)[1:5],
                 colnames(dat4)[1:5],
                 colnames(dat5)[1:5]
    )
  pdf("03-model/output/03-final-combat.boxplot.after-response.pdf", width = 12, height = 4)  # 单位 in (英寸)
  boxplot(combat_data_draw, col = "lightblue",las = 2)
  dev.off()
  
  library(FactoMineR)##没有请先安装
  library(factoextra)
  pre.pca <- PCA(t(norm_data),graph = FALSE)
  pdf("03-model/output/03-final-combat.pca.before-response.pdf", width = 5, height = 4)  # 单位 in (英寸)
  fviz_pca_ind(pre.pca,
               geom= "point",
               col.ind = batch,
               addEllipses = TRUE,
               legend.title="Group"  )
  dev.off()
  
  after.pca <- PCA(t(combat_data),graph = FALSE)
  pdf("03-model/output/03-final-combat.pca.after-response.pdf", width = 5, height = 4)  # 单位 in (英寸)
  fviz_pca_ind(after.pca,
               geom= "point", 
               col.ind = batch,
               addEllipses = TRUE,
               legend.title="Group"  )
  dev.off()
  
  ## ##### 去除批次效应后的负值
  library(preprocessCore)
  combat_ex <- normalize.quantiles(combat_data)
  combat_ex[1:4,1:4]
  
  neg_count <- sum(combat_ex < 0, na.rm = TRUE)
  total_count <- length(combat_ex)
  cat("负值比例:", neg_count / total_count * 100, "%\n")
  # 查看负值的分布
  # hist(combat_ex[combat_ex < 0], main = "负值分布", xlab = "负值")
  hist(combat_ex, main = "值分布", xlab = "值")
  combat_ex[combat_ex<0]
  # 假设表达数据为矩阵 combat_ex（行是基因，列是样本）
  combat_ex[combat_ex < 0] <- 0
  rownames(combat_ex) <- rownames(combat_data) 
  colnames(combat_ex) <- colnames(combat_data)
  combat_ex[1:4,1:4]
  
  combat_ex_response <- na.omit(combat_ex)
  combat_group_response <- Group_response
  
  
  save(combat_ex_response,combat_group_response,exp_response,
       file = "03-model/output/03-final-combat-output_response.Rdata")
  
  write.csv2(as.data.frame(combat_ex_response) ,
             file = '03-model/output/03-final-combat_response.csv' )
  
  meta_response <- data.frame(
    sample_id = colnames(combat_ex_response),
    gse = batch,
    diagnosis = as.character(combat_group_response)
  )
  
  head(meta_response)
  write.csv(meta_response,
            file = "03-model/output/03-response_meta.csv",
            row.names = FALSE)
  
  save(meta_synovial, file = "03-model/output/03-response_meta.Rdata")
  
  
}



