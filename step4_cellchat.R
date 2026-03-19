# Program : RA  - scRNA - RAvsHC
# step4 : cell chat

# 0. 加载包 + 设置目录 + 导入上一步数据---------------------------------------------------------
library(patchwork)
library(ggplot2)
library(Seurat)
library(CellChat)
library(patchwork)
library(dplyr)
library(ComplexHeatmap)
library(circlize)
library(reshape2)
library(Seurat)
library(tidyverse)
library(patchwork)
library(nichenetr)
library(Seurat)
library(tidyverse)
library(circlize)
library(igraph)
library(magrittr)

# 创建图片保存目录

if (!dir.exists("path to/03_results/04_cell_communication/RAvsHC")) {
  dir.create("path to/03_results/04_cell_communication/RAvsHC")
}
output_dir <- 'path to/03_results/04_cell_communication/RAvsHC/'

cat("=== RA vs HC细胞通讯分析（四种主要细胞类型） ===\n")
combined_seurat <- readRDS(file = "path to/03_results/02_cell_annotation/step2_combined_seurat.rds")

# 1. 分别创建RA和HC的CellChat对象 -------------------------------------------
cat("\n=== 分别创建RA和HC组的CellChat对象 ===\n")
# 检查细胞类型分布
celltype_counts <- table(combined_seurat$celltype_manual)
print("细胞类型分布:")
print(celltype_counts)
table(combined_seurat$celltype_manual, combined_seurat$group)
# HC    RA
# Endothelial   31617  8178
# Fibroblasts    9610 20157
# Macrophages    2203  4948
# Pericytes      6726  2007
# Proliferating   503   980
# T_cells        2507 10661


# 移除细胞数量过少的细胞类型（少于10个细胞）
keep_celltypes <- names(celltype_counts)[celltype_counts >= 10]
seurat_filtered <- subset(combined_seurat, 
                          subset = celltype_manual %in% keep_celltypes)

cat("过滤后保留的细胞类型:", unique(seurat_filtered$celltype_manual), "\n")


# 2. 使用Seurat的可变基因 -------------------------------------------------
if (length(VariableFeatures(seurat_filtered)) == 0) {
  cat("Seurat对象未找到可变基因，正在计算...\n")
  seurat_filtered <- FindVariableFeatures(seurat_filtered, 
                                          selection.method = "vst", 
                                          nfeatures = 2000)
}

variable_genes <- VariableFeatures(seurat_filtered)
cat("Seurat找到的可变基因数量:", length(variable_genes), "\n")


# 3. 分别创建RA和HC组的Seurat对象-------------------------------------
seurat_ra <- subset(seurat_filtered, 
                    subset = group == "RA" )

seurat_hc <- subset(seurat_filtered, 
                    subset = group == "HC" )

cat("RA组细胞数量:", ncol(seurat_ra), "\n")
cat("HC组细胞数量:", ncol(seurat_hc), "\n")

cat("RA组细胞类型分布:\n")
print(table(seurat_ra$celltype_manual))

cat("HC组细胞类型分布:\n")
print(table(seurat_hc$celltype_manual))

# 4.1. 创建CellChat对象 seurat_ra--------------------------------------------------
cellchat <- createCellChat(object = seurat_ra, #  seurat_hc seurat_ra
                           group.by = "celltype_manual",
                           do.sparse = TRUE)

# 设置细胞标识
cellchat <- setIdent(cellchat, ident.use = "celltype_manual")

# 设置数据库 
CellChatDB <- CellChatDB.human
cellchat@DB <- CellChatDB

# 数据预处理 - 正确设置可变基因 
cellchat <- subsetData(cellchat)

# 正确设置可变基因 - 使用列表格式
cellchat@var.features <- list()
cellchat@var.features$features <- variable_genes
cat("设置的可变基因数量:", length(cellchat@var.features$features), "\n")

# 识别过表达相互作用 
cat("正在识别过表达相互作用...\n")
cellchat <- identifyOverExpressedInteractions(cellchat)
cat("成功识别过表达相互作用\n")

# 计算通讯概率 
cat("正在计算通讯概率，这一步时间略长... \n")  
cellchat <- computeCommunProb(cellchat, 
                              population.size = TRUE,
                              type = "truncatedMean", 
                              trim = 0.1)

# 过滤
cellchat <- filterCommunication(cellchat, min.cells = 10)

# 通路水平分析, save 
cat("正在计算通路水平通讯...\n")
cellchat <- computeCommunProbPathway(cellchat)

# 整合网络
cellchat_ra <- aggregateNet(cellchat)
saveRDS(cellchat_ra,file =  paste(output_dir,"step4_cellchat_ra.rds"  ) )

# 4.2. 创建CellChat对象 seurat_hc--------------------------------------------------
cellchat <- createCellChat(object = seurat_hc, #  seurat_hc seurat_ra
                           group.by = "celltype_manual",
                           do.sparse = TRUE)

# 设置细胞标识
cellchat <- setIdent(cellchat, ident.use = "celltype_manual")

# 设置数据库 
CellChatDB <- CellChatDB.human
cellchat@DB <- CellChatDB

# 数据预处理 - 正确设置可变基因 
cellchat <- subsetData(cellchat)

# 正确设置可变基因 - 使用列表格式
cellchat@var.features <- list()
cellchat@var.features$features <- variable_genes
cat("设置的可变基因数量:", length(cellchat@var.features$features), "\n")

# 识别过表达相互作用 
cat("正在识别过表达相互作用...\n")
cellchat <- identifyOverExpressedInteractions(cellchat)
cat("成功识别过表达相互作用\n")

# 计算通讯概率 
cat("正在计算通讯概率，这一步时间略长... \n")  
cellchat <- computeCommunProb(cellchat, 
                              population.size = TRUE,
                              type = "truncatedMean", 
                              trim = 0.1)

# 过滤
cellchat <- filterCommunication(cellchat, min.cells = 10)

# 通路水平分析, save 
cat("正在计算通路水平通讯...\n")
cellchat <- computeCommunProbPathway(cellchat)

cellchat_hc <- aggregateNet(cellchat)
saveRDS(cellchat_hc,file =  paste(output_dir,"step4_cellchat_hc.rds"  ) )



# hc  vs  ra ---------------------------------------------
cellchat_hc <- readRDS("03_results/04_cell_communication/RAvsHC/step4_cellchat_hc.rds" )
cellchat_ra <- readRDS("03_results/04_cell_communication/RAvsHC/step4_cellchat_ra.rds" )

# 9. 整体可视化 -------------------------------------------------------------

groupSize_hc <- as.numeric(table(cellchat_hc@idents))
groupSize_ra <- as.numeric(table(cellchat_ra@idents))

# 9.1 整体通讯网络图 🌟 8.95 x 5.78 --------------------------------------------------
graphics.off()

par(mfrow = c(1,2))
netVisual_circle(cellchat_hc@net$count, 
                 vertex.weight = groupSize_hc,
                 weight.scale = TRUE, 
                 label.edge = T, 
                 title.name = "Number of Interactions")
netVisual_circle(cellchat_hc@net$weight, 
                 vertex.weight = groupSize_hc,
                 weight.scale = TRUE, 
                 label.edge = FALSE, 
                 title.name = "Interaction Strength")
# 手动导出图
# filename = "03_results/05_cell_communication_RAvsHC/step4_9_1_netVisual_circle_hc.pdf"

par(mfrow = c(1,2))
netVisual_circle(cellchat_ra@net$count, 
                 vertex.weight = groupSize_ra,
                 weight.scale = TRUE, 
                 label.edge = T, 
                 title.name = "Number of Interactions")
netVisual_circle(cellchat_ra@net$weight, 
                 vertex.weight = groupSize_ra,
                 weight.scale = TRUE, 
                 label.edge = FALSE, 
                 title.name = "Interaction Strength")
# 手动导出图
# filename = "03_results/05_cell_communication_RAvsHC/step4_9_1_netVisual_circle_ra.pdf"

# 9.2 通讯网络图 - each cell type --------------------------------------------------
mat <- cellchat_hc@net$weight
par(mfrow = c(2,3), xpd=TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, 
                   edge.weight.max = max(mat), title.name = rownames(mat)[i])
}
# filename = "03_results/05_cell_communication_RAvsHC/step4_9_2_netVisual_circle_each_celltype_hc.pdf"
mat <- cellchat_ra@net$weight
par(mfrow = c(2,3), xpd=TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, 
                   edge.weight.max = max(mat), title.name = rownames(mat)[i])
}
# filename = "03_results/05_cell_communication_RAvsHC/step4_9_2_netVisual_circle_each_celltype_ra.pdf"

# 9.3 提取sig_all详细的通讯数据 --------------------------------------------------
# # 定义基因
# anti_tnf_genes <- c(
#   "CXCL13", "LCP1", "CD52", "CD2", "EVI2B", "MMP1", "PLA2G2D", "LAP3", 
#   "PTPRC", "STAT1", "SNX10", "ARHGDIB", "SLAMF8", "PLEK", "KIAA1551", 
#   "RAC2", "GBP1", "CXCR4", "SPP1", "S100A8", "CSF2RB", "MMP3", "SRGN", 
#   "SERPINA1", "CCL13", "S100A9", "OAS2", "CHI3L2", "LYZ", "TREM1", 
#   "GBP2", "WARS", "HIST1H2BD", "CCL21", "CCL2"
# )

sig_k15 <- c("AQP9" , "TAF15", "USP9X" ,"CD46" , "EPRS" , "CNOT1" ,"RAP2C", "TFAP4" ,"MZF1" ,  "PTPRH" ,
             "TRAM1" ,"STK38", "CXCL5", "PGAM1", "NBN"  
)

sig_all <- c(
  "AQP9"  ,   "TAF15"  ,  "USP9X"  ,  "CD46"  ,   "EPRS"  ,   "CNOT1"   , "RAP2C"  ,  "TFAP4"  ,  "MZF1"  ,   "PTPRH"  , 
  "TRAM1"  ,  "STK38"  ,  "CXCL5"  ,  "PGAM1" ,   "NBN"   ,   "CD47"   ,  "TMF1"   ,  "MYOF"  ,   "POU2AF1" , "ADAMDEC1" ,
  "BICD1"  ,  "TBC1D1" ,  "CAMTA1"  , "PDE6C"  ,  "POLB"   ,  "MARK2"  ,  "WDR1"   ,  "SDC1"   ,  "S100A9"  , "STK17A" , 
  "JTB"    ,  "CPD"   ,   "PARP4"   , "HBB"    ,  "USP19"  ,  "PTPRE"  ,  "RRP9"   ,  "TSR2"   ,  "SLC1A5" ,  "LCP1"    , 
  "CYTIP"  ,  "SRRM1"  ,  "ABCC4"  ,  "EPO"   ,   "SLC39A8" , "VAMP2" ,   "CRTC1"  ,  "PSEN1"  ,  "SEMA3C" ,  "FUT4"   ,  
  "TRIP12" ,  "CLTC"   ,  "FOXO4"  ,  "PTTG1IP" , "PHLPP1" ,  "STIM1"  ,  "SPRED2"  , "VOPP1"  ,  "TXNDC9" ,  "HOXC4"  , 
  "TNFRSF17" ,"GSK3A"  ,  "BCL7A"   , "MGST3"  ,  "ZNF76"  ,  "PSMD3"  ,  "TOPBP1"  , "FKBP5"   , "ALAS2"  ,  "CASP9"   , 
  "RRS1"   ,  "TNFSF10" , "ALCAM"  ,  "ICAM3"  ,  "PSMB9"  ,  "MOXD1"   , "SERPINE2" ,"SNN"    ,  "HPN"    ,  "ZNF79"  ,  
  "SIGMAR1" , "ACVR1B"  , "PF4V1" ,   "FBXW4P1" , "ZFHX2"  ,  "PLCG2" ,   "GNAI3"  ,  "COQ7"  ,   "WDR46"  ,  "PIK3R2"  , 
  "SMAD2"  
)


### hc
cat("自定义基因总数:", length(sig_all), "\n")
df.net <- subsetCommunication(cellchat_hc)
RADIAG_net.hc <- df.net %>%
  filter(ligand %in% sig_all | receptor %in% sig_all)

cat("详细的相关通讯相互作用:\n")
print(RADIAG_net.hc)

# 保存结果
write.csv(RADIAG_net.hc, paste(output_dir, 'step4_9_3_RADIAG_cell_communication_results_hc.csv'), 
          row.names = FALSE)

### ra
cat("RADIAG基因总数:", length(sig_all), "\n")
df.net <- subsetCommunication(cellchat_ra)
RADIAG_net.ra <- df.net %>%
  filter(ligand %in% sig_all | receptor %in% sig_all)

cat("详细的RADIAG相关通讯相互作用:\n")
print(RADIAG_net.ra)

# 保存结果
write.csv(RADIAG_net.ra, paste(output_dir, 'step4_9_3_RADIAG_cell_communication_results_ra.csv'), 
          row.names = FALSE)


# 10. 分析RADIAG基因参与情况 ---------------------------------------------
# hc 所有配体-受体对
lr_pairs <- cellchat_hc@LR$LRsig
cat("总配体-受体对数量:", nrow(lr_pairs), "\n")

# 查找包含RADIAG基因的相互作用
RADIAG_interactions <- lr_pairs %>%
  filter(ligand %in% sig_all | receptor %in% sig_all)

cat("找到", nrow(RADIAG_interactions), "个包RADIAG基因的配体-受体对\n")

if (nrow(RADIAG_interactions) > 0) {
  print(RADIAG_interactions[, c("ligand", "receptor", "pathway_name")])}


# ra 所有配体-受体对
lr_pairs <- cellchat_ra@LR$LRsig
cat("总配体-受体对数量:", nrow(lr_pairs), "\n")

# 查找包含RADIAG基因的相互作用
RADIAG_interactions <- lr_pairs %>%
  filter(ligand %in% sig_all | receptor %in% sig_all)

cat("找到", nrow(RADIAG_interactions), "个包RADIAG基因的配体-受体对\n")

if (nrow(RADIAG_interactions) > 0) {
  print(RADIAG_interactions[, c("ligand", "receptor", "pathway_name")])}

#                    ligand receptor pathway_name
# CXCL5_ACKR1          CXCL5    ACKR1         CXCL
# TNFSF13B_TNFRSF17 TNFSF13B TNFRSF17         BAFF



# 11. RADIAG_pathways相关信号通路 -------------------------------------------------

# 总体上，通路
common_path  <- intersect(cellchat_hc@netP$pathways,cellchat_ra@netP$pathways )
# 获取特异性通路（只在RA中存在而HC中不存在，反之亦然）
unique_path_ra <- setdiff(cellchat_ra@netP$pathways, cellchat_hc@netP$pathways)
unique_path_hc <- setdiff(cellchat_hc@netP$pathways, cellchat_ra@netP$pathways)

cat("共同出现的通路：", common_path, "\n")
cat("只在RA中出现的通路：", unique_path_ra, "\n")
cat("只在HC中出现的通路：", unique_path_hc, "\n")
# > common_path
# [1] "COLLAGEN" "CXCL"     "CCL"      "FN1"      "VEGF"     "MHC-II"   "ICAM"     "ITGB2"    "THBS"     "THY1"     "SELPLG"  
# [12] "GALECTIN" "CD45"     "CSF"      "ANGPTL"   "EDN"      "PTN"     
# > unique_path_ra
# [1] "COMPLEMENT" "NOTCH"      "CSF3"       "ncWNT"     
# > unique_path_hc
# [1] "CLEC"     "CHEMERIN" "IL1"  

RADIAG_pathways <- unique(RADIAG_interactions$pathway_name)
cat("RADIAG基因相关的信号通路:", RADIAG_pathways, "\n")
# RADIAG基因相关的信号通路: CXCL BAFF 
## 结果pathway netP结果 ，富集到的通路是 CXCL
#                    ligand receptor pathway_name
# CXCL5_ACKR1          CXCL5    ACKR1         CXCL


# RADIAG 基因名称匹配
hc_ligands <- unique(cellchat_hc@LR$LRsig$ligand)
hc_receptors <- unique(cellchat_hc@LR$LRsig$receptor)
hc_db_genes <- unique(c(hc_ligands, hc_receptors))

ra_ligands <- unique(cellchat_ra@LR$LRsig$ligand)
ra_receptors <- unique(cellchat_ra@LR$LRsig$receptor)
ra_db_genes <- unique(c(ra_ligands, ra_receptors))

matched_hc <- sig_all[sig_all %in% c(hc_db_genes)]
matched_ra <- sig_all[sig_all %in% c(ra_db_genes)]
matched_genes <- sig_all[sig_all %in% c(hc_db_genes, ra_db_genes)]
cat("在CellChat数据库中匹配的基因:", matched_genes, "\n") # CXCL5 TNFRSF17 
cat("未匹配的基因:", sig_all[!sig_all %in% all_db_genes], "\n")



# 11.  绘图   --------------------------------------
# 11.1 网络图 --------------------------------------
# 在循环开始前清理图形设备
graphics.off()
par(mfrow = c(1,2), xpd=TRUE)
# 在绘图前重置图形参数
par(mar = c(2, 1, 2, 2))  # 设置较小的边距
#  [1]  "CXCL"    
# 分别在网络图上方标注 "HC" 和 "RA"
par(mfrow = c(1,2)) # 两图并列
netVisual_aggregate(cellchat_hc, signaling = "CXCL" )
mtext("HC", side = 3, line = 0, cex = 1.2, font = 1)

netVisual_aggregate(cellchat_ra, signaling = "CXCL")
mtext("RA", side = 3, line = 0, cex = 1.2, font = 1)

# 手动导出图
# filename = "03_results/05_cell_communication_RAvsHC/step4_11_1_RADIAG_pathways_netVisual_aggregate_CXCL.pdf"



# 11.2 和弦图 --------------------------------------
# 在循环开始前清理图形设备
graphics.off()
par(mfrow = c(1,2), xpd=TRUE)
# 在绘图前重置图形参数
par(mar = c(1, 1, 1, 1))  # 设置较小的边距

netVisual_chord_cell(cellchat_hc, signaling = "CXCL",  
                     title.name = paste0("CXCL", " signaling network"))
mtext("HC", side = 3, line = 0, cex = 1.2, font = 1)

netVisual_chord_cell(cellchat_ra, signaling = "CXCL",  
                     title.name = paste0("CXCL", " signaling network"))
mtext("RA", side = 3, line = 0, cex = 1.2, font = 1)
# filename = "03_results/05_cell_communication_RAvsHC/step4_11_2_RADIAG_pathways_netVisual_chord_cell_CXCL.pdf"



# 11.3 热图 ---------------------------------------
par(mfrow = c(1,2), xpd=TRUE)
par(mar = c(1, 1, 1, 1))  # 设置较小的边距
netVisual_heatmap(cellchat_hc, signaling = "CXCL", color.heatmap = "Blues", title.name = 'CXCL pathway in HC')
# filename = "03_results/05_cell_communication_RAvsHC/step4_11_3_RADIAG_pathways_netVisual_heatmap_hc_CXCL.pdf"
netVisual_heatmap(cellchat_ra, signaling = "CXCL", color.heatmap = "Blues" ,title.name = 'CXCL pathway in RA')
# filename = "03_results/05_cell_communication_RAvsHC/step4_11_3_RADIAG_pathways_netVisual_heatmap_ra_CXCL.pdf"



# 11.4 ligand_receptor---------------------------------------

# 计算每个配体受体对整体信号通路的贡献，并可视化由单个配体受体对调节的细胞通信
# netAnalysis_contribution(cellchat, signaling = pathways.show)
par(mfrow = c(2,7), xpd=TRUE)
par(mar = c(1, 1, 2, 1))  # 设置较小的边距
pairLR <- extractEnrichedLR(cellchat_ra, signaling = "CXCL", geneLR.return = FALSE)
pairLR
LR.show <- pairLR[7,] # CXCL12_CXCR4
netVisual_individual(cellchat_ra, signaling = "CXCL",  pairLR.use = LR.show)
# filename = "03_results/05_cell_communication_RAvsHC/step4_11_4_RADIAG_pathways_CXCL_ligand_receptor_ra4.pdf"

pairLR <- extractEnrichedLR(cellchat_hc, signaling = "CXCL", geneLR.return = FALSE)
pairLR
LR.show <- pairLR[6,] # CCL2_ACKR1
netVisual_individual(cellchat_hc, signaling = "CXCL",  pairLR.use = LR.show)
# filename = "03_results/05_cell_communication_RAvsHC/step4_11_4_RADIAG_pathways_CXCL_ligand_receptor_hc1.pdf"


# 11.5 所有显著的信号通路---------------------------------------
# pathways.show.all <- cellchat_hc@netP$pathways
# # 检查细胞排序，选择合适的受配体
# levels(cellchat_hc@idents)
# vertex.receiver = seq(1,4)
# for (i in 1:length(pathways.show.all)) {
#   # Visualize communication network associated with both signaling pathway and individual L-R pairs
#   netVisual(cellchat_hc, signaling = pathways.show.all[i], 
#             vertex.receiver = vertex.receiver, layout = "hierarchy")
#   # Compute and visualize the contribution of each ligand-receptor pair to the overall signaling pathway
#   gg <- netAnalysis_contribution(cellchat_hc, signaling = pathways.show.all[i])
#   ggsave(filename=paste0( output_dir,'step4_11_5_',pathways.show.all[i], 
#                           "_L-R_contribution_hc.pdf"), plot=gg, 
#          width = 5, height = 2, units = 'in', dpi = 300)
# }

# 11.6 显示从某些细胞组到其他细胞组的所有显著的相互作用（L-R 对）---------------------------------------
netVisual_bubble(cellchat_ra, #sources.use = 4, targets.use = c(5:11), 
                 remove.isolate = FALSE)
# filename = "03_results/05_cell_communication_RAvsHC/step4_11_6_netVisual_bubble_ra.pdf"

netVisual_bubble(cellchat_ra, # sources.use = 4, targets.use = c(5:11), 
                 signaling = c("CXCL"), remove.isolate = FALSE)
# filename = "03_results/05_cell_communication_RAvsHC/step4_11_6_netVisual_bubble_CXCL_ra.pdf"

netVisual_bubble(cellchat_hc, #sources.use = 4, targets.use = c(5:11), 
                 remove.isolate = FALSE)
# filename = "03_results/05_cell_communication_RAvsHC/step4_11_6_netVisual_bubble_hc.pdf"

netVisual_bubble(cellchat_hc, 
                 signaling = c("CXCL"), remove.isolate = FALSE)
# filename = "03_results/05_cell_communication_RAvsHC/step4_11_6_netVisual_bubble_CXCL_hc.pdf"



# 11.7 显示从某些细胞组到其他细胞组的所有显著的相互作用（L-R 对）---------------------------------------
# netVisual_chord_gene(cellchat, #sources.use = 4, targets.use = c(5:11),
#                      signaling = c("CXCL"),
#                      lab.cex = 0.4,    # 减小内部间隙
#                      big.gap = 10 ,legend.pos.y = 30, small.gap = 1 )
# # filename = "03_results/05_cell_communication_RAvsHC/step4_11_7_netVisual_chord_gene_LR_pairs_ra.pdf"
# 
# netVisual_chord_gene(cellchat_ra, #sources.use = 4, targets.use = c(5:11),
#                      signaling = c("CCL","CXCL", 'GALECTIN', 'CD45'),
#                      lab.cex = 0.2,       # 减小内部间隙
#                      big.gap = 10 ,legend.pos.y = 10,
#                      small.gap = 1 )
# # filename = "03_results/05_cell_communication_RAvsHC/step4_11_7_netVisual_chord_gene_LR_pairs_RADIAG_pathways_ra.pdf"
# 
# netVisual_chord_gene(cellchat_hc, #sources.use = 4, targets.use = c(5:11),
#                      signaling = c("CCL","CXCL", 'GALECTIN', 'CD45'),
#                      lab.cex = 0.6,       # 减小内部间隙
#                      big.gap = 10 ,legend.pos.y = 10,
#                      small.gap = 1 )
# # filename = "03_results/05_cell_communication_RAvsHC/step4_11_7_netVisual_chord_gene_LR_pairs_RADIAG_pathways_hc.pdf"
# 


# 11.9 计算和可视化网络中心分数 ---------------------------------------

# # “netP”:推断出的信号通路的细胞间通信网络
# #使用热图可视化计算的中心性得分，以便及早识别细胞群的主要信号作用
graphics.off()
cellchat <- netAnalysis_computeCentrality(cellchat_ra, slot.name = "netP")  # cellchat_hc  cellchat_ra
netAnalysis_signalingRole_network(cellchat, signaling = "CXCL",
                                  width = 5, height = 2.5, font.size = 10)
# filename = "03_results/05_cell_communication_RAvsHC/step4_11_9_signalingRole_network_CCL_hc.pdf"
# filename = "03_results/05_cell_communication_RAvsHC/step4_11_9_signalingRole_network_CCL_ra.pdf"
cellchat <- netAnalysis_computeCentrality(cellchat_hc, slot.name = "netP")  # cellchat_hc  cellchat_ra
netAnalysis_signalingRole_network(cellchat, signaling = "CXCL",
                                  width = 5, height = 2.5, font.size = 10)
# netAnalysis_signalingRole_network(cellchat, signaling = "CXCL", 
#                                   width = 5, height = 2.5, font.size = 10)
# # filename = "03_results/05_cell_communication_RAvsHC/step4_11_9_signalingRole_network_CXCL_hc.pdf"
# # filename = "03_results/05_cell_communication_RAvsHC/step4_11_9_signalingRole_network_CXCL_ra.pdf"









# 11.10 聚合细胞-细胞通信网络中所有信号通路的信号作用分析-------------------------------------------------------
#  在 2D 空间中可视化占主导地位的发送器（源）和接收器（目标）
# 使用散点图在 2D 空间中可视化占主导地位的发射器（源）和接收器（目标）。

# x轴和y轴分别为与每个单元组相关的总传出或传入通信概率。点的大小与每个单元组关联的推断链接(包括传出链接和传入链接)的数量成正比。
# 点的颜色表示不同的细胞群。如果定义了“组”，点形状表示单元格组的不同类别。
# cellchat <- netAnalysis_computeCentrality(cellchat_hc, slot.name = "netP")  # cellchat_hc  cellchat_ra
# # 1,3 hc 2,4 ra
# gg1 <- netAnalysis_signalingRole_scatter(cellchat)
# gg2 <- netAnalysis_signalingRole_scatter(cellchat)
# gg1 + gg2
# # filename = "03_results/05_cell_communication_RAvsHC/step4_11_10_signalingRole_scatter_hc.pdf"
# # 感兴趣的细胞-细胞通信网络的信号作用分析
# gg3 <- netAnalysis_signalingRole_scatter(cellchat, signaling = c("CXCL"))
# gg4 <- netAnalysis_signalingRole_scatter(cellchat, signaling = c("CXCL"))
# gg3 + gg4
# # filename = "03_results/05_cell_communication_RAvsHC/step4_11_10_signalingRole_scatter_hc_RADIAG.pdf"
# 
# 
# cellchat <- netAnalysis_computeCentrality(cellchat_ra, slot.name = "netP")  # cellchat_hc  cellchat_ra
# # 1,3 hc 2,4 ra
# gg1 <- netAnalysis_signalingRole_scatter(cellchat)
# gg2 <- netAnalysis_signalingRole_scatter(cellchat)
# gg1 + gg2
# # filename = "03_results/05_cell_communication_RAvsHC/step4_11_10_signalingRole_scatter_ra.pdf"
# 
# gg3 <- netAnalysis_signalingRole_scatter(cellchat, signaling = c("CXCL", "CCL", 'GALECTIN', 'CD45'))
# gg4 <- netAnalysis_signalingRole_scatter(cellchat, signaling = c("CXCL", "CCL", 'GALECTIN', 'CD45'))
# gg3 + gg4
# # filename = "03_results/05_cell_communication_RAvsHC/step4_11_10_signalingRole_scatter_ra_RADIAG.pdf"

#识别所有信号对某些细胞组的传出或传入的贡献
# ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing", 
#                                          width = 5, height = 7, font.size = 8)
# ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming", 
#                                          width = 5, height = 7, font.size = 8)
# ht1 + ht2
# filename = "03_results/05_cell_communication_RAvsHC/step4_11_10_signalingRole_heatmap_hc.pdf"
# filename = "03_results/05_cell_communication_RAvsHC/step4_11_10_signalingRole_heatmap_ra.pdf""

# # #识别所有信号对某些细胞组的传出或传入的贡献
# cellchat <- netAnalysis_computeCentrality(cellchat_hc, slot.name = "netP")  # cellchat_hc  cellchat_ra
# ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing", 
#                                          signaling = c("CXCL"),
#                                          width = 4, height = 2, font.size = 8)
# ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming", 
#                                          signaling = c("CXCL"),
#                                          width = 4, height = 2, font.size = 8)
# ht1 + ht2
# # filename = "03_results/05_cell_communication_RAvsHC/step4_11_10_signalingRole_heatmap_RADIAG_pathways_hc.pdf"
# cellchat <- netAnalysis_computeCentrality(cellchat_ra, slot.name = "netP")  # cellchat_hc  cellchat_ra
# ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing", 
#                                          signaling = c("CXCL", "CCL",'GALECTIN', 'CD45'),
#                                          width = 4, height = 2, font.size = 8)
# ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming", 
#                                          signaling = c("CXCL", "CCL",'GALECTIN', 'CD45'),
#                                          width = 4, height = 2, font.size = 8)
# ht1 + ht2
# # filename = "03_results/05_cell_communication_RAvsHC/step4_11_10_signalingRole_heatmap_RADIAG_pathways_ra.pdf"
# 
# 



# 5  NicheNet - LR pairs 分析====================
## 5.1 下载数据 ----------------
options(timeout = 600)
organism = "human"

# if(organism == "human"){
#   # lr_network = readRDS(url("https://zenodo.org/record/7074291/files/lr_network_human_21122021.rds"))
#   # ligand_target_matrix = readRDS(url("https://zenodo.org/record/7074291/files/ligand_target_matrix_nsga2r_final.rds"))
#   lr_network = readRDS("~/Documents/WORK/AFS/github_code/resource/lr_network_human_21122021.rds")
#   ligand_target_matrix = readRDS("~/Documents/WORK/AFS/github_code/resource/ligand_target_matrix_nsga2r_final.rds")
# } else if(organism == "mouse"){
#   # lr_network = readRDS(url("https://zenodo.org/record/7074291/files/lr_network_mouse_21122021.rds"))
#   # ligand_target_matrix = readRDS(url("https://zenodo.org/record/7074291/files/ligand_target_matrix_nsga2r_final_mouse.rds"))
#   lr_network = readRDS("~/Documents/WORK/AFS/github/resource/lr_network_mouse_21122021.rds")
#   ligand_target_matrix = readRDS("~/Documents/WORK/AFS/github/resource/ligand_target_matrix_nsga2r_final_mouse.rds")
# }
# 
# dim(ligand_target_matrix)#  33354  1226
# dim(lr_network)#  4986    4
# table(lr_network$database)
# save(lr_network,ligand_target_matrix,file = '03_results/05_cell_communication_RAvsHC/Nichenetv2_human.Rdata')
load('03_results/05_cell_communication_RAvsHC/Nichenetv2_human.Rdata')

lr_network %<>% distinct(from, to)

ligand_target_matrix[1:5,1:5] # 行是靶向的基因，列是配体

## 5.2 首先检查 RADIAG.gene 是否在数据库中 ----------------------

cat("=== 检查 gene 在NicheNet数据库中的情况 ===\n")

# 检查配体-受体网络
# 筛选作为配体的基因
RADIAG_ligands <- lr_network %>% 
  filter(from %in% sig_all) %>% 
  distinct(from) %>% 
  pull(from)

# 筛选作为受体的基因
RADIAG_receptors <- lr_network %>% 
  filter(to %in% sig_all) %>% 
  distinct(to) %>% 
  pull(to)

# 查看结果
print(paste("作为配体的基因数：", length(RADIAG_ligands)))
print(RADIAG_ligands)
#  "作为配体的基因数： 13"
# "CCL13"     "CCL2"    "CCL21"      "CD2"     "CD52"   "CXCL13"      "LYZ"     "MMP1"    "PTPRC"   "S100A8"   "S100A9" "SERPINA1"     "SPP1" 
print(paste("作为受体的基因数：", length(RADIAG_receptors)))
print(RADIAG_receptors)
# "作为受体的基因数： 6"
# "ALCAM"     "SDC1"   "ACVR1B"     "CD46"    "ICAM3"     "CD47"     "AQP9"   "SLC1A5" "TNFRSF17"    "PSEN1" 


## 5.3 RA ----------------------------
#### 5.3.1 提取表达矩阵和元数据 --------
seu <- combined_seurat # seu_ada_at seu_ada_bt seu_tofa_at seu_tofa_bt
sample <- "RA"
expression <- GetAssayData(seu, assay = "RNA", layer = "data")  # 使用标准化数据
meta <- seu@meta.data

# 确保有细胞类型信息
if (!"celltype_manual" %in% colnames(meta)) {
  stop("请确保meta.data中有'celltype'列")
}

# 获取所有细胞类型
all_celltypes <- unique(meta$celltype_manual)
cat("\n所有细胞类型:", paste(all_celltypes, collapse = ", "), "\n")

#### 5.3.2 定义发送和接收细胞 ====================
# 选项1: 分析所有细胞类型间的通讯
sender_celltypes <- all_celltypes
receiver_celltypes <- all_celltypes

# 选项2: 或指定特定的发送/接收细胞类型
# sender_celltypes <- c("MG")  # 发送者
# receiver_celltypes <- c( "MG","CD4")       # 接收者

cat("\n发送细胞类型:", paste(sender_celltypes, collapse = ", "), "\n")
cat("接收细胞类型:", paste(receiver_celltypes, collapse = ", "), "\n")

# 获取细胞ID
sender_cells <- rownames(meta)[meta$celltype_manual %in% sender_celltypes]
receiver_cells <- rownames(meta)[meta$celltype_manual %in% receiver_celltypes]

#### 5.3.3 计算表达基因 ====================
# 发送细胞中的表达基因
expressed_genes_sender <- rownames(expression)[
  rowSums(expression[, sender_cells] > 0) >= 10  # 至少在10个细胞中表达
]

# 接收细胞中的表达基因
expressed_genes_receiver <- rownames(expression)[
  rowSums(expression[, receiver_cells] > 0) >= 10
]

cat(sprintf("\n表达基因统计:\n"))
cat(sprintf("发送细胞表达基因: %d\n", length(expressed_genes_sender)))
cat(sprintf("接收细胞表达基因: %d\n", length(expressed_genes_receiver)))

#### 5.3.4 定义基因集 ====================
# 选项1: 使用接收细胞中高表达的基因作为基因集
receiver_expression <- expression[, receiver_cells]
geneset_oi <- rowMeans(receiver_expression)
geneset_oi <- names(sort(geneset_oi, decreasing = TRUE)[1:200])  # 前200个高表达基因

# 选项2: 或使用特定的基因集（sig_all）

geneset_oi <- intersect(sig_all, rownames(expression))

cat(sprintf("基因集大小: %d 个基因\n", length(geneset_oi)))
cat("基因集前10个基因:", paste(head(geneset_oi, 10), collapse = ", "), "\n")

#### 5.3.5定义背景基因 ====================
background_expressed_genes <- expressed_genes_receiver[
  expressed_genes_receiver %in% rownames(ligand_target_matrix)
]
cat(sprintf("背景基因数量: %d\n", length(background_expressed_genes)))

#### 5.3.6定义表达的配体和受体 ====================
ligands <- unique(lr_network$from)
receptors <- unique(lr_network$to)

expressed_ligands <- intersect(ligands, expressed_genes_sender)
expressed_receptors <- intersect(receptors, expressed_genes_receiver)

RADIAG_ligands <- Reduce(intersect, list(ligands,sig_all,expressed_genes_sender)) 
RADIAG_receptors <- Reduce(intersect, list(receptors,sig_all,expressed_genes_sender)) 

cat(sprintf("\n表达的配体数量: %d\n", length(expressed_ligands)))
cat(sprintf("表达的受体数量: %d\n", length(expressed_receptors)))
# 表达的配体数量: 952
# 表达的受体数量: 892
cat(sprintf("\n表达的配体数量: %d\n", length(RADIAG_ligands)))
cat(sprintf("表达的受体数量: %d\n", length(RADIAG_receptors)))
# 表达的配体数量: 10
# 表达的受体数量: 10
# > cat(sprintf("\n表达的配体数量: %d\n", length(RADIAG_ligands)))
# 
# 表达的配体数量: 10
# > cat(sprintf("表达的受体数量: %d\n", length(RADIAG_receptors)))
# 表达的受体数量: 10
# > RADIAG_ligands
# [1] "ALCAM"    "CD47"     "CXCL5"    "ICAM3"    "PF4V1"    "PSEN1"    "S100A9"   "SEMA3C"   "SERPINE2" "TNFSF10" 
# > RADIAG_receptors
# [1] "ALCAM"    "SDC1"     "ACVR1B"   "CD46"     "ICAM3"    "CD47"     "AQP9"     "SLC1A5"   "TNFRSF17" "PSEN1"   

#### 5.3.7构建配体-受体网络 ====================
lr_network_expressed <- lr_network %>% 
  filter(from %in% expressed_ligands & to %in% expressed_receptors)

cat(sprintf("\n表达的配体-受体对数量: %d\n", nrow(lr_network_expressed)))
cat(sprintf("唯一配体: %d\n", length(unique(lr_network_expressed$from))))
cat(sprintf("唯一受体: %d\n", length(unique(lr_network_expressed$to))))
# 表达的配体-受体对数量: 3693
# 唯一配体: 925
# 唯一受体: 839
lr_network_RADIAG <- lr_network %>%
  filter(
    (from %in% RADIAG_ligands & to %in% expressed_receptors) |
      (from %in% expressed_ligands & to %in% RADIAG_receptors)
  )
cat(sprintf("\n表达的配体-受体对数量: %d\n", nrow(lr_network_RADIAG)))
cat(sprintf("唯一配体: %d\n", length(unique(lr_network_RADIAG$from))))
cat(sprintf("唯一受体: %d\n", length(unique(lr_network_RADIAG$to))))
# 表达的配体-受体对数量: 115
# 唯一配体: 74
# 唯一受体: 51

#### 5.3.8计算配体活性 ====================
cat("\n=== 计算配体活性 ===\n")
potential_ligands <- unique(lr_network_RADIAG$from)
potential_ligands <- unique(lr_network_expressed$from)

# 简化的配体活性计算函数
calculate_ligand_activity <- function(geneset, background, ligand_target_matrix, ligands) {
  results <- data.frame()
  
  for (ligand in ligands) {
    if (ligand %in% rownames(ligand_target_matrix)) {
      # 获取该配体的靶基因权重
      target_weights <- ligand_target_matrix[ligand, ]
      
      # 筛选在背景基因中的靶基因
      target_weights <- target_weights[names(target_weights) %in% background]
      
      if (length(target_weights) > 10) {
        # 计算相关性
        is_target <- as.numeric(names(target_weights) %in% geneset)
        
        if (sd(target_weights) > 0 && sd(is_target) > 0) {
          pearson <- cor(target_weights, is_target, method = "pearson")
          
          # 计算AUC-like分数
          ranks <- rank(target_weights)
          target_ranks <- ranks[names(target_weights) %in% geneset]
          auroc <- mean(target_ranks) / length(ranks)
          
          results <- rbind(results, data.frame(
            test_ligand = ligand,
            pearson = pearson,
            auroc = auroc,
            n_targets = sum(names(target_weights) %in% geneset),
            mean_weight = mean(target_weights[names(target_weights) %in% geneset])
          ))
        }
      }
    }
  }
  
  return(results %>% arrange(-pearson))
}

# 计算配体活性
ligand_activities <- calculate_ligand_activity(
  geneset = geneset_oi,
  background = background_expressed_genes,
  ligand_target_matrix = ligand_target_matrix,
  ligands = potential_ligands
)

cat(sprintf("计算了 %d 个配体的活性\n", nrow(ligand_activities)))

#### 5.3.9查看结果 ====================
cat("\n=== 配体活性Top 10 ===\n")
print(head(ligand_activities, 10))

#### 5.3.10提取Top配体 ====================
best_upstream_ligands <- ligand_activities %>% 
  top_n(30, pearson) %>% 
  pull(test_ligand)

cat(sprintf("\nTop 30 配体:\n"))
print(best_upstream_ligands)

#### 5.3.11提取配体-受体对 ====================
# 所有Top配体的受体
lr_network_top <- lr_network_RADIAG %>% 
  filter(from %in% best_upstream_ligands) %>% 
  distinct(from, to)

cat(sprintf("\nTop配体的受体对数量: %d\n", nrow(lr_network_top)))
# Top配体的受体对数量: 4

#### 5.3.12配体活性排名可视化 ====================

# 创建配体活性排名图
library(ggplot2)
library(ggrepel)
# 为所有配体计算活性（包括非RADIAG配体）

cat("\n=== 计算所有配体活性（用于排名） ===\n")
all_expressed_ligands <- unique(lr_network_expressed$from)  # 所有表达的配体

# 计算所有表达配体的活性
all_ligand_activities <- calculate_ligand_activity(
  geneset = geneset_oi,
  background = background_expressed_genes,
  ligand_target_matrix = ligand_target_matrix,
  ligands = all_expressed_ligands
)

# 标记 RADIAG 配体
all_ligand_activities <- all_ligand_activities %>%
  mutate(is_RADIAG = test_ligand %in% RADIAG_ligands,
         ligand_type = ifelse(is_RADIAG, "RADIAG ligand", "Other ligand"),
         rank = rank(-pearson, ties.method = "min")) %>%  # 按pearson相关性降序排名
  arrange(rank)

# 查看RADIAG配体的排名
RADIAG_ligand_ranks <- all_ligand_activities %>%
  filter(is_RADIAG) %>%
  select(test_ligand, pearson, auroc, rank)

cat("\nRADIAG配体排名:\n")
print(RADIAG_ligand_ranks)
# test_ligand       pearson     auroc rank
# 1        CXCL5  5.242189e-05 0.6440126  169
# 2        ICAM3 -1.913767e-03 0.6222689  225
# 3        PSEN1 -5.718887e-03 0.5847689  384
# 4        PF4V1 -6.873665e-03 0.5978992  461
# 5     SERPINE2 -9.293588e-03 0.5444328  614
# 6        ALCAM -1.041769e-02 0.5536765  689
# 7         CD47 -1.128637e-02 0.5459034  744
# 8      TNFSF10 -1.300364e-02 0.5856092  823
# 9       SEMA3C -1.486851e-02 0.5415966  890
# 10      S100A9 -1.819120e-02 0.5146008  921

# 绘制排名图（直接在点上标注名称）
ligand_rank_plot <- ggplot(all_ligand_activities, aes(x = rank, y = pearson, color = ligand_type)) +
  geom_point(size = 2.5, alpha = 0.7) +
  # 突出显示is_RADIAG配体
  geom_point(data = subset(all_ligand_activities, is_RADIAG), 
             aes(x = rank, y = pearson), size = 3.5, color = "#E41A1C") +
  # 直接在红色圆点旁边标记is_RADIAG名称
  geom_text(data = subset(all_ligand_activities, is_RADIAG),
            aes(x = rank, y = pearson, label = test_ligand),
            color = "#000000",          # 标签颜色与点一致
            size = 3.0,                 # 字体大小
            # fontface = "bold",          # 粗体
            hjust = -0.2,               # 水平调整：-0.2=标签在点右侧，0.5=居中，1.2=左侧
            vjust = 0,                # 垂直调整：0=下方，0.5=居中，1=上方
            check_overlap = F) +    # 允许标签重叠
  scale_color_manual(values = c("RADIAG ligand" = "#E41A1C", "Other ligand" = "#377EB8")) +
  labs(title = paste( "Ligand Activity Ranking in", sample),
       x = "Rank (by Pearson correlation)",
       y = "Pearson Correlation with Target Genes",
       color = "Ligand Type") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom",
        plot.title = element_text(hjust = 0.5, face = "bold"),
        panel.grid.minor = element_blank()) +
  # 可选：调整x轴范围，为标签留出空间
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.15)))  # 右侧多留15%空间
print(ligand_rank_plot)


# 保存图形
output_file <- file.path(output_dir, "ligand_activity_ranking_ra.pdf")
ggsave(output_file, ligand_rank_plot, width = 5, height = 5, dpi = 300)
cat("✓ Graph saved to:", output_file, "\n")

# 保存PNG版本
# png_file <- file.path(output_dir, "ligand_activity_ranking_ada_at.png")
# ggsave(png_file, ligand_rank_plot, width = 5, height = 5, dpi = 300)
# cat("✓ PNG version saved to:", png_file, "\n")


#### 5.3.13受体活性排名可视化 ====================
# 首先需要定义一个计算受体活性的函数（基于受体相关的网络）
cat("\n=== 计算受体活性 ===\n")

# 创建受体-靶基因矩阵（基于配体-受体-靶基因的间接关系）
# 方法：受体活性 = 其对应配体的平均活性
# 计算受体活性
head(lr_network)
table(is.na(ligand_activities))
table(is.na(lr_network_expressed))
create_receptor_activity_matrix <- function(ligand_activities, lr_network_expressed) {
  # 将配体活性映射到其对应的受体
  receptor_activity <- lr_network_expressed %>%
    left_join(ligand_activities, by = c("from" = "test_ligand")) %>%
    filter(!is.na(pearson)) %>%  # 移除没有活性数据的配体-受体对
    group_by(to) %>%  # 按受体分组
    summarise(mean_pearson = mean(pearson, na.rm = TRUE),
              mean_auroc = mean(auroc, na.rm = TRUE),
              n_ligands = n_distinct(from),
              ligands = paste(unique(from), collapse = ", "),
              .groups = "drop") %>%
    rename(receptor = to) %>%
    arrange(-mean_pearson) %>%
    mutate(rank = rank(-mean_pearson, ties.method = "min"))
  
  return(receptor_activity)
}

receptor_activities <- create_receptor_activity_matrix(all_ligand_activities, lr_network_expressed)


# 标记RADIAG受体
receptor_activities <- receptor_activities %>%
  mutate(is_RADIAG = receptor %in% RADIAG_receptors,
         receptor_type = ifelse(is_RADIAG, "RADIAG receptor", "Other receptor"))

# 查看RADIAG受体的排名
RADIAG_receptor_ranks <- receptor_activities %>%
  filter(is_RADIAG) %>%
  select(receptor, mean_pearson, mean_auroc, n_ligands, rank)

cat("\nRADIAG受体排名:\n")
print(RADIAG_receptor_ranks)

# 创建受体活性排名图（直接在点上标注名称）
receptor_rank_plot <- ggplot(receptor_activities, aes(x = rank, y = mean_pearson, color = receptor_type)) +
  geom_point(size = 2.5, alpha = 0.7) +
  # 突出显示RADIAG受体
  geom_point(data = subset(receptor_activities, is_RADIAG), 
             aes(x = rank, y = mean_pearson), size = 3.5, color = "#4DAF4A") +
  # 直接在绿色圆点旁边标记RADIAG受体名称
  geom_text(data = subset(receptor_activities, is_RADIAG),
            aes(x = rank, y = mean_pearson, label = receptor),
            color = "#000000",          # 标签颜色改为黑色，与配体图保持一致
            size = 3.0,                 # 字体大小
            hjust = -0.2,               # 水平调整：标签在点右侧
            vjust = 0,                  # 垂直调整：标签在点下方
            check_overlap = F) +        # 允许标签重叠
  scale_color_manual(values = c("RADIAG receptor" = "#4DAF4A", "Other receptor" = "#984EA3")) +
  labs(title = paste("Receptor Activity Ranking in", sample),
       x = "Rank (by mean Pearson correlation of ligands)",
       y = "Mean Pearson Correlation of Associated Ligands",
       color = "Receptor Type") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom",
        plot.title = element_text(hjust = 0.5, face = "bold"),
        panel.grid.minor = element_blank()) +
  # 调整x轴范围，为标签留出空间
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.15)))  # 右侧多留15%空间

print(receptor_rank_plot)


# 保存图形
output_file <- file.path(output_dir, "receptor_activity_ranking_ra.pdf")
ggsave(output_file, receptor_rank_plot, width = 5, height = 5, dpi = 300)
cat("✓ Graph saved to:", output_file, "\n")

# # 保存PNG版本
# png_file <- file.path(output_dir, "receptor_activity_ranking_ada_at.png")
# ggsave(png_file, ligand_rank_plot, width = 5, height = 5, dpi = 300)
# cat("✓ PNG version saved to:", png_file, "\n")

#### 5.3.14生成汇总报告 ====================
cat("\n=== 分析结果汇总 ===\n")
cat(sprintf("总表达配体数量: %d\n", length(all_expressed_ligands)))
cat(sprintf("RADIAG相关配体数量: %d\n", length(RADIAG_ligands)))
cat(sprintf("RADIAG配体在Top 20中的数量: %d\n", 
            sum(all_ligand_activities$is_RADIAG[1:min(20, nrow(all_ligand_activities))])))
cat(sprintf("RADIAG配体平均排名: %.1f\n", 
            mean(RADIAG_ligand_ranks$rank)))
cat(sprintf("\n总活性受体数量: %d\n", nrow(receptor_activities)))
cat(sprintf("RADIAG相关受体数量: %d\n", length(RADIAG_receptors)))
cat(sprintf("RADIAG受体在Top 20中的数量: %d\n", 
            sum(receptor_activities$is_RADIAG[1:min(20, nrow(receptor_activities))])))
cat(sprintf("RADIAG受体平均排名: %.1f\n", 
            mean(RADIAG_receptor_ranks$rank)))

# 创建排名表格输出
write.csv(all_ligand_activities, "03_results/04_cell_communication/RAvsHC/ligand_activity_rankings.csv", row.names = FALSE)
write.csv(receptor_activities, "03_results/04_cell_communication/RAvsHC/receptor_activity_rankings.csv", row.names = FALSE)



#### 5.3.15配体活性相关性热力图（突出RADIAG配体）====================
cat("\n=== 创建配体活性相关性热力图 ===\n")

# 准备配体活性数据（使用之前计算的all_ligand_activities）
ligand_correlation_data <- all_ligand_activities %>%
  mutate(
    # 标记RADIAG配体
    ligand_type = ifelse(test_ligand %in% RADIAG_ligands, "RADIAG Ligand", "Other Ligand"),
    # 创建点的大小（基于靶基因数量，缩放到合理范围）
    point_size = scales::rescale(n_targets, to = c(2, 8)),
    # 为排名靠前的RADIAG配体添加标签（前10名）
    show_label = ifelse(test_ligand %in% RADIAG_ligands & rank <= 10, test_ligand, "")
  )

# 计算统计信息用于图例说明
RADIAG_stats <- ligand_correlation_data %>%
  filter(ligand_type == "RADIAG Ligand") %>%
  summarise(
    avg_pearson = mean(pearson, na.rm = TRUE),
    avg_auroc = mean(auroc, na.rm = TRUE),
    count = n()
  )

cat(sprintf("RADIAG配体统计: 数量=%d, 平均Pearson=%.3f, 平均AUROC=%.3f\n", 
            RADIAG_stats$count, RADIAG_stats$avg_pearson, RADIAG_stats$avg_auroc))

# 创建相关性热力图
ligand_corr_heatmap <- ggplot(ligand_correlation_data, 
                              aes(x = pearson, y = auroc)) +
  # 先绘制所有点（灰色背景点）
  geom_point(data = subset(ligand_correlation_data, ligand_type == "Other Ligand"),
             aes(size = n_targets), 
             color = "#B3B3B3", 
             alpha = 0.4,
             shape = 16) +
  # 绘制RADIAG配体点（突出显示）
  geom_point(data = subset(ligand_correlation_data, ligand_type == "RADIAG Ligand"),
             aes(size = n_targets, fill = pearson), 
             color = "black",
             shape = 21,  # 带边框的圆形
             stroke = 0.5,
             alpha = 0.8) +
  # 为重要的RADIAG配体添加标签
  geom_text_repel(data = subset(ligand_correlation_data, show_label != ""),
                  aes(label = show_label),
                  size = 3.0,
                  color = "#D73027",
                  box.padding = 0.25,
                  point.padding = 0.3,
                  segment.color = "#D73027",
                  segment.alpha = 0.5,
                  segment.size = 0.4,
                  max.overlaps = 20,
                  min.segment.length = 0.1,
                  force = 1) +
  # 颜色渐变（仅用于RADIAG配体）
  scale_fill_gradient2(name = "Pearson\n(RADIAG)",
                       low = "#4575B4",  # 蓝色
                       mid = "#FFFFBF",  # 黄色
                       high = "#D73027", # 红色
                       midpoint = median(ligand_correlation_data$pearson[ligand_correlation_data$ligand_type == "RADIAG Ligand"]),
                       guide = guide_colorbar(order = 1)) +
  # 点大小比例尺
  scale_size_continuous(name = "Number of\nTarget Genes",
                        range = c(2, 8),
                        breaks = c(min(ligand_correlation_data$n_targets),
                                   median(ligand_correlation_data$n_targets),
                                   max(ligand_correlation_data$n_targets)),
                        guide = guide_legend(order = 2)) +
  # 坐标轴和标签
  labs(
    title = paste("Ligand Activity Correlation in", sample) ,
    subtitle = paste("Highlighting", length(RADIAG_ligands), "RADIAG-related ligands (red points)"),
    x = "Pearson Correlation with Target Genes",
    y = "AUROC Score",
    caption = paste("Total ligands:", nrow(ligand_correlation_data), 
                    "| RADIAG ligands:", RADIAG_stats$count,
                    "| Mean Pearson (RADIAG):", round(RADIAG_stats$avg_pearson, 3))
  ) +
  # 主题设置
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "#666666"),
    plot.caption = element_text(hjust = 0, size = 9, color = "#666666", margin = margin(t = 10)),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 10),
    legend.position = "right",
    legend.box = "vertical",
    legend.margin = margin(t = 0, r = 0, b = 0, l = 0),
    legend.spacing.y = unit(0.2, "cm"),
    panel.grid.major = element_line(color = "#F0F0F0", linewidth = 0.5),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(fill = NA, color = "#E0E0E0", linewidth = 0.5),
    plot.margin = margin(15, 15, 15, 15)
  ) +
  # 添加参考线
  geom_vline(xintercept = 0, color = "#D0D0D0", linetype = "dashed", linewidth = 0.4, alpha = 0.6) +
  geom_hline(yintercept = 0.5, color = "#D0D0D0", linetype = "dashed", linewidth = 0.4, alpha = 0.6) +
  # 添加统计信息注释
  annotate("text", 
           x = min(ligand_correlation_data$pearson) + 0.02, 
           y = max(ligand_correlation_data$auroc) - 0.02,
           label = paste("RADIAG ligands:", RADIAG_stats$count),
           hjust = 0, vjust = 1,
           size = 3.5, color = "#D73027", fontface = "bold")

print(ligand_corr_heatmap)

# 保存热力图
ggsave("03_results/04_cell_communication/RAvsHC/ligand_correlation_heatmap_ra.pdf", ligand_corr_heatmap, width = 6, height = 5)
# ggsave("ligand_correlation_heatmap.png", ligand_corr_heatmap, width = 10, height = 7, dpi = 300)

#### 5.3.16 受体活性相关性热力图（突出RADIAG受体）====================
cat("\n=== 创建受体活性相关性热力图 ===\n")

# 准备受体活性数据
receptor_correlation_data <- receptor_activities %>%
  mutate(
    # 标记RADIAG受体
    receptor_type = ifelse(receptor %in% RADIAG_receptors, "RADIAG Receptor", "Other Receptor"),
    # 创建点的大小（基于关联配体数量）
    point_size = scales::rescale(n_ligands, to = c(2, 8)),
    # 为排名靠前的RADIAG受体添加标签（前5名）
    show_label = ifelse(receptor %in% RADIAG_receptors & rank <= 5, receptor, "")
  )

# 计算受体统计信息
RADIAG_receptor_stats <- receptor_correlation_data %>%
  filter(receptor_type == "RADIAG Receptor") %>%
  summarise(
    avg_pearson = mean(mean_pearson, na.rm = TRUE),
    count = n()
  )

cat(sprintf("RADIAG受体统计: 数量=%d, 平均Pearson=%.3f\n", 
            RADIAG_receptor_stats$count, RADIAG_receptor_stats$avg_pearson))

# 创建受体相关性热力图
receptor_corr_heatmap <- ggplot(receptor_correlation_data, 
                                aes(x = mean_pearson, y = mean_auroc)) +
  # 先绘制所有受体点（灰色背景）
  geom_point(data = subset(receptor_correlation_data, receptor_type == "Other Receptor"),
             aes(size = n_ligands), 
             color = "#B3B3B3", 
             alpha = 0.4,
             shape = 16) +
  # 绘制RADIAG受体点（突出显示）
  geom_point(data = subset(receptor_correlation_data, receptor_type == "RADIAG Receptor"),
             aes(size = n_ligands, fill = mean_pearson), 
             color = "black",
             shape = 21,
             stroke = 0.5,
             alpha = 0.8) +
  # 为重要的RADIAG受体添加标签
  geom_text_repel(data = subset(receptor_correlation_data, show_label != ""),
                  aes(label = show_label),
                  size = 3.0,
                  color = "#1A9850",
                  box.padding = 0.25,
                  point.padding = 0.3,
                  segment.color = "#1A9850",
                  segment.alpha = 0.5,
                  segment.size = 0.4,
                  max.overlaps = 15,
                  min.segment.length = 0.1) +
  # 颜色渐变（仅用于RADIAG受体）
  scale_fill_gradient2(name = "Mean Pearson\n(RADIAG)",
                       low = "#4575B4",
                       mid = "#FFFFBF",
                       high = "#1A9850",  # 绿色
                       midpoint = median(receptor_correlation_data$mean_pearson[receptor_correlation_data$receptor_type == "RADIAG Receptor"]),
                       guide = guide_colorbar(order = 1)) +
  # 点大小比例尺
  scale_size_continuous(name = "Number of\nAssociated Ligands",
                        range = c(2, 8),
                        breaks = c(min(receptor_correlation_data$n_ligands),
                                   median(receptor_correlation_data$n_ligands),
                                   max(receptor_correlation_data$n_ligands)),
                        guide = guide_legend(order = 2)) +
  # 坐标轴和标签
  labs(
    title = paste("Receptor Activity Correlation in", sample) ,
    subtitle = paste("Highlighting", length(RADIAG_receptors), "RADIAG-related receptors (green points)"),
    x = "Mean Pearson Correlation of Associated Ligands",
    y = "Mean AUROC Score",
    caption = paste("Total receptors:", nrow(receptor_correlation_data), 
                    "| RADIAG receptors:", RADIAG_receptor_stats$count)
  ) +
  # 主题设置（与配体图保持一致）
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "#666666"),
    plot.caption = element_text(hjust = 0, size = 9, color = "#666666", margin = margin(t = 10)),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 10),
    legend.position = "right",
    legend.box = "vertical",
    legend.margin = margin(t = 0, r = 0, b = 0, l = 0),
    panel.grid.major = element_line(color = "#F0F0F0", linewidth = 0.5),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(fill = NA, color = "#E0E0E0", linewidth = 0.5),
    plot.margin = margin(15, 15, 15, 15)
  ) +
  # 添加参考线
  geom_vline(xintercept = 0, color = "#D0D0D0", linetype = "dashed", linewidth = 0.4, alpha = 0.6) +
  geom_hline(yintercept = 0.5, color = "#D0D0D0", linetype = "dashed", linewidth = 0.4, alpha = 0.6) +
  # 添加统计信息注释
  annotate("text", 
           x = min(receptor_correlation_data$mean_pearson) + 0.02, 
           y = max(receptor_correlation_data$mean_auroc) - 0.02,
           label = paste("RADIAG receptors:", RADIAG_receptor_stats$count),
           hjust = 0, vjust = 1,
           size = 3.5, color = "#1A9850", fontface = "bold")

print(receptor_corr_heatmap)

# 保存热力图
ggsave("03_results/04_cell_communication/RAvsHC/receptor_correlation_heatmap.pdf", receptor_corr_heatmap, width = 6, height = 5)
# ggsave("receptor_correlation_heatmap.png", receptor_corr_heatmap, width = 10, height = 7, dpi = 300)



# 5.4 hc ----------------------------
#### 5.4.1 提取表达矩阵和元数据 --------
seu <- combined_seurat # seu_ada_at seu_ada_bt seu_tofa_at seu_tofa_bt
sample <- "HC"
expression <- GetAssayData(seu, assay = "RNA", layer = "data")  # 使用标准化数据
meta <- seu@meta.data

# 确保有细胞类型信息
if (!"celltype_manual" %in% colnames(meta)) {
  stop("请确保meta.data中有'celltype'列")
}

# 获取所有细胞类型
all_celltypes <- unique(meta$celltype_manual)
cat("\n所有细胞类型:", paste(all_celltypes, collapse = ", "), "\n")

#### 5.4.2 定义发送和接收细胞 ====================
# 选项1: 分析所有细胞类型间的通讯
sender_celltypes <- all_celltypes
receiver_celltypes <- all_celltypes

# 选项2: 或指定特定的发送/接收细胞类型
# sender_celltypes <- c("MG")  # 发送者
# receiver_celltypes <- c( "MG","CD4")       # 接收者

cat("\n发送细胞类型:", paste(sender_celltypes, collapse = ", "), "\n")
cat("接收细胞类型:", paste(receiver_celltypes, collapse = ", "), "\n")

# 获取细胞ID
sender_cells <- rownames(meta)[meta$celltype %in% sender_celltypes]
receiver_cells <- rownames(meta)[meta$celltype %in% receiver_celltypes]

#### 5.4.3 计算表达基因 ====================
# 发送细胞中的表达基因
expressed_genes_sender <- rownames(expression)[
  rowSums(expression[, sender_cells] > 0) >= 10  # 至少在10个细胞中表达
]

# 接收细胞中的表达基因
expressed_genes_receiver <- rownames(expression)[
  rowSums(expression[, receiver_cells] > 0) >= 10
]

cat(sprintf("\n表达基因统计:\n"))
cat(sprintf("发送细胞表达基因: %d\n", length(expressed_genes_sender)))
cat(sprintf("接收细胞表达基因: %d\n", length(expressed_genes_receiver)))

#### 5.4.4 定义基因集 ====================
# 选项1: 使用接收细胞中高表达的基因作为基因集
receiver_expression <- expression[, receiver_cells]
geneset_oi <- rowMeans(receiver_expression)
geneset_oi <- names(sort(geneset_oi, decreasing = TRUE)[1:200])  # 前200个高表达基因

# 选项2: 或使用特定的基因集（如RADIAG.gene）
geneset_oi <- intersect(sig_all, rownames(expression))

cat(sprintf("基因集大小: %d 个基因\n", length(geneset_oi)))
cat("基因集前10个基因:", paste(head(geneset_oi, 10), collapse = ", "), "\n")

#### 5.4.5 定义背景基因 ====================
background_expressed_genes <- expressed_genes_receiver[
  expressed_genes_receiver %in% rownames(ligand_target_matrix)
]
cat(sprintf("背景基因数量: %d\n", length(background_expressed_genes)))

#### 5.4.6 定义表达的配体和受体 ====================
ligands <- unique(lr_network$from)
receptors <- unique(lr_network$to)

expressed_ligands <- intersect(ligands, expressed_genes_sender)
expressed_receptors <- intersect(receptors, expressed_genes_receiver)

RADIAG_ligands <- intersect(sig_all, expressed_ligands)
RADIAG_receptors <- intersect(sig_all, expressed_receptors)

cat(sprintf("\n表达的配体数量: %d\n", length(expressed_ligands)))
cat(sprintf("表达的受体数量: %d\n", length(expressed_receptors)))
# 表达的配体数量: 784
# 表达的受体数量: 765
cat(sprintf("\n表达的配体数量: %d\n", length(RADIAG_ligands)))
cat(sprintf("表达的受体数量: %d\n", length(RADIAG_receptors)))
# 表达的配体数量: 10
# 表达的受体数量: 10

#### 5.4.7 构建配体-受体网络 ====================
lr_network_expressed <- lr_network %>% 
  filter(from %in% expressed_ligands & to %in% expressed_receptors)

cat(sprintf("\n表达的配体-受体对数量: %d\n", nrow(lr_network_expressed)))
cat(sprintf("唯一配体: %d\n", length(unique(lr_network_expressed$from))))
cat(sprintf("唯一受体: %d\n", length(unique(lr_network_expressed$to))))
# 表达的配体-受体对数量: 2943
# 唯一配体: 788
# 唯一受体: 736
lr_network_RADIAG <- lr_network %>%
  filter(
    (from %in% RADIAG_ligands & to %in% expressed_receptors) |
      (from %in% expressed_ligands & to %in% RADIAG_receptors)
  )
cat(sprintf("\n表达的配体-受体对数量: %d\n", nrow(lr_network_RADIAG)))
cat(sprintf("唯一配体: %d\n", length(unique(lr_network_RADIAG$from))))
cat(sprintf("唯一受体: %d\n", length(unique(lr_network_RADIAG$to))))
# 表达的配体-受体对数量: 115
# 唯一配体: 74
# 唯一受体: 51

#### 5.4.8 计算配体活性 ====================
cat("\n=== 计算配体活性 ===\n")
potential_ligands <- unique(lr_network_RADIAG$from)
potential_ligands <- unique(lr_network_expressed$from)

# 简化的配体活性计算函数
calculate_ligand_activity <- function(geneset, background, ligand_target_matrix, ligands) {
  results <- data.frame()
  
  for (ligand in ligands) {
    if (ligand %in% rownames(ligand_target_matrix)) {
      # 获取该配体的靶基因权重
      target_weights <- ligand_target_matrix[ligand, ]
      
      # 筛选在背景基因中的靶基因
      target_weights <- target_weights[names(target_weights) %in% background]
      
      if (length(target_weights) > 10) {
        # 计算相关性
        is_target <- as.numeric(names(target_weights) %in% geneset)
        
        if (sd(target_weights) > 0 && sd(is_target) > 0) {
          pearson <- cor(target_weights, is_target, method = "pearson")
          
          # 计算AUC-like分数
          ranks <- rank(target_weights)
          target_ranks <- ranks[names(target_weights) %in% geneset]
          auroc <- mean(target_ranks) / length(ranks)
          
          results <- rbind(results, data.frame(
            test_ligand = ligand,
            pearson = pearson,
            auroc = auroc,
            n_targets = sum(names(target_weights) %in% geneset),
            mean_weight = mean(target_weights[names(target_weights) %in% geneset])
          ))
        }
      }
    }
  }
  
  return(results %>% arrange(-pearson))
}

# 计算配体活性
ligand_activities <- calculate_ligand_activity(
  geneset = geneset_oi,
  background = background_expressed_genes,
  ligand_target_matrix = ligand_target_matrix,
  ligands = potential_ligands
)

cat(sprintf("计算了 %d 个配体的活性\n", nrow(ligand_activities)))

#### 5.4.9 查看结果 ====================
cat("\n=== 配体活性Top 10 ===\n")
print(head(ligand_activities, 10))

#### 5.4.10 提取Top配体 ====================
best_upstream_ligands <- ligand_activities %>% 
  top_n(30, pearson) %>% 
  pull(test_ligand)

cat(sprintf("\nTop 30 配体:\n"))
print(best_upstream_ligands)

#### 5.4.11 提取配体-受体对 ====================
# 所有Top配体的受体
lr_network_top <- lr_network_RADIAG %>% 
  filter(from %in% best_upstream_ligands) %>% 
  distinct(from, to)

cat(sprintf("\nTop配体的受体对数量: %d\n", nrow(lr_network_top)))

#### 5.4.12 配体活性排名可视化 ====================

# 创建配体活性排名图
library(ggplot2)
library(ggrepel)
# 为所有配体计算活性（包括非RADIAG配体）

cat("\n=== 计算所有配体活性（用于排名） ===\n")
all_expressed_ligands <- unique(lr_network_expressed$from)  # 所有表达的配体

# 计算所有表达配体的活性
all_ligand_activities <- calculate_ligand_activity(
  geneset = geneset_oi,
  background = background_expressed_genes,
  ligand_target_matrix = ligand_target_matrix,
  ligands = all_expressed_ligands
)

# 标记RADIAG配体
all_ligand_activities <- all_ligand_activities %>%
  mutate(is_RADIAG = test_ligand %in% RADIAG_ligands,
         ligand_type = ifelse(is_RADIAG, "RADIAG ligand", "Other ligand"),
         rank = rank(-pearson, ties.method = "min")) %>%  # 按pearson相关性降序排名
  arrange(rank)

# 查看RADIAG配体的排名
RADIAG_ligand_ranks <- all_ligand_activities %>%
  filter(is_RADIAG) %>%
  select(test_ligand, pearson, auroc, rank)

cat("\nRADIAG配体排名:\n")
print(RADIAG_ligand_ranks)


# 绘制排名图（直接在点上标注名称）
ligand_rank_plot <- ggplot(all_ligand_activities, aes(x = rank, y = pearson, color = ligand_type)) +
  geom_point(size = 2.5, alpha = 0.7) +
  # 突出显示RADIAG配体
  geom_point(data = subset(all_ligand_activities, is_RADIAG), 
             aes(x = rank, y = pearson), size = 3.5, color = "#E41A1C") +
  # 直接在红色圆点旁边标记RADIAG名称
  geom_text(data = subset(all_ligand_activities, is_RADIAG),
            aes(x = rank, y = pearson, label = test_ligand),
            color = "#000000",          # 标签颜色与点一致
            size = 3.0,                 # 字体大小
            # fontface = "bold",          # 粗体
            hjust = -0.2,               # 水平调整：-0.2=标签在点右侧，0.5=居中，1.2=左侧
            vjust = 0,                # 垂直调整：0=下方，0.5=居中，1=上方
            check_overlap = F) +    # 允许标签重叠
  scale_color_manual(values = c("RADIAG ligand" = "#E41A1C", "Other ligand" = "#377EB8")) +
  labs(title = paste( "Ligand Activity Ranking in", sample),
       x = "Rank (by Pearson correlation)",
       y = "Pearson Correlation with Target Genes",
       color = "Ligand Type") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom",
        plot.title = element_text(hjust = 0.5, face = "bold"),
        panel.grid.minor = element_blank()) +
  # 可选：调整x轴范围，为标签留出空间
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.15)))  # 右侧多留15%空间
print(ligand_rank_plot)


# 保存图形
output_file <- file.path(output_dir,paste("ligand_activity_ranking_",sample, ".pdf")  )
ggsave(output_file, ligand_rank_plot, width = 5, height = 5, dpi = 300)
cat("✓ Graph saved to:", output_file, "\n")

 # # 保存PNG版本
# png_file <- file.path(output_dir, paste("ligand_activity_ranking_",sample, ".pdf"))
# ggsave(png_file, ligand_rank_plot, width = 5, height = 5, dpi = 300)
# cat("✓ PNG version saved to:", png_file, "\n")


#### 5.4.13 受体活性排名可视化 ====================
# 首先需要定义一个计算受体活性的函数（基于受体相关的网络）
cat("\n=== 计算受体活性 ===\n")

# 创建受体-靶基因矩阵（基于配体-受体-靶基因的间接关系）
# 方法：受体活性 = 其对应配体的平均活性
# 计算受体活性
receptor_activities <- create_receptor_activity_matrix(all_ligand_activities, lr_network_expressed)

# 标记RADIAG受体
receptor_activities <- receptor_activities %>%
  mutate(is_RADIAG = receptor %in% RADIAG_receptors,
         receptor_type = ifelse(is_RADIAG, "RADIAG receptor", "Other receptor"))

# 查看RADIAG受体的排名
RADIAG_receptor_ranks <- receptor_activities %>%
  filter(is_RADIAG) %>%
  select(receptor, mean_pearson, mean_auroc, n_ligands, rank)

cat("\nRADIAG受体排名:\n")
print(RADIAG_receptor_ranks)

# 创建受体活性排名图（直接在点上标注名称）
receptor_rank_plot <- ggplot(receptor_activities, aes(x = rank, y = mean_pearson, color = receptor_type)) +
  geom_point(size = 2.5, alpha = 0.7) +
  # 突出显示RADIAG受体
  geom_point(data = subset(receptor_activities, is_RADIAG), 
             aes(x = rank, y = mean_pearson), size = 3.5, color = "#4DAF4A") +
  # 直接在绿色圆点旁边标记RADIAG受体名称
  geom_text(data = subset(receptor_activities, is_RADIAG),
            aes(x = rank, y = mean_pearson, label = receptor),
            color = "#000000",          # 标签颜色改为黑色，与配体图保持一致
            size = 3.0,                 # 字体大小
            hjust = -0.2,               # 水平调整：标签在点右侧
            vjust = 0,                  # 垂直调整：标签在点下方
            check_overlap = F) +        # 允许标签重叠
  scale_color_manual(values = c("RADIAG receptor" = "#4DAF4A", "Other receptor" = "#984EA3")) +
  labs(title = paste("Receptor Activity Ranking in", sample),
       x = "Rank (by mean Pearson correlation of ligands)",
       y = "Mean Pearson Correlation of Associated Ligands",
       color = "Receptor Type") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom",
        plot.title = element_text(hjust = 0.5, face = "bold"),
        panel.grid.minor = element_blank()) +
  # 调整x轴范围，为标签留出空间
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.15)))  # 右侧多留15%空间

print(receptor_rank_plot)


# 保存图形
output_file <- file.path(output_dir, paste("receptor_activity_ranking_", sample, ".pdf") )
ggsave(output_file, receptor_rank_plot, width = 5, height = 5, dpi = 300)
cat("✓ Graph saved to:", output_file, "\n")

# # 保存PNG版本
# png_file <- file.path(output_dir, "receptor_activity_ranking_ada_at.png")
# ggsave(png_file, ligand_rank_plot, width = 5, height = 5, dpi = 300)
# cat("✓ PNG version saved to:", png_file, "\n")

#### 5.4.14 生成汇总报告 ====================
cat("\n=== 分析结果汇总 ===\n")
cat(sprintf("总表达配体数量: %d\n", length(all_expressed_ligands)))
cat(sprintf("RADIAG相关配体数量: %d\n", length(RADIAG_ligands)))
cat(sprintf("RADIAG配体在Top 20中的数量: %d\n", 
            sum(all_ligand_activities$is_RADIAG[1:min(20, nrow(all_ligand_activities))])))
cat(sprintf("RADIAG配体平均排名: %.1f\n", 
            mean(RADIAG_ligand_ranks$rank)))
cat(sprintf("\n总活性受体数量: %d\n", nrow(receptor_activities)))
cat(sprintf("RADIAG相关受体数量: %d\n", length(RADIAG_receptors)))
cat(sprintf("RADIAG受体在Top 20中的数量: %d\n", 
            sum(receptor_activities$is_RADIAG[1:min(20, nrow(receptor_activities))])))
cat(sprintf("RADIAG受体平均排名: %.1f\n", 
            mean(RADIAG_receptor_ranks$rank)))

# 创建排名表格输出
ligand_file <- file.path(output_dir, paste("ligand_activity_rankings_", sample, ".csv") )
write.csv(all_ligand_activities, ligand_file, row.names = FALSE)
receptor_file <- file.path(output_dir, paste("receptor_activity_rankings_", sample, ".csv") )
write.csv(receptor_activities,receptor_file, row.names = FALSE)



#### 5.4.15 配体活性相关性热力图（突出RADIAG配体）====================
cat("\n=== 创建配体活性相关性热力图 ===\n")

# 准备配体活性数据（使用之前计算的all_ligand_activities）
ligand_correlation_data <- all_ligand_activities %>%
  mutate(
    # 标记RADIAG配体
    ligand_type = ifelse(test_ligand %in% RADIAG_ligands, "RADIAG Ligand", "Other Ligand"),
    # 创建点的大小（基于靶基因数量，缩放到合理范围）
    point_size = scales::rescale(n_targets, to = c(2, 8)),
    # 为排名靠前的RADIAG配体添加标签（前10名）
    show_label = ifelse(test_ligand %in% RADIAG_ligands & rank <= 10, test_ligand, "")
  )

# 计算统计信息用于图例说明
RADIAG_stats <- ligand_correlation_data %>%
  filter(ligand_type == "RADIAG Ligand") %>%
  summarise(
    avg_pearson = mean(pearson, na.rm = TRUE),
    avg_auroc = mean(auroc, na.rm = TRUE),
    count = n()
  )

cat(sprintf("RADIAG配体统计: 数量=%d, 平均Pearson=%.3f, 平均AUROC=%.3f\n", 
            RADIAG_stats$count, RADIAG_stats$avg_pearson, RADIAG_stats$avg_auroc))

# 创建相关性热力图
ligand_corr_heatmap <- ggplot(ligand_correlation_data, 
                              aes(x = pearson, y = auroc)) +
  # 先绘制所有点（灰色背景点）
  geom_point(data = subset(ligand_correlation_data, ligand_type == "Other Ligand"),
             aes(size = n_targets), 
             color = "#B3B3B3", 
             alpha = 0.4,
             shape = 16) +
  # 绘制RADIAG配体点（突出显示）
  geom_point(data = subset(ligand_correlation_data, ligand_type == "RADIAG Ligand"),
             aes(size = n_targets, fill = pearson), 
             color = "black",
             shape = 21,  # 带边框的圆形
             stroke = 0.5,
             alpha = 0.8) +
  # 为重要的RADIAG配体添加标签
  geom_text_repel(data = subset(ligand_correlation_data, show_label != ""),
                  aes(label = show_label),
                  size = 3.0,
                  color = "#D73027",
                  box.padding = 0.25,
                  point.padding = 0.3,
                  segment.color = "#D73027",
                  segment.alpha = 0.5,
                  segment.size = 0.4,
                  max.overlaps = 20,
                  min.segment.length = 0.1,
                  force = 1) +
  # 颜色渐变（仅用于RADIAG配体）
  scale_fill_gradient2(name = "Pearson\n(RADIAG)",
                       low = "#4575B4",  # 蓝色
                       mid = "#FFFFBF",  # 黄色
                       high = "#D73027", # 红色
                       midpoint = median(ligand_correlation_data$pearson[ligand_correlation_data$ligand_type == "RADIAG Ligand"]),
                       guide = guide_colorbar(order = 1)) +
  # 点大小比例尺
  scale_size_continuous(name = "Number of\nTarget Genes",
                        range = c(2, 8),
                        breaks = c(min(ligand_correlation_data$n_targets),
                                   median(ligand_correlation_data$n_targets),
                                   max(ligand_correlation_data$n_targets)),
                        guide = guide_legend(order = 2)) +
  # 坐标轴和标签
  labs(
    title = paste("Ligand Activity Correlation in", sample) ,
    subtitle = paste("Highlighting", length(RADIAG_ligands), "RADIAG-related ligands (red points)"),
    x = "Pearson Correlation with Target Genes",
    y = "AUROC Score",
    caption = paste("Total ligands:", nrow(ligand_correlation_data), 
                    "| RADIAG ligands:", RADIAG_stats$count,
                    "| Mean Pearson (RADIAG):", round(RADIAG_stats$avg_pearson, 3))
  ) +
  # 主题设置
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "#666666"),
    plot.caption = element_text(hjust = 0, size = 9, color = "#666666", margin = margin(t = 10)),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 10),
    legend.position = "right",
    legend.box = "vertical",
    legend.margin = margin(t = 0, r = 0, b = 0, l = 0),
    legend.spacing.y = unit(0.2, "cm"),
    panel.grid.major = element_line(color = "#F0F0F0", linewidth = 0.5),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(fill = NA, color = "#E0E0E0", linewidth = 0.5),
    plot.margin = margin(15, 15, 15, 15)
  ) +
  # 添加参考线
  geom_vline(xintercept = 0, color = "#D0D0D0", linetype = "dashed", linewidth = 0.4, alpha = 0.6) +
  geom_hline(yintercept = 0.5, color = "#D0D0D0", linetype = "dashed", linewidth = 0.4, alpha = 0.6) +
  # 添加统计信息注释
  annotate("text", 
           x = min(ligand_correlation_data$pearson) + 0.02, 
           y = max(ligand_correlation_data$auroc) - 0.02,
           label = paste("RADIAG ligands:", RADIAG_stats$count),
           hjust = 0, vjust = 1,
           size = 3.5, color = "#D73027", fontface = "bold")

print(ligand_corr_heatmap)

# 保存热力图
# ggsave("1_cell_chat/nichenet/ligand_correlation_heatmap_ada_at.pdf", ligand_corr_heatmap, width = 6, height = 5)
# ggsave("ligand_correlation_heatmap.png", ligand_corr_heatmap, width = 10, height = 7, dpi = 300)
output_file <- file.path(output_dir, paste("ligand_correlation_heatmap_", sample, ".pdf") )
ggsave(output_file, ligand_corr_heatmap, width = 6, height = 5, dpi = 300)


#### 5.4.16 受体活性相关性热力图（突出RADIAG受体）====================
cat("\n=== 创建受体活性相关性热力图 ===\n")

# 准备受体活性数据
receptor_correlation_data <- receptor_activities %>%
  mutate(
    # 标记RADIAG受体
    receptor_type = ifelse(receptor %in% RADIAG_receptors, "RADIAG Receptor", "Other Receptor"),
    # 创建点的大小（基于关联配体数量）
    point_size = scales::rescale(n_ligands, to = c(2, 8)),
    # 为排名靠前的RADIAG受体添加标签（前5名）
    show_label = ifelse(receptor %in% RADIAG_receptors & rank <= 5, receptor, "")
  )

# 计算受体统计信息
RADIAG_receptor_stats <- receptor_correlation_data %>%
  filter(receptor_type == "RADIAG Receptor") %>%
  summarise(
    avg_pearson = mean(mean_pearson, na.rm = TRUE),
    count = n()
  )

cat(sprintf("RADIAG受体统计: 数量=%d, 平均Pearson=%.3f\n", 
            RADIAG_receptor_stats$count, RADIAG_receptor_stats$avg_pearson))

# 创建受体相关性热力图
receptor_corr_heatmap <- ggplot(receptor_correlation_data, 
                                aes(x = mean_pearson, y = mean_auroc)) +
  # 先绘制所有受体点（灰色背景）
  geom_point(data = subset(receptor_correlation_data, receptor_type == "Other Receptor"),
             aes(size = n_ligands), 
             color = "#B3B3B3", 
             alpha = 0.4,
             shape = 16) +
  # 绘制RADIAG受体点（突出显示）
  geom_point(data = subset(receptor_correlation_data, receptor_type == "RADIAG Receptor"),
             aes(size = n_ligands, fill = mean_pearson), 
             color = "black",
             shape = 21,
             stroke = 0.5,
             alpha = 0.8) +
  # 为重要的RADIAG受体添加标签
  geom_text_repel(data = subset(receptor_correlation_data, show_label != ""),
                  aes(label = show_label),
                  size = 3.0,
                  color = "#1A9850",
                  box.padding = 0.25,
                  point.padding = 0.3,
                  segment.color = "#1A9850",
                  segment.alpha = 0.5,
                  segment.size = 0.4,
                  max.overlaps = 15,
                  min.segment.length = 0.1) +
  # 颜色渐变（仅用于RADIAG受体）
  scale_fill_gradient2(name = "Mean Pearson\n(RADIAG)",
                       low = "#4575B4",
                       mid = "#FFFFBF",
                       high = "#1A9850",  # 绿色
                       midpoint = median(receptor_correlation_data$mean_pearson[receptor_correlation_data$receptor_type == "RADIAG Receptor"]),
                       guide = guide_colorbar(order = 1)) +
  # 点大小比例尺
  scale_size_continuous(name = "Number of\nAssociated Ligands",
                        range = c(2, 8),
                        breaks = c(min(receptor_correlation_data$n_ligands),
                                   median(receptor_correlation_data$n_ligands),
                                   max(receptor_correlation_data$n_ligands)),
                        guide = guide_legend(order = 2)) +
  # 坐标轴和标签
  labs(
    title = paste("Receptor Activity Correlation in", sample) ,
    subtitle = paste("Highlighting", length(RADIAG_receptors), "RADIAG-related receptors (green points)"),
    x = "Mean Pearson Correlation of Associated Ligands",
    y = "Mean AUROC Score",
    caption = paste("Total receptors:", nrow(receptor_correlation_data), 
                    "| RADIAG receptors:", RADIAG_receptor_stats$count)
  ) +
  # 主题设置（与配体图保持一致）
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "#666666"),
    plot.caption = element_text(hjust = 0, size = 9, color = "#666666", margin = margin(t = 10)),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 10),
    legend.position = "right",
    legend.box = "vertical",
    legend.margin = margin(t = 0, r = 0, b = 0, l = 0),
    panel.grid.major = element_line(color = "#F0F0F0", linewidth = 0.5),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(fill = NA, color = "#E0E0E0", linewidth = 0.5),
    plot.margin = margin(15, 15, 15, 15)
  ) +
  # 添加参考线
  geom_vline(xintercept = 0, color = "#D0D0D0", linetype = "dashed", linewidth = 0.4, alpha = 0.6) +
  geom_hline(yintercept = 0.5, color = "#D0D0D0", linetype = "dashed", linewidth = 0.4, alpha = 0.6) +
  # 添加统计信息注释
  annotate("text", 
           x = min(receptor_correlation_data$mean_pearson) + 0.02, 
           y = max(receptor_correlation_data$mean_auroc) - 0.02,
           label = paste("RADIAG receptors:", RADIAG_receptor_stats$count),
           hjust = 0, vjust = 1,
           size = 3.5, color = "#1A9850", fontface = "bold")

print(receptor_corr_heatmap)

# 保存热力图
# ggsave("1_cell_chat/nichenet/receptor_correlation_heatmap.pdf", receptor_corr_heatmap, width = 6, height = 5)
# ggsave("receptor_correlation_heatmap.png", receptor_corr_heatmap, width = 10, height = 7, dpi = 300)
output_file <- file.path(output_dir, paste("receptor_correlation_heatmap_", sample, ".pdf") )
ggsave(output_file, receptor_corr_heatmap, width = 6, height = 5, dpi = 300)

cat("\n=== 相关性热力图创建完成 ===\n")
cat("生成的文件:\n")
cat("1. ligand_correlation_heatmap.pdf/png - 配体相关性热力图\n")
cat("2. receptor_correlation_heatmap.pdf/png - 受体相关性热力图\n")


# 6 RADIAG配体受体对参与哪些细胞间通讯 ====================
## 6.1. 完整分析所有配体-受体对 ====================
cat("=== 完整的RADIAG配体-受体对分析 ===\n")
# 1. 提取表达矩阵和细胞类型
seurat_ra <- subset(combined_seurat, 
                    subset = group == "RA" )

seurat_hc <- subset(combined_seurat, 
                    subset = group == "HC" )

get_expression_matrix <- function(seurat_obj) {
  list(
    matrix = GetAssayData(seurat_obj, layer = "data"),  # 使用log-normalized数据
    celltypes = as.character(seurat_obj$celltype_manual),
    cells = colnames(seurat_obj)
  )
}

RA_info <- get_expression_matrix(seurat_ra)
HC_info <- get_expression_matrix(seurat_hc)

# 2. 确认配体-受体对在数据中可用
check_genes_availability <- function(lr_pairs, exp_matrix) {
  available_pairs <- lr_pairs %>%
    filter(from %in% rownames(exp_matrix) & to %in% rownames(exp_matrix))
  
  cat(sprintf("可用配体-受体对: %d/%d (%.1f%%)\n",
              nrow(available_pairs), nrow(lr_pairs),
              nrow(available_pairs)/nrow(lr_pairs)*100))
  
  missing_ligands <- setdiff(lr_pairs$from, rownames(exp_matrix))
  missing_receptors <- setdiff(lr_pairs$to, rownames(exp_matrix))
  
  if(length(missing_ligands) > 0) {
    cat("缺失的配体:", paste(head(missing_ligands, 10), collapse=", "), "\n")
  }
  if(length(missing_receptors) > 0) {
    cat("缺失的受体:", paste(head(missing_receptors, 10), collapse=", "), "\n")
  }
  
  return(available_pairs)
}

# 合并所有可用的配体-受体对（包括AT有但BT没有的，以及BT有但AT没有的）
# 使用之前定义的RADIAG_lr_pairs
RADIAG_lr_pairs <- lr_network_expressed %>%
  filter((from %in% RADIAG_ligands & to %in% expressed_receptors) |
           (from %in% expressed_ligands & to %in% RADIAG_receptors)) %>%
  # 标记每对互作中哪一端是RADIAG基因
  mutate(
    RADIAG_role = case_when(
      from %in% RADIAG_ligands & to %in% RADIAG_receptors ~ "Both RADIAG",
      from %in% RADIAG_ligands ~ "RADIAG ligand",
      to %in% RADIAG_receptors ~ "RADIAG receptor",
      TRUE ~ "Neither"
    ),
    pair = paste0(from, " → ", to)
  )

cat(sprintf("\n发现的RADIAG相关配体-受体对数量: %d\n", nrow(RADIAG_lr_pairs)))
cat("配体-受体对示例:\n")
print(head(RADIAG_lr_pairs, 10))


available_pairs_RA <- check_genes_availability(RADIAG_lr_pairs, RA_info$matrix)
available_pairs_HC <- check_genes_availability(RADIAG_lr_pairs, HC_info$matrix)

all_available_pairs <- unique(c(
  available_pairs_RA$pair,  # AT中可用的对
  available_pairs_HC$pair   # BT中可用的对
))

cat(sprintf("总可用配体-受体对: %d\n", length(all_available_pairs)))
cat(sprintf("  - RA中可用: %d\n", length(available_pairs_RA$pair)))
cat(sprintf("  - HC中可用: %d\n", length(available_pairs_HC$pair)))
cat(sprintf("  - 两者共有: %d\n", length(intersect(available_pairs_RA$pair, available_pairs_HC$pair))))
cat(sprintf("  - 仅RA有: %d\n", length(setdiff(available_pairs_RA$pair, available_pairs_HC$pair))))
cat(sprintf("  - 仅HC有: %d\n", length(setdiff(available_pairs_HC$pair, available_pairs_RA$pair))))

# 创建完整的数据框
RADIAG_lr_pairs_complete <- RADIAG_lr_pairs %>%
  filter(pair %in% all_available_pairs) %>%
  mutate(
    available_in_RA = pair %in% available_pairs_RA$pair,
    available_in_HC  = pair %in% available_pairs_HC$pair,
    availability_status = case_when(
      available_in_RA & available_in_HC ~ "Both",
      available_in_RA & !available_in_HC ~ "RA_only",
      !available_in_RA & available_in_HC ~ "HC_only",
      TRUE ~ "Neither"
    )
  )

cat("\n可用性状态统计:\n")
print(table(RADIAG_lr_pairs_complete$availability_status))

## 6.2. 修正的通讯分析函数 ====================
# 增强的函数：处理缺失基因的情况
calculate_communication_scores_complete <- function(exp_matrix, celltypes, lr_pairs, sample_name) {
  results <- data.frame()
  celltype_list <- unique(celltypes)
  
  for(i in 1:nrow(lr_pairs)) {
    ligand <- lr_pairs$from[i]
    receptor <- lr_pairs$to[i]
    
    # 检查基因是否在表达矩阵中
    ligand_in_matrix <- ligand %in% rownames(exp_matrix)
    receptor_in_matrix <- receptor %in% rownames(exp_matrix)
    
    if(!ligand_in_matrix | !receptor_in_matrix) {
      # 如果基因缺失，记录0表达
      ligand_expression <- setNames(rep(0, length(celltype_list)), celltype_list)
      receptor_expression <- setNames(rep(0, length(celltype_list)), celltype_list)
      
      if(!ligand_in_matrix) cat(sprintf("  警告: %s中配体 %s 缺失\n", sample_name, ligand))
      if(!receptor_in_matrix) cat(sprintf("  警告: %s中受体 %s 缺失\n", sample_name, receptor))
    } else {
      # 计算每个细胞类型的平均表达
      ligand_expression <- sapply(celltype_list, function(ct) {
        ct_cells <- which(celltypes == ct)
        if(length(ct_cells) > 0) {
          mean(exp_matrix[ligand, ct_cells])
        } else {
          0
        }
      })
      
      receptor_expression <- sapply(celltype_list, function(ct) {
        ct_cells <- which(celltypes == ct)
        if(length(ct_cells) > 0) {
          mean(exp_matrix[receptor, ct_cells])
        } else {
          0
        }
      })
      
      names(ligand_expression) <- celltype_list
      names(receptor_expression) <- celltype_list
    }
    
    # 生成所有可能的细胞组合
    for(sender in celltype_list) {
      for(receiver in celltype_list) {
        ligand_exp <- ligand_expression[sender]
        receptor_exp <- receptor_expression[receiver]
        
        # 通讯得分
        comm_score <- ligand_exp * receptor_exp
        
        # 记录结果，即使得分为0
        results <- rbind(results, data.frame(
          sample = sample_name,
          ligand = ligand,
          receptor = receptor,
          sender_cell = sender,
          receiver_cell = receiver,
          ligand_exp = ligand_exp,
          receptor_exp = receptor_exp,
          communication_score = comm_score,
          ligand_available = ligand_in_matrix,
          receptor_available = receptor_in_matrix,
          pair = paste0(ligand, "->", receptor),
          pair_id = i,
          stringsAsFactors = FALSE
        ))
      }
    }
  }
  
  return(results)
}

## 6.3. 计算所有对的通讯得分 ====================
cat("\n=== 计算通讯得分 (包含所有对) = ==\n")

# RA
cat("计算 RA样本...\n")
RA_scores_complete <- calculate_communication_scores_complete(
  RA_info$matrix, RA_info$celltypes, 
  RADIAG_lr_pairs_complete, "RA"
)

# HC
cat("计算 HC 样本...\n")
HC_scores_complete <- calculate_communication_scores_complete(
  HC_info$matrix, HC_info$celltypes,
  RADIAG_lr_pairs_complete, "HC"
)

cat(sprintf("\nRA通讯数量: %d\n", nrow(RA_scores_complete)))
cat(sprintf("HC通讯数量: %d\n", nrow(HC_scores_complete)))

## 6.4. 分析疾病引起的特异变化 ====================
cat("\n=== 分析疾病引起的特异性变化 ===\n")

# 合并数据
all_scores_complete <- rbind(RA_scores_complete, HC_scores_complete)

# 关键分析：疾病特异性变化
communication_analysis <- all_scores_complete %>%
  group_by(ligand, receptor, sender_cell, receiver_cell, pair, pair_id) %>%
  summarise(
    # 基础表达值
    RA_score = communication_score[sample == "RA"],  
    HC_score = communication_score[sample == "HC"],  
    
    # 表达状态
    RA_ligand_avail = ligand_available[sample == "RA"],
    HC_ligand_avail = ligand_available[sample == "HC"],
    RA_receptor_avail = receptor_available[sample == "RA"],
    HC_receptor_avail = receptor_available[sample == "HC"],
    
    # 可用性变化
    ligand_avail_change = RA_ligand_avail - HC_ligand_avail,  # 1: 治疗后出现，-1: 治疗后消失
    receptor_avail_change = RA_receptor_avail - HC_receptor_avail,
    pair_avail_change = paste(HC_ligand_avail, HC_receptor_avail, "→", 
                              RA_ligand_avail, RA_receptor_avail),
    
    # 通讯得分变化
    score_change = RA_score - HC_score,  # AT - BT (治疗后 - 治疗前)
    score_fold_change = ifelse(HC_score > 0, RA_score / HC_score, 
                               ifelse(RA_score > 0, Inf, NA)),
    
    # 变化类型
    change_type = case_when(
      !HC_ligand_avail & RA_ligand_avail ~ "Ligand_appeared",
      HC_ligand_avail & !RA_ligand_avail ~ "Ligand_disappeared",
      !HC_receptor_avail & RA_receptor_avail ~ "Receptor_appeared",
      HC_receptor_avail & !RA_receptor_avail ~ "Receptor_disappeared",
      score_change > 0.1 ~ "Communication_increased",
      score_change < -0.1 ~ "Communication_decreased",
      TRUE ~ "Stable"
    ),
    
    # 疾病类型
    disease_sepcific = case_when(
      change_type %in% c("Ligand_appeared", "Receptor_appeared", "Communication_increased") ~ "Enhanced",
      change_type %in% c("Ligand_disappeared", "Receptor_disappeared", "Communication_decreased") ~ "Suppressed",
      TRUE ~ "Unaffected"
    ),
    
    .groups = "drop"
  )

## 6.5. 重要发现总结 ====================
cat("\n=== 疾病特异性变化总结 ===\n")

# 5.1 基因可用性变化
availability_changes <- communication_analysis %>%
  filter(ligand_avail_change != 0 | receptor_avail_change != 0) %>%
  select(ligand, receptor, pair, ligand_avail_change, receptor_avail_change, pair_avail_change) %>%
  distinct()

if(nrow(availability_changes) > 0) {
  cat("\n1. 基因可用性变化 (治疗后出现或消失):\n")
  print(availability_changes)
  
  # disease后新出现的基因
  new_after_disease <- availability_changes %>%
    filter(ligand_avail_change == 1 | receptor_avail_change == 1)
  
  cat(sprintf("\ndisease后新出现的基因: %d 个事件\n", nrow(new_after_disease)))
  if(nrow(new_after_disease) > 0) {
    print(new_after_disease)
  }
  
  # disease后消失的基因
  disappeared_after_disease <- availability_changes %>%
    filter(ligand_avail_change == -1 | receptor_avail_change == -1)
  
  cat(sprintf("\n disease后消失的基因: %d 个事件\n", nrow(disappeared_after_disease)))
  if(nrow(disappeared_after_disease) > 0) {
    print(disappeared_after_disease)
  }
}

# 5.2 通讯得分变化
cat("\n2. 通讯得分变化统计:\n")
change_stats <- communication_analysis %>%
  group_by(change_type) %>%
  summarise(
    n = n(),
    mean_score_change = mean(score_change, na.rm = TRUE),
    mean_abs_change = mean(abs(score_change), na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(-n)

print(change_stats)
# # A tibble: 3 × 4
# change_type                 n mean_score_change mean_abs_change
# <chr>                   <int>             <dbl>           <dbl>
#   1 Stable                   4054           0.00112         0.00546
# 2 Communication_increased    45           0.183           0.183  
# 3 Communication_decreased    41          -0.228           0.228  
# 5.3 disease specific 总结
cat("\n3. disease_stats类型分布:\n")
disease_stats <- communication_analysis %>%
  group_by(disease_sepcific) %>%
  summarise(
    n = n(),
    percentage = n() / nrow(communication_analysis) * 100,
    .groups = "drop"
  )

print(disease_stats)
# A tibble: 3 × 3
# disease_stats          n percentage
# <chr>            <int>      <dbl>
# 1 Enhanced            45      1.09 
# 2 Suppressed          41      0.990
# 3 Unaffected        4054     97.9  

## 6.6. 关键可视化 ====================
library(ggplot2)
library(dplyr)

# 6.1 治疗响应网络图
plot_disease_network <- function(analysis_data) {
  # 筛选显著响应
  significant_change <- analysis_data %>%
    filter(disease_sepcific != "Unaffected") %>%
    group_by(sender_cell, receiver_cell, disease_sepcific) %>%
    summarise(
      n_interactions = n(),
      mean_change = mean(score_change),
      .groups = "drop"
    )
  
  if(nrow(significant_change) == 0) {
    cat("没有显著的治疗响应\n")
    return(NULL)
  }
  
  ggplot(significant_change, 
         aes(x = sender_cell, y = receiver_cell, 
             size = n_interactions, color = disease_sepcific)) +
    geom_point(alpha = 0.7) +
    scale_size_continuous(range = c(3, 10), name = "Number of\nInteractions") +
    scale_color_manual(values = c("Enhanced" = "#E41A1C", 
                                  "Suppressed" = "#377EB8")) +
    labs(title = "Cell Communication in RA Disease",
         subtitle = "RA vs HC",
         x = "Sender Cell",
         y = "Receiver Cell",
         color = "Disease sepcific") +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "right"
    )
}

p_disease_network <- plot_disease_network(communication_analysis)
print(p_disease_network)
output_file <- file.path(output_dir, paste("p_disease_network_ra.pdf") )
ggsave(output_file, p_disease_network, width = 6, height = 5, dpi = 300)


# 6.2 变化最大的配体-受体对
top_changed_pairs <- communication_analysis %>%
  group_by(pair, disease_sepcific) %>%
  summarise(
    max_change = max(abs(score_change)),
    mean_change = mean(score_change),
    n_cell_pairs = n(),
    .groups = "drop"
  ) %>%
  filter(disease_sepcific != "Unaffected") %>%
  arrange(-abs(mean_change)) %>%
  head(15)

p_top_pairs <- ggplot(top_changed_pairs, 
                      aes(x = reorder(pair, mean_change), y = mean_change, 
                          fill = disease_sepcific)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  scale_fill_manual(values = c("Enhanced" = "#E69F00",     # #0072B2", "SNCA" = "#E69F00
                               "Suppressed" = "#0072B2")) + # "#2E86AB", "SNCA" = "#A23B72" 377EB8 blue E41A1C red
  labs(title = "Top 15 Most Affected Ligand-Receptor Pairs",
       subtitle = "Mean change in communication score in RA",
       x = "Ligand->Receptor Pair",
       y = "Mean Score Change (RA - HC)") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

print(p_top_pairs)
output_file <- file.path(output_dir, paste("p_top_pairs_ra.pdf") )
ggsave(output_file, p_top_pairs, width = 6, height = 5, dpi = 300)


# 6.2 变化最大的配体-受体对（包含细胞来源）
top_changed_pairs_detailed <- communication_analysis %>%
  group_by(pair, sender_cell, receiver_cell, disease_sepcific) %>%
  summarise(
    score_change = mean(score_change),  # 该细胞对的变化
    ligand_exp_change = mean(RA_score - HC_score),  # 配体表达变化
    receptor_exp_change = mean(RA_score - HC_score),  # 受体表达变化
    .groups = "drop"
  ) %>%
  filter(disease_sepcific != "Unaffected") %>%
  mutate(
    # 创建包含细胞来源的标签
    cell_pair_label = paste0(sender_cell, "→", receiver_cell),
    full_label = paste0(pair, "\n", sender_cell, " → ", receiver_cell),
    # 按变化绝对值排序
    abs_change = abs(score_change)
  ) %>%
  arrange(-abs_change) %>%
  head(20)  # 取变化最大的15个

if(nrow(top_changed_pairs_detailed) > 0) {
  # 版本1：分组条形图（按配体-受体对分组）
  p_top_pairs_v1 <- ggplot(top_changed_pairs_detailed, 
                           aes(x = reorder(full_label, score_change), 
                               y = score_change, 
                               fill = disease_sepcific)) +
    geom_bar(stat = "identity") +
    coord_flip() +
    scale_fill_manual(values = c("Enhanced" = "#E69F00",     # #0072B2", "SNCA" = "#E69F00
                                 "Suppressed" = "#0072B2"),
                      labels = c("Enhanced", "Suppressed"),
                      name = "Disease Sepcific") +
    labs(title = "Top 15 Most Affected Ligand-Receptor Pairs",
         subtitle = "Including cell source information (RA - HC)",
         x = "Ligand->Receptor Pair (Sender → Receiver)",
         y = "Mean Communication Score Change") +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
      plot.subtitle = element_text(hjust = 0.5, size = 10, color = "gray40"),
      axis.text.y = element_text(size = 10, lineheight = 1.1),
      axis.title = element_text(size = 11),
      legend.position = "bottom",
      panel.grid.major.y = element_blank(),
      panel.grid.minor.y = element_blank()
    ) +
    # 添加数值标签
    geom_text(aes(label = sprintf("%.3f", score_change),
                  hjust = ifelse(score_change > 0, -0.2, 1.2)),
              size = 3, color = "black") +
    # 调整y轴范围，为标签留空间
    scale_y_continuous(expand = expansion(mult = c(0.1, 0.2)))
  
  print(p_top_pairs_v1)
  output_file <- file.path(output_dir, paste("p_top_pairs_v1.pdf") )
  ggsave(output_file, p_top_pairs_v1, width = 9, height = 7, dpi = 300)
  
  # 版本2：点图（更清晰的展示）
  p_top_pairs_v2 <- ggplot(top_changed_pairs_detailed, 
                           aes(x = reorder(pair, score_change), 
                               y = score_change,
                               color = disease_sepcific,
                               shape = sender_cell)) +
    geom_point(aes(size = abs_change), alpha = 0.8) +
    geom_segment(aes(xend = reorder(pair, score_change), 
                     yend = 0, 
                     color = disease_sepcific),
                 alpha = 0.5) +
    facet_wrap(~ receiver_cell, scales = "free_y", ncol = 2) +
    coord_flip() +
    scale_color_manual(values = c("Enhanced" = "#E41A1C", 
                                  "Suppressed" = "#377EB8"),
                       name = "Response") +
    scale_size_continuous(range = c(3, 8), name = "Change Magnitude") +
    scale_shape_discrete(name = "Sender Cell") +
    labs(title = "Top Affected Ligand-Receptor Pairs by Cell Type",
         subtitle = "Colored by Disease specific, shaped by sender cell",
         x = "Ligand->Receptor Pair",
         y = "Score Change (RA - HC)") +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      strip.text = element_text(face = "bold"),
      legend.box = "vertical",
      legend.spacing.y = unit(0.2, "cm")
    ) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50")
  
  print(p_top_pairs_v2)
  output_file <- file.path(output_dir, paste("p_top_pairs_v2.pdf") )
  ggsave(output_file, p_top_pairs_v2, width = 8, height = 5, dpi = 300)
  
  # 版本3：热图形式（如果细胞类型不多）
  if(length(unique(top_changed_pairs_detailed$cell_pair_label)) <= 30) {
    p_top_pairs_v3 <- ggplot(top_changed_pairs_detailed, 
                             aes(x = pair, y = cell_pair_label, 
                                 fill = score_change)) +
      geom_tile(color = "white") +
      scale_fill_gradient2(low = "#377EB8", mid = "white", high = "#E41A1C",
                           midpoint = 0, 
                           name = "Score Change\n(RA - HC)") +
      geom_text(aes(label = sprintf("%.3f", score_change)), 
                size = 3, color = "black") +
      labs(title = "Heatmap of Communication Changes",
           subtitle = "Cell-specific ligand-receptor interactions",
           x = "Ligand->Receptor Pair",
           y = "Sender → Receiver Cell Pair") +
      theme_minimal() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5, face = "bold")
      )
    
    print(p_top_pairs_v3)
    output_file <- file.path(output_dir, paste("p_top_pairs_v3.pdf") )
    ggsave(output_file, p_top_pairs_v3, width = 6, height = 4, dpi = 300)
  }
  
  # 版本4：表格形式输出（便于查看详细数据）
  cat("\n=== 详细变化数据表格 ===\n")
  print_table <- top_changed_pairs_detailed %>%
    select(pair, sender_cell, receiver_cell, score_change, disease_sepcific) %>%
    arrange(-abs(score_change)) %>%
    mutate(
      score_change = round(score_change, 4),
      direction = ifelse(score_change > 0, "↑", "↓"),
      cell_pathway = paste0(sender_cell, " (", str_extract(pair, "^[^-]+"), ") → ", 
                            receiver_cell, " (", str_extract(pair, "[^-]+$"), ")")
    ) %>%
    select(cell_pathway, pair, score_change, direction, disease_sepcific)
  
  print(print_table)
  
  # 版本5：分组汇总（按细胞对）
  cat("\n=== 按细胞对汇总 ===\n")
  cell_pair_summary <- top_changed_pairs_detailed %>%
    group_by(sender_cell, receiver_cell) %>%
    summarise(
      n_pairs = n(),
      mean_change = mean(score_change),
      max_change = max(score_change),
      min_change = min(score_change),
      predominant_response = ifelse(mean_change > 0, "Enhanced", "Suppressed"),
      .groups = "drop"
    ) %>%
    arrange(-abs(mean_change))
  
  print(cell_pair_summary)
  
  # 可视化细胞对汇总
  p_cell_pairs <- ggplot(cell_pair_summary, 
                         aes(x = reorder(paste0(sender_cell, "→", receiver_cell), mean_change), 
                             y = mean_change,
                             fill = predominant_response)) +
    geom_bar(stat = "identity") +
    coord_flip() +
    scale_fill_manual(values = c("Enhanced" = "#E69F00",     # #0072B2", "SNCA" = "#E69F00
                                 "Suppressed" = "#0072B2")) +
    labs(title = "Most Affected Cell-Cell Communications",
         subtitle = "Average change across all ligand-receptor pairs",
         x = "Sender → Receiver Cell Pair",
         y = "Mean Communication Score Change (RA - HC)") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  
  print(p_cell_pairs)
  output_file <- file.path(output_dir, paste("p_cell_pairs.pdf") )
  ggsave(output_file, p_cell_pairs, width = 6, height = 4, dpi = 300)
}

#  6.3 热图
# 计算RA - HC的通讯得分变化
calculate_score_changes <- function(RA_scores, HC_scores, selected_pairs) {
  # 说明：
  # - 输入 RA_scores / HC_scores 需要至少包含列：
  #   sender_cell, receiver_cell, pair, communication_score
  # - 这里对每个 pair×sender×receiver 求平均得分，再计算 RA - HC 的变化
  RA_filtered <- RA_scores %>%
    filter(pair %in% selected_pairs) %>%
    group_by(sender_cell, receiver_cell, pair) %>%
    summarise(RA_score = mean(communication_score, na.rm = TRUE), .groups = "drop")
  
  HC_filtered <- HC_scores %>%
    filter(pair %in% selected_pairs) %>%
    group_by(sender_cell, receiver_cell, pair) %>%
    summarise(HC_score = mean(communication_score, na.rm = TRUE), .groups = "drop")
  
  # 合并并计算变化
  change_data <- full_join(RA_filtered, HC_filtered, 
                           by = c("sender_cell", "receiver_cell", "pair")) %>%
    mutate(
      RA_score = tidyr::replace_na(RA_score, 0),
      HC_score = tidyr::replace_na(HC_score, 0),
      score_change = RA_score - HC_score,  # RA - HC
      abs_change = abs(score_change),
      change_direction = ifelse(score_change > 0, "Increased", 
                                ifelse(score_change < 0, "Decreased", "No change"))
    )
  
  return(change_data)
}

# 创建变化热图函数
plot_change_heatmap <- function(change_data, title_suffix = "") {
  ggplot(change_data, aes(x = receiver_cell, y = sender_cell, fill = score_change)) +
    geom_tile(color = "white", size = 0.5) +
    facet_wrap(~ pair, scales = "free", ncol = 4) +
    scale_fill_gradient2(
      low = "#377EB8",    # 蓝色：减少
      mid = "white",      # 白色：无变化
      high = "#E41A1C",   # 红色：增加
      midpoint = 0,
      name = "Score Change\n(RA - HC)",
      limits = {
        mm <- max(abs(change_data$score_change), na.rm = TRUE)
        c(-mm, mm)
      }
    ) +
    # geom_text(aes(label = sprintf("%.2f", score_change)),
    #           size = 2.8, color = "black", fontface = "bold") +
    labs(
      title = paste("Communication Score Changes", title_suffix),
      subtitle = "RA vs HC ",
      x = "Receiver Cell", 
      y = "Sender Cell"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
      axis.text.y = element_text(size = 9),
      strip.text = element_text(size = 9, face = "bold", margin = margin(b = 5)),
      strip.background = element_rect(fill = "#F0F0F0", color = NA),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
      plot.subtitle = element_text(hjust = 0.5, size = 10, color = "gray40"),
      panel.spacing = unit(1, "lines"),
      legend.position = "right",
      legend.key.height = unit(1.2, "cm")
    )
}
# 计算变化数据并绘图
# NOTE: 本段需要先准备 RA_scores / HC_scores / key_pairs
if (!exists("RA_scores_complete") || !exists("HC_scores_complete")) {
  stop("Missing RA_scores_complete / HC_scores_complete. Please run the score calculation section (6.3) first.")
}
RA_scores <- RA_scores_complete
HC_scores <- HC_scores_complete

# key_pairs: 默认优先用变化最大的pair列表；若不存在则回退到全部pair
if (exists("top_changed_pairs_detailed") &&
    is.data.frame(top_changed_pairs_detailed) &&
    nrow(top_changed_pairs_detailed) > 0 &&
    "pair" %in% colnames(top_changed_pairs_detailed)) {
  key_pairs <- unique(top_changed_pairs_detailed$pair)
} else if (exists("top_changed_pairs") &&
           is.data.frame(top_changed_pairs) &&
           nrow(top_changed_pairs) > 0 &&
           "pair" %in% colnames(top_changed_pairs)) {
  key_pairs <- unique(top_changed_pairs$pair)
} else if (exists("RADIAG_lr_pairs_complete") &&
           is.data.frame(RADIAG_lr_pairs_complete) &&
           "pair" %in% colnames(RADIAG_lr_pairs_complete)) {
  key_pairs <- unique(RADIAG_lr_pairs_complete$pair)
} else {
  stop("Cannot determine key_pairs: no candidate object contains a 'pair' column.")
}

change_data <- calculate_score_changes(RA_scores, HC_scores, key_pairs)
p_change_heatmap <- plot_change_heatmap(change_data)
print(p_change_heatmap)
output_file <- file.path(output_dir, paste("p_change_heatmap_ra.pdf") )
ggsave(output_file, p_change_heatmap, width = 10, height = 5, dpi = 300)

# 汇总所有配体-受体对的变化
plot_summary_heatmap <- function(change_data) {
  # 汇总所有对的平均变化
  summary_data <- change_data %>%
    group_by(sender_cell, receiver_cell) %>%
    summarise(
      mean_change = mean(score_change, na.rm = TRUE),
      median_change = median(score_change, na.rm = TRUE),
      n_pairs = n(),
      percent_increased = mean(score_change > 0) * 100,
      .groups = "drop"
    )
  
  # 确定颜色范围
  max_abs <- max(abs(summary_data$mean_change), na.rm = TRUE)
  
  ggplot(summary_data, aes(x = receiver_cell, y = sender_cell, fill = mean_change)) +
    geom_tile(color = "white", size = 1) +
    scale_fill_gradient2(
      low = "#377EB8",
      mid = "white",
      high = "#E41A1C",
      midpoint = 0,
      name = "Mean Δ Score\n(RA - HC)",
      limits = c(-max_abs, max_abs)
    ) +
    geom_text(aes(label = sprintf("%.2f\n(n=%d)", mean_change, n_pairs)),
              size = 3.5, color = "black") +
    labs(
      title = "Average Communication Changes (RA vs HC)",
      subtitle = "Mean change across selected ligand–receptor pairs",
      x = "Receiver Cell Type", 
      y = "Sender Cell Type"
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 11, face = "bold"),
      axis.text.y = element_text(size = 11, face = "bold"),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
      plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray40"),
      panel.grid = element_blank(),
      legend.position = "right",
      legend.key.height = unit(2, "cm")
    )
}
p_summary <- plot_summary_heatmap(change_data)
print(p_summary)
output_file <- file.path(output_dir, paste("p_summary_ra.pdf") )
ggsave(output_file, p_summary, width = 9, height = 6, dpi = 300)


## 6.8. 结果导出 ====================
output_detailed_results <- function() {
  output_dir <- "RADIAG_analysis"
  if(!dir.exists(output_dir)) dir.create(output_dir)
  
  # 保存所有数据
  write.csv(RA_scores_complete, 
            file.path(output_dir, "RA_scores.csv"), 
            row.names = FALSE)
  write.csv(HC_scores_complete, 
            file.path(output_dir, "HC_scores.csv"), 
            row.names = FALSE)
  write.csv(communication_analysis, 
            file.path(output_dir, "RA_analysis.csv"), 
            row.names = FALSE)
  write.csv(availability_changes, 
            file.path(output_dir, "gene_availability_changes.csv"), 
            row.names = FALSE)
  
  # 保存摘要
  sink(file.path(output_dir, "analysis_summary.txt"))
  generate_detailed_report()
  sink()
  
  cat(sprintf("\n所有结果已保存到: %s/\n", output_dir))
}

output_detailed_results()






#--------
cat("细胞通讯网络构建完成！\n")
save(seurat_hc,seurat_ra,cellchat_hc,cellchat_ra, 
     file =  paste(output_dir,"step4_cellchat_ra_vs_hc.Rdata"  ) )
