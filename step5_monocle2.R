library(Seurat)
library(monocle)
library(dplyr)
library(ggplot2)
library(patchwork)
library(ggsci)
library(viridis)
library(Matrix)
library(caret)
suppressPackageStartupMessages(library(igraph))

## -------- 兼容补丁：Monocle2 旧版调用 igraph::dfs(neimode=...) --------
# igraph >= 1.3.0 起 neimode 被弃用并最终移除，Monocle2 仍可能在内部使用旧参数名。
# 这里在运行前把 igraph::dfs 包一层：接收 neimode，并映射到 mode。
try({
  ns <- asNamespace("igraph")
  dfs_fun <- get("dfs", envir = ns)
  dfs_formals <- names(formals(dfs_fun))
  
  # 防止重复打补丁（同一 R session 多次 source 会导致递归 -> stack overflow）
  already_patched <- exists(".__dfs_patched__", envir = ns, inherits = FALSE) &&
    isTRUE(get(".__dfs_patched__", envir = ns, inherits = FALSE))
  
  # 在新版本 igraph 中，dfs() 通常有 mode 参数；旧参数 neimode 可能 defunct/缺失
  if ("mode" %in% dfs_formals && !already_patched) {
    message("Apply igraph::dfs compatibility shim for Monocle2 (neimode -> mode).")
    
    # 只保存一次“原始 dfs”
    if (!exists(".__dfs_orig__", envir = ns, inherits = FALSE)) {
      assign(".__dfs_orig__", dfs_fun, envir = ns)
    }
    
    .dfs_compat <- function(graph, root, neimode = NULL, mode = NULL, ...) {
      if (!is.null(neimode) && is.null(mode)) mode <- neimode
      orig <- get(".__dfs_orig__", envir = asNamespace("igraph"), inherits = FALSE)
      orig(graph = graph, root = root, mode = mode, ...)
    }
    
    unlockBinding("dfs", ns)
    assign("dfs", .dfs_compat, envir = ns)
    assign(".__dfs_patched__", TRUE, envir = ns)
    lockBinding("dfs", ns)
  } else if (already_patched) {
    message("Skip dfs shim: already patched in this R session.")
  } else {
    message("Skip dfs shim: igraph::dfs has no `mode` formal (unexpected for this error).")
  }
}, silent = TRUE)

set.seed(123)

outdir <- "path to/03_result/07_monocle/model_features_pseudotime/"
if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

## -------- 全局绘图风格（尽量“发表级别”：简洁、统一配色）--------
theme_set(theme_classic(base_size = 12))
COL_GROUP <- c("HC" = "#4DBBD5", "RA" = "#E64B35") # 如果你的 group 不是 HC/RA，请在这里改名/改色
SAFE_COLS <- function(x, fallback = NULL) {
  # ensure named color vector contains all levels in x
  lv <- sort(unique(as.character(x)))
  if (is.null(fallback)) {
    pal <- ggsci::pal_nejm("default")(max(3, length(lv)))
    fallback <- stats::setNames(pal[seq_along(lv)], lv)
  }
  out <- fallback
  miss <- setdiff(lv, names(out))
  if (length(miss) > 0) {
    pal <- ggsci::pal_nejm("default")(max(3, length(miss)))
    out <- c(out, stats::setNames(pal[seq_along(miss)], miss))
  }
  out
}

## -------- 基因集：top20 + RADIAG --------
PLOT_GENESETS <- c("top20", "RADIAG")  # 可选：c("top20") / c("RADIAG") / 둘다
GENESET_TOP_N <- 20                    # RADIAG 很大：默认只挑拟时序关联最强的前 N 个展示

## -------- subtype 聚类控制 --------
# 思路：给每条线一个目标簇数范围；在一组候选 resolution 里找第一个落在范围内的。
RES_GRID <- c(0.2, 0.4, 0.6, 0.8, 1.0)
TARGET_NCLUST <- list(
  Macrophages = c(3, 8),
  Tcells = c(3, 8),
  Vascular = c(3, 8),
  Fibroblasts = c(3, 8)
)

## -------- Part 0: 用 bulk GlmBoost 给 scRNA pseudo-bulk 打分（p(RA)）--------
# 最终模型
MODEL_RDS <- "../../03-model/output/diagnosis_synovial_RA_vs_Normal/best_model_refit_GlmBoost.rds"

# 训练时用的 bulk 表达与元数据（和 diagnosis_synovial_ml.R 一致）
BULK_META_PATH <- "../../03-model/output/03-synovial_diagnosis_meta.csv"
BULK_RDATA_PATH <- "../../03-model/output/03-final-combat-prognosis.Rdata"
# 训练集 GSE（和 diagnosis_synovial_ml.R 一致）
TRAIN_GSE <- c("GSE89408", "GSE55235", "GSE55457")

align_to_preprocess <- function(x_df, pp) {
  x_df <- as.data.frame(x_df)
  cols <- names(pp$mean)
  miss <- setdiff(cols, colnames(x_df))
  if (length(miss) > 0) {
    for (m in miss) x_df[[m]] <- pp$mean[[m]]
  }
  x_df <- x_df[, cols, drop = FALSE]
  x_df
}

read_meta_csv <- function(path) {
  if (!file.exists(path)) stop("找不到 bulk meta：", path)
  meta <- read.csv(path, check.names = FALSE)
  need <- c("sample_id", "gse", "diagnosis")
  miss <- setdiff(need, colnames(meta))
  if (length(miss) > 0) stop("bulk meta 缺少列：", paste(miss, collapse = ", "))
  meta$sample_id <- as.character(meta$sample_id)
  meta$gse <- as.character(meta$gse)
  meta$diagnosis <- as.character(meta$diagnosis)
  meta
}

pseudobulk_logcpm <- function(seu_obj, sample_col = "orig.ident") {
  if (!sample_col %in% colnames(seu_obj@meta.data)) stop("scRNA meta.data 没有列：", sample_col)
  DefaultAssay(seu_obj) <- "RNA"
  counts <- GetAssayData(seu_obj, slot = "counts")
  samp <- as.character(seu_obj@meta.data[[sample_col]])
  us <- sort(unique(samp))
  # 按样本求和
  pb_counts <- vapply(
    us,
    function(s) Matrix::rowSums(counts[, samp == s, drop = FALSE]),
    FUN.VALUE = numeric(nrow(counts))
  )
  rownames(pb_counts) <- rownames(counts)
  colnames(pb_counts) <- us
  
  lib <- colSums(pb_counts)
  lib[lib == 0] <- 1
  cpm <- t(t(pb_counts) / lib * 1e6)
  log2(cpm + 1)
}

message("=== Load bulk model + rebuild training preprocess (pp/keep/features) ===")
if (!file.exists(MODEL_RDS)) stop("找不到模型：", MODEL_RDS)
best_model <- readRDS(MODEL_RDS)

bulk_meta <- read_meta_csv(BULK_META_PATH)
bulk_meta <- bulk_meta %>% dplyr::filter(gse %in% c(TRAIN_GSE), diagnosis %in% c("RA", "Normal"))
if (nrow(bulk_meta) == 0) stop("bulk_meta 过滤后为空（检查 TRAIN_GSE / diagnosis）")

if (!file.exists(BULK_RDATA_PATH)) stop("找不到 bulk 表达 Rdata：", BULK_RDATA_PATH)
load(BULK_RDATA_PATH) # expect combat_ex_prognosis
if (!exists("combat_ex_prognosis")) stop("bulk Rdata 里找不到对象 combat_ex_prognosis")
bulk_expr <- as.matrix(combat_ex_prognosis)

bulk_meta <- bulk_meta %>% dplyr::filter(sample_id %in% colnames(bulk_expr))
if (nrow(bulk_meta) == 0) stop("bulk meta sample_id 与 bulk_expr colnames 无交集")

X_tr_raw <- as.data.frame(t(bulk_expr[, bulk_meta$sample_id, drop = FALSE]))
pp <- caret::preProcess(X_tr_raw, method = c("center", "scale"))
X_tr <- predict(pp, X_tr_raw)

expr_prop_all <- vapply(X_tr, function(v) mean(v != 0), numeric(1))
keep <- expr_prop_all >= 0.1

# 使用 bulk 训练输出的 selected_features.csv（避免重跑特征选择）
SEL_FEAT_CSV <- "../../03-model/output/diagnosis_synovial_RA_vs_Normal/k_sweep/k_sweep_ranked_features_ENET_ENET_ABSCOEF.csv"
if (!file.exists(SEL_FEAT_CSV)) stop("找不到：", SEL_FEAT_CSV)
features <- read.csv(SEL_FEAT_CSV, check.names = FALSE)$Feature
features <- as.character(features)
features <- intersect(features, colnames(X_tr)[keep])
if (length(features) < 5) stop("可用 features 太少（<5），检查 selected_features 与 pp/keep 是否匹配")

message("=== Load scRNA and compute p(RA) on scRNA pseudo-bulk (orig.ident) ===")
seu <- readRDS("03_results/02_cell_annotation/step2_combined_seurat.rds")

if (!"orig.ident" %in% colnames(seu@meta.data)) stop("scRNA meta.data 没有 orig.ident 列（样本ID）")
pb_logcpm <- pseudobulk_logcpm(seu, sample_col = "orig.ident")
pb_raw <- as.data.frame(t(pb_logcpm)) # samples x genes
pb_aligned <- align_to_preprocess(pb_raw, pp)
pb_scaled <- predict(pp, pb_aligned)
pb_scaled <- pb_scaled[, keep, drop = FALSE]
pb_scaled <- pb_scaled[, features, drop = FALSE]

prob_pb <- predict(best_model, newdata = pb_scaled, type = "prob")
if (!("RA" %in% colnames(prob_pb))) stop("模型概率输出里没有 'RA' 列：", paste(colnames(prob_pb), collapse = ", "))
pRA_by_sample <- setNames(as.numeric(prob_pb[, "RA"]), rownames(prob_pb))
write.csv(
  data.frame(sample_id = names(pRA_by_sample), pRA = as.numeric(pRA_by_sample)),
  file = file.path(outdir, "scRNA_pseudobulk_pred_pRA.csv"),
  row.names = FALSE
)

# 写回每个细胞（注意：Seurat 写 meta.data 会用 names 对齐细胞名）
pRA_cell <- as.numeric(pRA_by_sample[as.character(seu$orig.ident)])
names(pRA_cell) <- colnames(seu)
seu$pRA_bulkModel <- pRA_cell

# 统一 celltype 列
celltype_col <- if ("celltype_manual" %in% colnames(seu@meta.data)) "celltype_manual" else "celltype"
seu$celltype <- seu@meta.data[[celltype_col]]
Idents(seu) <- seu$celltype

# 顶层分组列（RA/HC）
if (!"group" %in% colnames(seu@meta.data)) stop("meta.data 中没有 group 列")

# top20 模型特征基因
top20 <- c(
  "AQP9","TAF15","USP9X","CD46","EPRS","CNOT1","RAP2C","TFAP4","MZF1","PTPRH",
  "TRAM1","STK38","CXCL5","PGAM1","NBN","CD47","TMF1","MYOF","POU2AF1","ADAMDEC1"
)
top20_use <- intersect(top20, rownames(seu))

RADIAG_genes <- c(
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


if (length(top20_use) == 0) stop("top20 基因在对象中一个都找不到（检查基因命名）")

# -------- Part A: Proliferating 回填到来源谱系（可选，但强烈建议） --------

pick_level <- function(obj, candidates) {
  lv <- levels(Idents(obj))
  hit <- candidates[candidates %in% lv]
  if (length(hit) == 0) return(NA_character_)
  hit[[1]]
}

lvl_pro <- pick_level(seu, c("Proliferating", "Cycling", "Proliferation"))

seu$celltype_refined <- seu$celltype
if (!is.na(lvl_pro)) {
  pro <- subset(seu, idents = lvl_pro)
  
  # 4 个来源谱系 marker（可按数据再调整）
  lineage_markers <- list(
    T = c("CD3D","CD3E","TRAC","IL7R","LTB"),
    Myeloid = c("LYZ","LST1","TYROBP","S100A8","S100A9"),
    Mesenchymal = c("COL1A1","DCN","LUM","PDGFRA","COL3A1"),
    Endothelial = c("PECAM1","VWF","KDR","CDH5")
  )
  
  # 评分
  pro <- AddModuleScore(
    pro,
    features = lineage_markers,
    name = c("T","Myeloid","Mesenchymal","Endothelial")
  )
  score_cols <- grep("^(T|Myeloid|Mesenchymal|Endothelial)\\d+$", colnames(pro@meta.data), value = TRUE)
  pro$proli_lineage <- apply(pro@meta.data[, score_cols, drop = FALSE], 1, function(x) {
    sub("\\d+$", "", names(x)[which.max(x)])
  })
  pro$celltype_refined <- paste0("Prolif_", pro$proli_lineage)
  
  seu$celltype_refined[colnames(pro)] <- pro$celltype_refined
}

# -------- Part B: Monocle2 通用函数 --------

choose_resolution_by_target <- function(seu_obj, res_grid, target_range) {
  # Return first resolution that yields n_clusters within [min,max]
  # If none matches, return the closest one.
  if (is.null(target_range) || length(target_range) != 2) return(res_grid[[1]])
  lo <- min(target_range); hi <- max(target_range)
  counts <- c()
  for (r in res_grid) {
    tmp <- tryCatch({
      FindClusters(seu_obj, resolution = r, verbose = FALSE)
    }, error = function(e) NULL)
    if (is.null(tmp)) {
      counts <- c(counts, NA_integer_)
      next
    }
    k <- length(unique(tmp$seurat_clusters))
    counts <- c(counts, k)
    if (!is.na(k) && k >= lo && k <= hi) {
      message("Pick resolution=", r, " => n_clusters=", k, " within [", lo, ",", hi, "]")
      return(r)
    }
  }
  # fallback: choose closest to midpoint
  mid <- (lo + hi) / 2
  ok <- which(is.finite(counts))
  if (length(ok) == 0) return(res_grid[[1]])
  best_i <- ok[which.min(abs(counts[ok] - mid))]
  message("No resolution hits target; pick closest: resolution=", res_grid[[best_i]], " (n_clusters=", counts[best_i], ", target~", mid, ")")
  res_grid[[best_i]]
}

run_monocle2 <- function(seu_sub,
                         subtype_col = "subtype",
                         group_col = "group",
                         cores = 1) {
  DefaultAssay(seu_sub) <- "RNA"
  
  ct <- seu_sub@assays$RNA$counts
  fd <- new("AnnotatedDataFrame", data = data.frame(gene_short_name = rownames(ct), row.names = rownames(ct)))
  pd <- new("AnnotatedDataFrame", data = seu_sub@meta.data)
  
  cds <- newCellDataSet(
    ct,
    phenoData = pd,
    featureData = fd,
    expressionFamily = negbinomial.size(),
    lowerDetectionLimit = 1
  )
  
  cds <- estimateSizeFactors(cds)
  cds <- estimateDispersions(cds)
  
  # ordering genes：优先用 subtype（控制 group），否则用 dispersion
  if (!subtype_col %in% colnames(pData(cds))) {
    subtype_ok <- FALSE
  } else {
    subtype_ok <- length(unique(pData(cds)[[subtype_col]])) >= 2
  }
  
  if (subtype_ok) {
    fm <- paste0("~ ", subtype_col, " + ", group_col)
    rm <- paste0("~ ", group_col)
    diff_res <- differentialGeneTest(
      cds,
      fullModelFormulaStr = fm,
      reducedModelFormulaStr = rm,
      cores = cores
    )
    ordering_genes <- rownames(subset(diff_res, qval < 0.01))
  } else {
    disp <- dispersionTable(cds)
    ordering_genes <- with(disp, gene_id[mean_expression >= 0.1 & dispersion_empirical >= dispersion_fit])
  }
  
  cds <- setOrderingFilter(cds, ordering_genes)
  cds <- reduceDimension(cds, residualModelFormulaStr = paste0("~", group_col))
  cds <- orderCells(cds)
  
  cds
}

style_traj <- function(p, title = NULL, legend_pos = "none") {
  p + ggtitle(title) +
    theme_void(base_size = 11) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
      legend.position = legend_pos
    )
}

inset_legend_theme <- function(pos = c(0.98, 0.05)) {
  theme(
    legend.position = pos,                 # 右下角（图内）
    legend.justification = c(1, 0),
    legend.background = element_rect(fill = scales::alpha("white", 0.72), color = NA),
    legend.key = element_rect(fill = "transparent", color = NA),
    legend.margin = margin(2, 2, 2, 2),
    legend.title = element_text(face = "bold", size = 7),
    legend.text = element_text(size = 6.2),
    legend.spacing.y = unit(0.02, "cm"),
    legend.spacing.x = unit(0.05, "cm")
  )
}

inset_legend_discrete <- function(p, ncol = 1, pos = c(0.98, 0.05)) {
  p +
    guides(
      colour = guide_legend(ncol = ncol, byrow = TRUE, override.aes = list(alpha = 1, size = 2.0)),
      color  = guide_legend(ncol = ncol, byrow = TRUE, override.aes = list(alpha = 1, size = 2.0)),
      fill   = guide_legend(ncol = ncol, byrow = TRUE, override.aes = list(alpha = 1, size = 2.0))
    ) +
    inset_legend_theme(pos = pos)
}

inset_legend_continuous <- function(p, pos = c(0.98, 0.05)) {
  p +
    guides(
      colour = guide_colorbar(
        title.position = "top",
        title.hjust = 0.5,
        barheight = unit(1.4, "cm"),
        barwidth = unit(0.20, "cm"),
        ticks = FALSE
      ),
      color = guide_colorbar(
        title.position = "top",
        title.hjust = 0.5,
        barheight = unit(1.4, "cm"),
        barwidth = unit(0.20, "cm"),
        ticks = FALSE
      )
    ) +
    inset_legend_theme(pos = pos)
}

add_diff_arrow <- function(p, cds,
                           q_start = 0.05,
                           q_end = 0.95,
                           smooth_n = 80,
                           arrow_color = "grey15",
                           arrow_size = 0.8,
                           arrow_alpha = 0.9) {
  # 沿 Monocle2 的 MST/分支走向画箭头：
  # - 选取拟时序低分位(q_start)附近细胞作为起点，高分位(q_end)附近细胞作为终点
  # - 在 minSpanningTree 上取最短路径
  # - 对路径坐标做样条平滑，画一条更“沿分支”的弧线箭头
  tryCatch({
    pt <- pData(cds)$Pseudotime
    if (is.null(pt)) return(p)
    ok <- is.finite(pt)
    if (sum(ok) < 20) return(p)
    
    rd <- tryCatch(reducedDimS(cds), error = function(e) NULL)
    if (is.null(rd) || nrow(rd) < 2) return(p)
    coords <- t(rd[1:2, , drop = FALSE])
    coords <- as.data.frame(coords)
    colnames(coords) <- c("x", "y")
    coords$cell_id <- rownames(coords)
    coords$Pseudotime <- pt
    coords <- coords[ok & is.finite(coords$x) & is.finite(coords$y), , drop = FALSE]
    if (nrow(coords) < 20) return(p)
    
    q_lo <- stats::quantile(coords$Pseudotime, q_start, na.rm = TRUE)
    q_hi <- stats::quantile(coords$Pseudotime, q_end, na.rm = TRUE)
    st_id <- coords$cell_id[which.min(abs(coords$Pseudotime - q_lo))]
    ed_id <- coords$cell_id[which.min(abs(coords$Pseudotime - q_hi))]
    if (!is.character(st_id) || !is.character(ed_id)) return(p)
    
    mst <- tryCatch(monocle::minSpanningTree(cds), error = function(e) NULL)
    if (is.null(mst)) return(p)
    if (!igraph::is_igraph(mst)) return(p)
    if (!(st_id %in% igraph::V(mst)$name) || !(ed_id %in% igraph::V(mst)$name)) return(p)
    
    sp <- igraph::shortest_paths(mst, from = st_id, to = ed_id, output = "vpath")$vpath
    if (length(sp) == 0) return(p)
    path_ids <- igraph::as_ids(sp[[1]])
    path_df <- coords[match(path_ids, coords$cell_id), c("x", "y"), drop = FALSE]
    path_df <- path_df[stats::complete.cases(path_df), , drop = FALSE]
    if (nrow(path_df) < 4) return(p)
    
    t_idx <- seq_len(nrow(path_df))
    xs <- stats::spline(t_idx, path_df$x, n = smooth_n)$y
    ys <- stats::spline(t_idx, path_df$y, n = smooth_n)$y
    curve_df <- data.frame(x = xs, y = ys)
    
    # 用一条平滑路径 + 箭头（放在末端），视觉上更贴合分支走向
    p + geom_path(
      data = curve_df,
      aes(x = x, y = y),
      inherit.aes = FALSE,
      linewidth = arrow_size,
      alpha = arrow_alpha,
      color = arrow_color,
      lineend = "round",
      arrow = grid::arrow(length = grid::unit(0.18, "inches"), type = "closed")
    )
  }, error = function(e) p)
}

pick_top_genes_by_pseudotime <- function(cds, genes, top_n = 20, cores = 1) {
  genes <- intersect(as.character(genes), rownames(cds))
  if (length(genes) == 0) return(character(0))
  res <- tryCatch(
    differentialGeneTest(
      cds[genes, ],
      fullModelFormulaStr = "~ splines::ns(Pseudotime, df=3)",
      cores = cores
    ),
    error = function(e) NULL
  )
  if (is.null(res) || !("qval" %in% colnames(res))) {
    expr <- Matrix::rowMeans(exprs(cds[genes, ]))
    return(names(sort(expr, decreasing = TRUE))[1:min(top_n, length(expr))])
  }
  res <- res[order(res$qval, res$pval), , drop = FALSE]
  rownames(res)[1:min(top_n, nrow(res))]
}

make_basic_plots <- function(cds, tag) {
  # 轨迹 5 合 1：改成一排 5 张（便于后续拼不同细胞类型）
  # 图例：每个小图右下角内嵌半透明图例（最省空间、最好看）
  pdf(file = file.path(outdir, paste0(tag, "_trajectory_5in1_row.pdf")), width = 18, height = 2.5)
  p1 <- style_traj(plot_cell_trajectory(cds, color_by = "Pseudotime") + scale_color_viridis_c(), "Pseudotime", legend_pos = "none")
  p1 <- add_diff_arrow(p1, cds)
  p1 <- inset_legend_continuous(p1)
  
  p2 <- style_traj(plot_cell_trajectory(cds, color_by = "State") + scale_color_nejm(), "State", legend_pos = "none")
  p2 <- inset_legend_discrete(p2, ncol = 1)
  p_pra <- if ("pRA_bulkModel" %in% colnames(pData(cds))) {
    style_traj(plot_cell_trajectory(cds, color_by = "pRA_bulkModel") + scale_color_viridis_c(), "p(RA) from bulk", legend_pos = "none")
  } else {
    style_traj(plot_cell_trajectory(cds, color_by = "group") + scale_color_manual(values = SAFE_COLS(pData(cds)$group, COL_GROUP)), "Group", legend_pos = "none")
  }
  if ("pRA_bulkModel" %in% colnames(pData(cds))) {
    p_pra <- inset_legend_continuous(p_pra)
  } else {
    p_pra <- inset_legend_discrete(p_pra, ncol = 1)
  }
  
  p3 <- style_traj(plot_cell_trajectory(cds, color_by = "group") + scale_color_manual(values = SAFE_COLS(pData(cds)$group, COL_GROUP)), "Group", legend_pos = "none")
  p3 <- inset_legend_discrete(p3, ncol = 1)
  p4 <- if ("subtype" %in% colnames(pData(cds))) {
    style_traj(plot_cell_trajectory(cds, color_by = "subtype") + scale_color_nejm(), "Subtype", legend_pos = "none")
  } else {
    style_traj(plot_cell_trajectory(cds, color_by = "celltype_refined") + scale_color_nejm(), "Celltype", legend_pos = "none")
  }
  p4 <- inset_legend_discrete(p4, ncol = 3)
  
  p_row <- (p1 | p2 | p_pra | p3 | p4)
  print(p_row)
  dev.off()
  
  # RA/HC 在拟时序分布：violin + box + jitter（更干净）
  df <- pData(cds)
  cols_g <- SAFE_COLS(df$group, COL_GROUP)
  pval_txt <- NULL
  if ("group" %in% colnames(df) && length(unique(df$group)) == 2) {
    wt <- tryCatch(stats::wilcox.test(Pseudotime ~ group, data = df), error = function(e) NULL)
    if (!is.null(wt)) pval_txt <- paste0("Wilcoxon p=", signif(wt$p.value, 2))
  }
  p_box <- ggplot(df, aes(x = group, y = Pseudotime, fill = group)) +
    geom_violin(trim = FALSE, alpha = 0.55, color = NA) +
    # 让箱线图更“实心”，避免看起来像白色空心块
    geom_boxplot(width = 0.18, outlier.shape = NA, alpha = 0.40, color = "grey15", linewidth = 0.25) +
    geom_jitter(width = 0.15, size = 0.25, alpha = 0.25) +
    scale_fill_manual(values = cols_g) +
    guides(fill = "none") +
    labs(
      title = paste0(tag, ": Pseudotime by group"),
      subtitle = pval_txt,
      x = NULL,
      y = "Pseudotime"
    ) +
    theme(
      # 防止两行标题被裁切
      plot.title.position = "plot",
      plot.title = element_text(hjust = 0.5, face = "bold", margin = margin(b = 2)),
      plot.subtitle = element_text(hjust = 0.5, color = "grey30", margin = margin(b = 6)),
      plot.margin = margin(t = 12, r = 10, b = 10, l = 10),
      axis.text.x = element_text(face = "bold")
    )
  ggsave(filename = file.path(outdir, paste0(tag, "_pseudotime_by_group.pdf")),
         plot = p_box, width = 4.2, height = 3.6, bg = "white")
  
  # 样本层面：median(Pseudotime) vs pRA（更简洁）
  if ("pRA_bulkModel" %in% colnames(df) && "orig.ident" %in% colnames(df)) {
    summ <- df %>%
      dplyr::group_by(orig.ident) %>%
      dplyr::summarise(
        pRA = median(pRA_bulkModel, na.rm = TRUE),
        medianPseudotime = median(Pseudotime, na.rm = TRUE),
        n_cells = dplyr::n(),
        .groups = "drop"
      )
    suppressWarnings({
      ct <- stats::cor.test(summ$pRA, summ$medianPseudotime, method = "spearman")
    })
    p_sc <- ggplot(summ, aes(x = pRA, y = medianPseudotime)) +
      geom_point(aes(size = n_cells), alpha = 0.8, color = "#2C3E50") +
      geom_smooth(method = "lm", se = TRUE, linewidth = 0.8, color = "grey30", fill = "grey80") +
      scale_size_continuous(range = c(1.2, 5)) +
      guides(size = "none") +
      labs(
        title = paste0(tag, ": sample median(Pseudotime) vs p(RA)"),
        subtitle = paste0("Spearman rho=", sprintf("%.2f", unname(ct$estimate)), ", p=", signif(ct$p.value, 2)),
        x = "p(RA) from bulk model (pseudo-bulk)",
        y = "Median pseudotime"
      ) +
      theme(
        # 防止标题/副标题被裁切（尤其是两行标题时）
        plot.title.position = "plot",
        plot.title = element_text(hjust = 0.5, face = "bold", margin = margin(b = 4)),
        plot.subtitle = element_text(hjust = 0.5, color = "grey30", margin = margin(b = 8)),
        plot.margin = margin(t = 14, r = 12, b = 10, l = 12)
      )
    ggsave(filename = file.path(outdir, paste0(tag, "_pRA_vs_medianPseudotime.pdf")),
           plot = p_sc, width = 5.2, height = 4.6, bg = "white")
  }
  
  invisible(TRUE)

  
  
}

make_geneset_pseudotime_plot <- function(cds, tag, genes, geneset_name, top_n = 20, cores = 1) {
  genes <- intersect(as.character(genes), rownames(cds))
  if (length(genes) == 0) return(invisible(NULL))
  
  # 为了同时画 Top12 和 Top5，这里先拿到“同一套排序”的 genes_ranked
  rank_n <- max(top_n, 12, 5)
  genes_ranked <- if (length(genes) > rank_n) {
    pick_top_genes_by_pseudotime(cds, genes, top_n = rank_n, cores = cores)
  } else {
    genes
  }
  genes_ranked <- intersect(genes_ranked, rownames(cds))
  if (length(genes_ranked) == 0) return(invisible(NULL))
  
  genes_top12 <- genes_ranked[seq_len(min(12, length(genes_ranked)))]
  genes_top5 <- genes_ranked[seq_len(min(5, length(genes_ranked)))]
  
  base_plot <- function(genes_use, ncol_use, title_suffix = "") {
    plot_genes_in_pseudotime(
      cds[genes_use, ],
      color_by = "group",
      ncol = ncol_use,
      min_expr = 0.1,
      trend_formula = "~ splines::ns(Pseudotime, df=3)",
      cell_size = 0.25
    ) +
      scale_color_manual(values = SAFE_COLS(pData(cds)$group, COL_GROUP)) +
      theme_minimal(base_size = 11) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        legend.position = "top"
      ) +
      labs(title = paste0(tag, ": ", geneset_name, " genes along pseudotime", title_suffix))
  }
  
  # 1) Top12：4×3
  if (length(genes_top12) > 0) {
    pdf(
      file = file.path(outdir, paste0(tag, "_", geneset_name, "_genes_in_pseudotime_top12_4x3.pdf")),
      width = 10,
      height = 7
    )
    print(base_plot(genes_top12, ncol_use = 4, title_suffix = " (Top12; 4×3)"))
    dev.off()
  }
  
  # 2) Top5：一行 5 张
  if (length(genes_top5) > 0) {
    pdf(
      file = file.path(outdir, paste0(tag, "_", geneset_name, "_genes_in_pseudotime_top5_row.pdf")),
      width = 12,
      height = 3
    )
    print(base_plot(genes_top5, ncol_use = 5, title_suffix = " (Top5; 1×5)"))
    dev.off()
  }
  
  invisible(list(top12 = genes_top12, top5 = genes_top5))
}

# -------- Part C: 按谱系跑轨迹 + 画 top20 --------

# 1) 髓系：Macrophages (+ Prolif_Myeloid 可选)
lvl_mac <- pick_level(seu, c("Macrophages"))
if (!is.na(lvl_mac)) {
  mac_keep <- c("Macrophages", "Prolif_Myeloid")
  mac <- subset(seu, subset = celltype_refined %in% mac_keep)
  
  DefaultAssay(mac) <- "RNA"
  mac <- NormalizeData(mac, verbose = FALSE)
  mac <- FindVariableFeatures(mac, verbose = FALSE)
  mac <- ScaleData(mac, verbose = FALSE)
  mac <- RunPCA(mac, verbose = FALSE)
  mac <- FindNeighbors(mac, dims = 1:20, verbose = FALSE)
  res_mac <- choose_resolution_by_target(mac, RES_GRID, TARGET_NCLUST$Macrophages)
  mac <- FindClusters(mac, resolution = res_mac, verbose = FALSE)
  mac$subtype <- paste0("Mac_", mac$seurat_clusters)
  table(mac$subtype)
  
  mac  <- subset(mac,  downsample = 60)
  cds_mac <- run_monocle2(mac, subtype_col = "subtype", group_col = "group", cores = 1)
  
  make_basic_plots(cds_mac, "Macrophages")
  if ("top20" %in% PLOT_GENESETS) {
    make_geneset_pseudotime_plot(cds_mac, "Macrophages", top20_use, "top20", top_n = min(12, length(top20_use)))
  }
  if ("RADIAG" %in% PLOT_GENESETS) {
    make_geneset_pseudotime_plot(cds_mac, "Macrophages", RADIAG_genes, "RADIAG", top_n = GENESET_TOP_N)
  }
  save(cds_mac, file = file.path(outdir, "cds_macrophages.RData"))
}

# 2) T：T-cells (+ Prolif_T)
lvl_t <- pick_level(seu, c("T_cells", "T-cells"))
if (!is.na(lvl_t)) {
  t_keep <- c(lvl_t, "Prolif_T")
  tdat <- subset(seu, subset = celltype_refined %in% t_keep)
  
  DefaultAssay(tdat) <- "RNA"
  tdat <- NormalizeData(tdat, verbose = FALSE)
  tdat <- FindVariableFeatures(tdat, verbose = FALSE)
  tdat <- ScaleData(tdat, verbose = FALSE)
  tdat <- RunPCA(tdat, verbose = FALSE)
  tdat <- FindNeighbors(tdat, dims = 1:20, verbose = FALSE)
  res_t <- choose_resolution_by_target(tdat, RES_GRID, TARGET_NCLUST$Tcells)
  tdat <- FindClusters(tdat, resolution = res_t, verbose = FALSE)
  tdat$subtype <- paste0("T_", tdat$seurat_clusters)
  table(tdat$subtype)
  tdat  <- subset(tdat,  downsample = 50)
  
  cds_t <- run_monocle2(tdat, subtype_col = "subtype", group_col = "group", cores = 1)
  make_basic_plots(cds_t, "Tcells")
  if ("top20" %in% PLOT_GENESETS) {
    make_geneset_pseudotime_plot(cds_t, "Tcells", top20_use, "top20", top_n = min(12, length(top20_use)))
  }
  if ("RADIAG" %in% PLOT_GENESETS) {
    make_geneset_pseudotime_plot(cds_t, "Tcells", RADIAG_genes, "RADIAG", top_n = GENESET_TOP_N)
  }
  save(cds_t, file = file.path(outdir, "cds_tcells.RData"))
}

# 3) 血管：Endothelial + Pericytes (+ Prolif_Endothelial)
lvl_endo <- pick_level(seu, c("Endothelial"))
lvl_peri <- pick_level(seu, c("Pericytes"))
if (!is.na(lvl_endo) && !is.na(lvl_peri)) {
  v_keep <- c("Endothelial", "Pericytes", "Prolif_Endothelial")
  vdat <- subset(seu, subset = celltype_refined %in% v_keep)
  
  DefaultAssay(vdat) <- "RNA"
  vdat <- NormalizeData(vdat, verbose = FALSE)
  vdat <- FindVariableFeatures(vdat, verbose = FALSE)
  vdat <- ScaleData(vdat, verbose = FALSE)
  vdat <- RunPCA(vdat, verbose = FALSE)
  vdat <- FindNeighbors(vdat, dims = 1:20, verbose = FALSE)
  res_v <- choose_resolution_by_target(vdat, RES_GRID, TARGET_NCLUST$Vascular)
  vdat <- FindClusters(vdat, resolution = res_v, verbose = FALSE)
  vdat$subtype <- paste0("Vasc_", vdat$seurat_clusters)
  table(vdat$subtype)
  
  vdat  <- subset(vdat,  downsample = 50)
  cds_v <- run_monocle2(vdat, subtype_col = "subtype", group_col = "group", cores = 1)
  make_basic_plots(cds_v, "Vascular")
  if ("top20" %in% PLOT_GENESETS) {
    make_geneset_pseudotime_plot(cds_v, "Vascular", top20_use, "top20", top_n = min(12, length(top20_use)))
  }
  if ("RADIAG" %in% PLOT_GENESETS) {
    make_geneset_pseudotime_plot(cds_v, "Vascular", RADIAG_genes, "RADIAG", top_n = GENESET_TOP_N)
  }
  save(cds_v, file = file.path(outdir, "cds_vascular.RData"))
}

# 4) 成纤维：Fibroblasts (+ Prolif_Mesenchymal)
lvl_fib <- pick_level(seu, c("Fibroblasts"))
if (!is.na(lvl_fib)) {
  f_keep <- c("Fibroblasts", "Prolif_Mesenchymal")
  fdat <- subset(seu, subset = celltype_refined %in% f_keep)
  
  DefaultAssay(fdat) <- "RNA"
  fdat <- NormalizeData(fdat, verbose = FALSE)
  fdat <- FindVariableFeatures(fdat, verbose = FALSE)
  fdat <- ScaleData(fdat, verbose = FALSE)
  fdat <- RunPCA(fdat, verbose = FALSE)
  fdat <- FindNeighbors(fdat, dims = 1:20, verbose = FALSE)
  res_f <- choose_resolution_by_target(fdat, RES_GRID, TARGET_NCLUST$Fibroblasts)
  fdat <- FindClusters(fdat, resolution = res_f, verbose = FALSE)
  fdat$subtype <- paste0("Fib_", fdat$seurat_clusters)
  table(fdat$subtype)
  
  fdat  <- subset(fdat,  downsample = 50)
  cds_f <- run_monocle2(fdat, subtype_col = "subtype", group_col = "group", cores = 1)
  make_basic_plots(cds_f, "Fibroblasts")
  if ("top20" %in% PLOT_GENESETS) {
    make_geneset_pseudotime_plot(cds_f, "Fibroblasts", top20_use, "top20", top_n = min(12, length(top20_use)))
  }
  if ("RADIAG" %in% PLOT_GENESETS) {
    make_geneset_pseudotime_plot(cds_f, "Fibroblasts", RADIAG_genes, "RADIAG", top_n = GENESET_TOP_N)
  }
  save(cds_f, file = file.path(outdir, "cds_fibroblasts.RData"))
}


message("Done. Outputs in: ", outdir)
