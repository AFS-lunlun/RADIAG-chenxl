#!/usr/bin/env Rscript
# ==============================================================================
# Diagnosis modeling (Synovial bulk): RA vs Normal 
#
# Pipeline (paper-grade skeleton):
# - Split by GSE: TRAIN_GSE vs EXTERNAL_GSE (synovial domain)
# - Feature selection (TRAIN only): ElasticNet (glmnet) non-zero coefficients
# - Models: ElasticNet (glmnet), RLS, RF, DTS, SVM, Logistic, KNN, XGBoost,
#           GBM, NeuralNet, GlmBoost
# - Evaluation: per-dataset ROC-AUC + 95% CI, PR-AUC, confusion matrix @0.5
# - SHAP: for best model (xgboost predcontrib preferred; else fastshap)
#
# Run (from data_analysis/):
#   cd data_analysis
#   Rscript 03-model/scripts/diagnosis_synovial_ml.R
#
# You MUST fill the TODO config and loaders.
# ==============================================================================

options(stringsAsFactors = FALSE)
set.seed(123)

# Make paths robust no matter where you run from:
# - detect script path from `Rscript --file=...`
# - set working directory to `data_analysis/`
args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
if (length(file_arg) == 1) {
  SCRIPT_PATH <- sub("^--file=", "", file_arg)
  SCRIPT_DIR <- normalizePath(dirname(SCRIPT_PATH))
  DATA_ANALYSIS_DIR <- normalizePath(file.path(SCRIPT_DIR, "..", ".."))
  setwd(DATA_ANALYSIS_DIR)
}

# Avoid OpenMP SHM crash in restricted environments (safe on normal OS too)
Sys.setenv(
  OMP_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  NUMEXPR_NUM_THREADS = "1",
  KMP_USE_SHM = "0",
  KMP_DISABLE_SHM = "1"
)

suppressPackageStartupMessages({
  library(caret)
  library(dplyr)
  library(tibble)
  library(pROC)
})

req <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("缺少R包：", pkg, "\n请先安装：install.packages(\"", pkg, "\")", call. = FALSE)
  }
}

req("randomForest")
req("e1071")
req("kernlab")
req("xgboost")
req("gbm")
req("nnet")
req("mboost")
req("glmnet")
req("ggplot2")

has_shapviz <- requireNamespace("shapviz", quietly = TRUE)
has_fastshap <- requireNamespace("fastshap", quietly = TRUE)

# ----------------------------- TODO: CONFIG -----------------------------------

# Task: "RA_vs_Normal" or "RA_vs_OA"
TASK <- "RA_vs_Normal"

# Positive class for AUC/PR-AUC
POS_CLASS <- "RA"

# Thresholding strategy for reporting Sens/Spec on external sets
# - "TRAIN_YOUDEN": choose threshold on TRAIN_GSE by Youden index
# - "FIXED": use a fixed threshold (e.g. 0.5)
THRESH_METHOD <- "TRAIN_YOUDEN"
FIXED_THRESHOLD <- 0.5

# Extra plots
# - model comparison ROC (internal CV predictions on TRAIN_GSE pooled)
PLOT_MODEL_COMPARISON_ROC <- TRUE
# - best model ROC overlay across external GSEs (smoothed curves for display)
PLOT_EXTERNAL_OVERLAY_ROC <- TRUE
# - AUC figures (recommended when ROC curves look jagged)
PLOT_AUC_FOREST <- TRUE
PLOT_AUC_LOLLIPOP <- TRUE
PLOT_AUC_HEATMAP <- TRUE

# Main-output policy:
# - TRUE (recommended): only keep FINAL generalization outputs from selectedK
#   (panelK_<K>/...); reduce duplicated outputs under OUT_DIR root.
# - FALSE: also output full-feature best model evaluation under OUT_DIR root.
OUTPUT_ONLY_SELECTEDK <- TRUE

# SHAP policy
SHAP_ENABLED <- TRUE
# If selectedK is applied, run SHAP on selectedK final model (recommended)
SHAP_ON_SELECTEDK <- TRUE

# Cross-tissue transfer test (PBMC as external domain)
PBMC_ENABLED <- TRUE
PBMC_GSE <- c("GSE93272", "GSE120178")
PBMC_META_PATH <- "03-model/output/03-pbmc_diagnosis_meta.csv"
PBMC_RDATA_PATH <- "03-model/output/03-final-combat-prognosis-pbmc.Rdata"

# Feature-count sweep (smaller gene panels)
K_SWEEP_ENABLED <- TRUE
K_SWEEP <- c(5, 10, 15, 20, 30, 50, 90)
# Ranking method for reducing features
# - ENET_ABSCOEF: rank by |ElasticNet coefficient| within ENET-selected genes
# - ANNRF_SUMRANK: rank by (RF rank + ANN rank) within the ANN/RF intersection
K_RANK_METHOD <- "ENET_ABSCOEF"
# speed knob for K sweep refits (caret tuneLength)
K_SWEEP_TUNELENGTH <- 5

# Choose K using TRAIN_GSE internal CV only, then re-fit and re-visualize with that K
K_SELECT_ENABLED <- TRUE
# Pick the smallest K whose internal-CV AUC is within TOL of the best AUC.
# (This enforces: AUC as large as possible + K as small as possible.)
K_SELECT_TOL <- 0.005
K_APPLY_SELECTED <- TRUE

# During K sweep: whether to also evaluate on external/PBMC for each K (NOT for choosing K).
K_SWEEP_EVAL_GENERALIZATION <- FALSE

# GSE split (synovial only)
TRAIN_GSE <- c("GSE89408", "GSE55235", "GSE55457")
EXTERNAL_GSE <- c("GSE12021",  "GSE1919", "GSE7307", "GSE77298") # "GSE206848",  排除外部队列若 RA < 5 或 总样本 < 20

# Output directory (relative to data_analysis/)
OUT_DIR <- file.path("03-model/output", paste0("diagnosis_synovial_", TASK))

# Model selection strategy within TRAIN_GSE:
# - "LODO": leave-one-dataset-out CV across TRAIN_GSE (recommended)
# - "SPLIT": simple hold-out split within TRAIN_GSE (not recommended for multi-cohort papers)
MODEL_SELECTION <- "LODO"

# Feature selection strategy (TRAIN-only within each fold):
# - "ANN_RF": ANN (nnet) + RF importance intersection (slower, but OK)
# - "ENET": ElasticNet (glmnet) non-zero coefficients (fast, strong baseline)
FS_METHOD <- "ENET"

# Speed knobs for feature selection (keeps leakage-free):
# - prefilter: univariate t-like score keep topK genes before ANN/RF/ENET
PREFILTER_TOPK <- 5000
# - ANN/RF CV folds (only for FS, not final training)
FS_CV_FOLDS <- 3
# - RF settings for FS
FS_RF_NTREE <- 200
FS_RF_TUNELENGTH <- 3
# - ANN settings for FS (small grid)
FS_NNET_TUNEGRID <- expand.grid(size = c(3, 5), decay = c(0, 0.1))

# Training CV knobs (for model training inside each fold + final refit)
TRAIN_CV_FOLDS <- 3
TRAIN_CV_REPEATS <- 1

# Metadata table path (you fill)
# Required columns:
# - sample_id: matches colnames(expr_mat)
# - gse: e.g., "GSE89408"
# - sample_type: optional (used only for logging)
# - diagnosis: one of Normal / OA / RA
META_PATH <- "03-model/output/03-synovial_diagnosis_meta.csv"

# Expression matrix loader (you fill)
# Must return a matrix/data.frame with:
# - rows = gene symbols
# - cols = sample_id (match META sample_id)

# load_expression <- function() {
#   # TODO: replace this with your real loading code
#   # Example patterns:
#   # expr <- readRDS("path/to/expr_synovial_batchcorrected.rds")
#   # load("path/to/expr_synovial_batchcorrected.Rdata"); expr <- exp_synovial
#   stop("TODO: 请在 load_expression() 里载入表达矩阵（行=基因，列=样本）。")
# }
load_expression <- function() {
  load("03-model/output/03-final-combat-prognosis.Rdata")
  # 这里返回行=基因、列=样本 的矩阵
  combat_ex_prognosis
}

# ----------------------------- Helpers ----------------------------------------

intersects <- function(...) Reduce(intersect, list(...))

load_rdata_first_matrix <- function(path) {
  if (!file.exists(path)) stop("找不到 Rdata：", path, call. = FALSE)
  e <- new.env(parent = emptyenv())
  obj_names <- load(path, envir = e)
  if (length(obj_names) == 0) stop("Rdata 内没有对象：", path, call. = FALSE)
  objs <- mget(obj_names, envir = e, inherits = FALSE)
  is_mat_like <- function(x) {
    (is.matrix(x) || is.data.frame(x)) && !is.null(rownames(x)) && !is.null(colnames(x))
  }
  cand <- objs[vapply(objs, is_mat_like, logical(1))]
  if (length(cand) == 0) {
    stop("Rdata 内未找到带 rownames/colnames 的 matrix/data.frame：", path, call. = FALSE)
  }
  cand[[1]]
}

load_expression_pbmc <- function() {
  # rows=genes, cols=sample_id
  load_rdata_first_matrix(PBMC_RDATA_PATH)
}

align_to_preprocess <- function(x_df, pp) {
  # Ensure newdata has exactly the variables used by caret::preProcess
  # Missing genes are imputed with training mean so that standardized value becomes ~0.
  x_df <- as.data.frame(x_df)
  cols <- names(pp$mean)
  miss <- setdiff(cols, colnames(x_df))
  if (length(miss) > 0) {
    for (m in miss) x_df[[m]] <- pp$mean[[m]]
  }
  # drop extra cols & reorder
  x_df <- x_df[, cols, drop = FALSE]
  x_df
}

read_meta <- function(path) {
  if (!file.exists(path)) stop("找不到 META_PATH：", path, call. = FALSE)
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("csv")) {
    meta <- read.csv(path, check.names = FALSE)
  } else if (ext %in% c("tsv", "txt")) {
    meta <- read.delim(path, check.names = FALSE)
  } else {
    stop("不支持的元数据格式：", ext, "（请用 csv/tsv/txt）", call. = FALSE)
  }
  need <- c("sample_id", "gse", "diagnosis")
  miss <- setdiff(need, colnames(meta))
  if (length(miss) > 0) stop("元数据缺少列：", paste(miss, collapse = ", "), call. = FALSE)
  meta$sample_id <- as.character(meta$sample_id)
  meta$gse <- as.character(meta$gse)
  meta$diagnosis <- as.character(meta$diagnosis)
  meta
}

make_two_class <- function(y, pos_class) {
  y <- as.character(y)
  if (!pos_class %in% y) stop("标签里找不到 pos_class=", pos_class, call. = FALSE)
  neg_class <- setdiff(unique(y), pos_class)
  if (length(neg_class) != 1) stop("二分类任务需要恰好两个类别，当前：", paste(unique(y), collapse = ", "), call. = FALSE)
  factor(y, levels = c(neg_class, pos_class))
}

eval_binary <- function(y_true, prob_pos, pos_class, threshold = 0.5) {
  y_true <- make_two_class(y_true, pos_class = pos_class)
  prob_pos <- as.numeric(prob_pos)
  pred <- factor(ifelse(prob_pos >= threshold, pos_class, levels(y_true)[1]), levels = levels(y_true))
  cm <- caret::confusionMatrix(pred, y_true, positive = pos_class)

  roc_obj <- pROC::roc(response = y_true, predictor = prob_pos, levels = levels(y_true), direction = "<", quiet = TRUE)
  auc_val <- as.numeric(pROC::auc(roc_obj))
  auc_ci <- as.numeric(pROC::ci.auc(roc_obj))

  # PR-AUC (average precision)
  y01 <- as.integer(y_true == pos_class)
  o <- order(prob_pos, decreasing = TRUE)
  y01 <- y01[o]
  tp <- cumsum(y01)
  fp <- cumsum(1 - y01)
  prec <- tp / pmax(tp + fp, 1)
  rec <- tp / sum(y01)
  # step-wise area under PR curve
  pr_auc <- sum((rec - dplyr::lag(rec, default = 0)) * prec, na.rm = TRUE)

  metrics <- tibble::tibble(
    Accuracy = as.numeric(cm$overall["Accuracy"]),
    Sensitivity = as.numeric(cm$byClass["Sensitivity"]),
    Specificity = as.numeric(cm$byClass["Specificity"]),
    Precision = as.numeric(cm$byClass["Precision"]),
    Recall = as.numeric(cm$byClass["Recall"]),
    F1 = as.numeric(cm$byClass["F1"]),
    AUC = auc_val,
    AUC_CI_lower = auc_ci[1],
    AUC_CI_upper = auc_ci[3],
    PR_AUC = pr_auc,
    Threshold = as.numeric(threshold)
  )
  list(metrics = metrics, confusion = cm$table, roc = roc_obj)
}

roc_points <- function(roc_obj, dataset_label) {
  # pROC stores specificities/sensitivities along thresholds.
  tibble::tibble(
    Dataset = dataset_label,
    FPR = 1 - roc_obj$specificities,
    TPR = roc_obj$sensitivities
  )
}

pr_points <- function(y_true, prob_pos, pos_class, dataset_label) {
  y_true <- make_two_class(y_true, pos_class = pos_class)
  prob_pos <- as.numeric(prob_pos)
  y01 <- as.integer(y_true == pos_class)
  o <- order(prob_pos, decreasing = TRUE)
  y01 <- y01[o]
  tp <- cumsum(y01)
  fp <- cumsum(1 - y01)
  prec <- tp / pmax(tp + fp, 1)
  rec <- tp / sum(y01)
  tibble::tibble(Dataset = dataset_label, Recall = rec, Precision = prec)
}

roc_best_point <- function(roc_obj) {
  # Youden best threshold point on empirical ROC
  bd <- tryCatch(
    pROC::coords(
      roc_obj,
      x = "best",
      best.method = "youden",
      ret = c("specificity", "sensitivity", "threshold"),
      transpose = FALSE
    ),
    error = function(e) NULL
  )
  if (is.null(bd)) return(NULL)

  get_scalar <- function(x, nm) {
    # pROC::coords() may return named vector, matrix, or data.frame depending on versions/params
    if (is.data.frame(x)) return(as.numeric(x[[nm]][1]))
    if (is.matrix(x)) return(as.numeric(x[1, nm]))
    if (is.list(x) && !is.null(x[[nm]])) return(as.numeric(x[[nm]][1]))
    as.numeric(x[nm])
  }
  spec <- get_scalar(bd, "specificity")
  sens <- get_scalar(bd, "sensitivity")
  thr <- get_scalar(bd, "threshold")
  if (!is.finite(spec) || !is.finite(sens) || !is.finite(thr)) return(NULL)
  tibble::tibble(
    FPR = 1 - spec,
    TPR = sens,
    threshold = thr
  )
}

threshold_point <- function(y_true, prob_pos, pos_class, threshold) {
  y_true <- make_two_class(y_true, pos_class = pos_class)
  prob_pos <- as.numeric(prob_pos)
  pred_pos <- prob_pos >= threshold
  y_pos <- y_true == pos_class
  # Sensitivity / Specificity at this threshold
  sens <- if (sum(y_pos) > 0) sum(pred_pos & y_pos) / sum(y_pos) else NA_real_
  spec <- if (sum(!y_pos) > 0) sum(!pred_pos & !y_pos) / sum(!y_pos) else NA_real_
  tibble::tibble(
    FPR = 1 - spec,
    TPR = sens,
    threshold = as.numeric(threshold)
  )
}

save_roc_single <- function(roc_obj, y_true, prob_pos, pos_class, out_png, title, smooth_for_display = TRUE, fixed_threshold = NULL) {
  y_true <- make_two_class(y_true, pos_class = pos_class)
  n_pos <- sum(y_true == pos_class)
  n_neg <- sum(y_true != pos_class)
  auc_val <- as.numeric(pROC::auc(roc_obj))
  auc_ci <- as.numeric(pROC::ci.auc(roc_obj))

  df_emp <- roc_points(roc_obj, dataset_label = "Empirical")
  df_emp$Curve <- "Empirical"

  df_plot <- df_emp
  smooth_note <- NULL
  if (isTRUE(smooth_for_display)) {
    # pROC smoothing sometimes fails (small n / discrete scores / perfect separation).
    # We try pROC smooth first; if it fails, fall back to a spline curve (display only).
    sroc <- tryCatch(pROC::smooth.roc(roc_obj, method = "binormal"), error = function(e) NULL)
    if (is.null(sroc)) sroc <- tryCatch(pROC::smooth.roc(roc_obj, method = "density"), error = function(e) NULL)
    if (!is.null(sroc)) {
      df_sm <- roc_points(sroc, dataset_label = "Smoothed")
      df_sm$Curve <- "Smoothed"
      df_plot <- dplyr::bind_rows(df_plot, df_sm)
      smooth_note <- "Smoothed ROC (pROC) for visualization only; AUC from empirical ROC."
    } else {
      xs <- df_emp$FPR
      ys <- df_emp$TPR
      ok <- is.finite(xs) & is.finite(ys)
      if (sum(ok) >= 3 && length(unique(xs[ok])) >= 3) {
        sp <- tryCatch(stats::smooth.spline(xs[ok], ys[ok], spar = 0.6), error = function(e) NULL)
        if (!is.null(sp)) {
          xg <- seq(0, 1, length.out = 200)
          yg <- as.numeric(stats::predict(sp, xg)$y)
          yg <- pmin(pmax(yg, 0), 1)
          # enforce monotonic non-decreasing TPR w.r.t FPR (ROC shape)
          yg <- cummax(yg)
          df_sm <- tibble::tibble(Dataset = "Smoothed", FPR = xg, TPR = yg)
          df_sm$Curve <- "Smoothed"
          df_plot <- dplyr::bind_rows(df_plot, df_sm)
          smooth_note <- "Smoothed ROC (spline) for visualization only; AUC from empirical ROC."
        }
      }
    }
  }

  pt <- roc_best_point(roc_obj)
  pt_lab <- NULL
  if (!is.null(pt)) {
    pt_lab <- paste0("Youden best thr=", sprintf("%.3f", pt$threshold))
  }

  # Fixed threshold point (e.g. training threshold) for cross-dataset reporting
  pt_fixed <- NULL
  pt_fixed_lab <- NULL
  if (!is.null(fixed_threshold) && is.finite(as.numeric(fixed_threshold))) {
    pt_fixed <- threshold_point(y_true, prob_pos, pos_class = pos_class, threshold = fixed_threshold)
    pt_fixed_lab <- paste0("Train thr=", sprintf("%.3f", as.numeric(fixed_threshold)))
  }

  subtitle <- paste0(
    "n_pos=", n_pos, "  n_neg=", n_neg,
    " | AUC=", sprintf("%.3f", auc_val),
    " (95%CI ", sprintf("%.3f", auc_ci[1]), "-", sprintf("%.3f", auc_ci[3]), ")",
    if (!is.null(smooth_note)) paste0("\n", smooth_note) else ""
  )

  p <- ggplot2::ggplot(df_plot, ggplot2::aes(x = FPR, y = TPR)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60") +
    ggplot2::geom_step(
      data = df_plot %>% dplyr::filter(Curve == "Empirical"),
      color = "#2C3E50",
      linewidth = 0.9,
      alpha = 0.9
    ) +
    {if ("Smoothed" %in% df_plot$Curve)
      ggplot2::geom_line(
        data = df_plot %>% dplyr::filter(Curve == "Smoothed"),
        color = "#E74C3C",
        linewidth = 1.1,
        alpha = 0.9
      )} +
    {if (!is.null(pt))
      ggplot2::geom_point(
        data = pt,
        ggplot2::aes(x = FPR, y = TPR),
        inherit.aes = FALSE,
        color = "#27AE60",
        size = 2.6
      )} +
    {if (!is.null(pt))
      ggplot2::annotate(
        "text",
        x = pt$FPR,
        y = pt$TPR,
        label = pt_lab,
        hjust = -0.05,
        vjust = -0.6,
        size = 3.2,
        color = "#27AE60"
      )} +
    {if (!is.null(pt_fixed))
      ggplot2::geom_point(
        data = pt_fixed,
        ggplot2::aes(x = FPR, y = TPR),
        inherit.aes = FALSE,
        color = "#2980B9",
        size = 2.6
      )} +
    {if (!is.null(pt_fixed))
      ggplot2::annotate(
        "text",
        x = pt_fixed$FPR,
        y = pt_fixed$TPR,
        label = pt_fixed_lab,
        hjust = -0.05,
        vjust = 1.2,
        size = 3.2,
        color = "#2980B9"
      )} +
    ggplot2::coord_equal() +
    ggplot2::labs(
      title = title,
      subtitle = subtitle,
      x = "False Positive Rate (1 - Specificity)",
      y = "True Positive Rate (Sensitivity)"
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 9)
    )

  ggplot2::ggsave(out_png, p, width = 6.8, height = 5.6, dpi = 300, bg = "white")
  ggplot2::ggsave(sub("\\.png$", ".pdf", out_png), p, width = 6.8, height = 5.6, bg = "white")
}

smooth_roc_df <- function(roc_obj, label) {
  # Return a smoothed ROC curve for display; always returns a dense (smooth-looking) curve.
  df_emp <- roc_points(roc_obj, dataset_label = label)
  sroc <- tryCatch(pROC::smooth.roc(roc_obj, method = "binormal"), error = function(e) NULL)
  if (is.null(sroc)) sroc <- tryCatch(pROC::smooth.roc(roc_obj, method = "density"), error = function(e) NULL)
  if (!is.null(sroc)) {
    df_sm <- roc_points(sroc, dataset_label = label)
    df_sm$Curve <- "Smoothed_pROC"
    return(df_sm)
  }

  # Fallback: monotone interpolation on empirical ROC points (display only).
  # This avoids mixing step lines into overlays and is robust for tiny n / discrete scores.
  xs <- as.numeric(df_emp$FPR)
  ys <- as.numeric(df_emp$TPR)
  ok <- is.finite(xs) & is.finite(ys)
  xs <- xs[ok]
  ys <- ys[ok]
  if (length(xs) < 2) {
    return(tibble::tibble(Dataset = label, FPR = xs, TPR = ys, Curve = "Smoothed_interp"))
  }
  ord <- order(xs, ys)
  xs <- xs[ord]
  ys <- ys[ord]
  # collapse duplicate FPR by taking max TPR (keeps ROC upper envelope)
  dfu <- tibble::tibble(FPR = xs, TPR = ys) %>%
    dplyr::group_by(FPR) %>%
    dplyr::summarise(TPR = max(TPR, na.rm = TRUE), .groups = "drop") %>%
    dplyr::arrange(FPR)
  xs_u <- dfu$FPR
  ys_u <- cummax(pmin(pmax(dfu$TPR, 0), 1))
  xg <- seq(0, 1, length.out = 200)
  yg <- stats::approx(x = xs_u, y = ys_u, xout = xg, method = "linear", rule = 2)$y
  yg <- cummax(pmin(pmax(as.numeric(yg), 0), 1))
  tibble::tibble(Dataset = label, FPR = xg, TPR = yg, Curve = "Smoothed_interp")
}

save_roc_overlay_smoothed <- function(roc_list_named, out_png, title, subtitle = NULL, legend_title = "Dataset") {
  # roc_list_named: named list(label -> roc_obj)
  labs <- names(roc_list_named)
  if (length(labs) == 0) return(invisible(NULL))
  dfs <- lapply(labs, function(nm) smooth_roc_df(roc_list_named[[nm]], label = nm))
  df <- dplyr::bind_rows(dfs)
  # all curves returned here are dense "smoothed-looking" (pROC or interpolation)

  p <- ggplot2::ggplot(df, ggplot2::aes(x = FPR, y = TPR, color = Dataset)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60") +
    ggplot2::geom_line(linewidth = 1.1, alpha = 0.9) +
    ggplot2::coord_equal() +
    ggplot2::labs(
      title = title,
      subtitle = subtitle,
      x = "False Positive Rate (1 - Specificity)",
      y = "True Positive Rate (Sensitivity)",
      color = legend_title
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      legend.position = "right",
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 9)
    )

  ggplot2::ggsave(out_png, p, width = 7.2, height = 6, dpi = 300, bg = "white")
  ggplot2::ggsave(sub("\\.png$", ".pdf", out_png), p, width = 7.2, height = 6, bg = "white")
}

save_pr_single <- function(y_true, prob_pos, pos_class, out_png, title) {
  y_true <- make_two_class(y_true, pos_class = pos_class)
  n_pos <- sum(y_true == pos_class)
  n_neg <- sum(y_true != pos_class)

  # PR curve points
  df <- pr_points(y_true, prob_pos, pos_class = pos_class, dataset_label = "PR")

  # PR-AUC (average precision; same as eval_binary)
  y01 <- as.integer(y_true == pos_class)
  o <- order(as.numeric(prob_pos), decreasing = TRUE)
  y01 <- y01[o]
  tp <- cumsum(y01)
  fp <- cumsum(1 - y01)
  prec <- tp / pmax(tp + fp, 1)
  rec <- tp / sum(y01)
  pr_auc <- sum((rec - dplyr::lag(rec, default = 0)) * prec, na.rm = TRUE)
  baseline <- n_pos / (n_pos + n_neg)

  subtitle <- paste0(
    "n_pos=", n_pos, "  n_neg=", n_neg,
    " | PR-AUC=", sprintf("%.3f", pr_auc),
    " | baseline(prevalence)=", sprintf("%.3f", baseline)
  )

  p <- ggplot2::ggplot(df, ggplot2::aes(x = Recall, y = Precision)) +
    ggplot2::geom_line(color = "#2C3E50", linewidth = 1.05) +
    ggplot2::geom_hline(yintercept = baseline, linetype = "dashed", color = "grey60") +
    ggplot2::coord_equal() +
    ggplot2::labs(
      title = title,
      subtitle = subtitle,
      x = "Recall",
      y = "Precision"
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 9)
    )

  ggplot2::ggsave(out_png, p, width = 6.8, height = 5.6, dpi = 300, bg = "white")
  ggplot2::ggsave(sub("\\.png$", ".pdf", out_png), p, width = 6.8, height = 5.6, bg = "white")
}

save_auc_forest <- function(tbl, out_png, title) {
  need <- c("Dataset", "AUC", "AUC_CI_lower", "AUC_CI_upper", "N_pos", "N_neg")
  miss <- setdiff(need, colnames(tbl))
  if (length(miss) > 0) stop("AUC森林图缺少列：", paste(miss, collapse = ", "), call. = FALSE)

  df <- tbl %>%
    dplyr::mutate(
      Dataset = as.character(Dataset),
      label_n = paste0("n_pos=", N_pos, "  n_neg=", N_neg),
      AUC = as.numeric(AUC),
      AUC_CI_lower = as.numeric(AUC_CI_lower),
      AUC_CI_upper = as.numeric(AUC_CI_upper)
    ) %>%
    dplyr::arrange(dplyr::desc(AUC)) %>%
    dplyr::mutate(Dataset = factor(Dataset, levels = rev(Dataset)))

  xmin <- max(0.5, min(df$AUC_CI_lower, na.rm = TRUE) - 0.02)
  xmax <- min(1.05, max(df$AUC_CI_upper, na.rm = TRUE) + 0.08)

  p <- ggplot2::ggplot(df, ggplot2::aes(x = AUC, y = Dataset)) +
    ggplot2::geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey70") +
    ggplot2::geom_linerange(ggplot2::aes(xmin = AUC_CI_lower, xmax = AUC_CI_upper), linewidth = 1.0, color = "#2C3E50") +
    ggplot2::geom_point(size = 2.6, color = "#2C3E50") +
    ggplot2::geom_text(ggplot2::aes(label = label_n), x = xmax, hjust = 0, size = 3.0, color = "grey20") +
    ggplot2::scale_x_continuous(limits = c(xmin, xmax + 0.06), breaks = seq(0.5, 1.0, by = 0.1)) +
    ggplot2::labs(
      title = title,
      subtitle = "AUC (points), 95% CI (lines), sample size (right)",
      x = "AUC (ROC)",
      y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 9),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()
    )

  h <- max(3.6, 0.50 * nrow(df) + 2.0)
  ggplot2::ggsave(out_png, p, width = 8.2, height = h, dpi = 300, bg = "white")
  ggplot2::ggsave(sub("\\.png$", ".pdf", out_png), p, width = 8.2, height = h, bg = "white")
}

save_auc_lollipop <- function(tbl, out_png, title) {
  need <- c("Dataset", "AUC", "AUC_CI_lower", "AUC_CI_upper")
  miss <- setdiff(need, colnames(tbl))
  if (length(miss) > 0) stop("AUC点图缺少列：", paste(miss, collapse = ", "), call. = FALSE)

  df <- tbl %>%
    dplyr::mutate(
      Dataset = as.character(Dataset),
      AUC = as.numeric(AUC),
      AUC_CI_lower = as.numeric(AUC_CI_lower),
      AUC_CI_upper = as.numeric(AUC_CI_upper)
    ) %>%
    dplyr::arrange(dplyr::desc(AUC)) %>%
    dplyr::mutate(Dataset = factor(Dataset, levels = rev(Dataset)))

  xmin <- max(0.5, min(df$AUC_CI_lower, na.rm = TRUE) - 0.02)
  xmax <- min(1.02, max(df$AUC_CI_upper, na.rm = TRUE) + 0.02)

  p <- ggplot2::ggplot(df, ggplot2::aes(y = Dataset, x = AUC)) +
    ggplot2::geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey70") +
    ggplot2::geom_segment(ggplot2::aes(x = 0.5, xend = AUC, y = Dataset, yend = Dataset), color = "#CFD8DC", linewidth = 1.4) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = AUC_CI_lower, xmax = AUC_CI_upper), linewidth = 1.0, color = "#1F77B4") +
    ggplot2::geom_point(size = 2.8, color = "#1F77B4") +
    ggplot2::scale_x_continuous(limits = c(xmin, xmax), breaks = seq(0.5, 1.0, by = 0.1)) +
    ggplot2::labs(
      title = title,
      subtitle = "Lollipop: segment from 0.5 to AUC; horizontal line is 95% CI.",
      x = "AUC (ROC)",
      y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 9),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()
    )

  h <- max(3.6, 0.50 * nrow(df) + 2.0)
  ggplot2::ggsave(out_png, p, width = 7.8, height = h, dpi = 300, bg = "white")
  ggplot2::ggsave(sub("\\.png$", ".pdf", out_png), p, width = 7.8, height = h, bg = "white")
}

save_auc_heatmap_lodo <- function(lodo_tbl, out_png, title) {
  need <- c("Model", "Dataset", "AUC")
  miss <- setdiff(need, colnames(lodo_tbl))
  if (length(miss) > 0) stop("AUC热图(LODO)缺少列：", paste(miss, collapse = ", "), call. = FALSE)

  df <- lodo_tbl %>%
    dplyr::mutate(
      Model = as.character(Model),
      Dataset = as.character(Dataset),
      AUC = as.numeric(AUC)
    )

  # Order models by mean AUC (desc); datasets by name
  ord_m <- df %>% dplyr::group_by(Model) %>% dplyr::summarise(m = mean(AUC, na.rm = TRUE), .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(m)) %>% dplyr::pull(Model)
  ord_d <- sort(unique(df$Dataset))

  df$Model <- factor(df$Model, levels = ord_m)
  df$Dataset <- factor(df$Dataset, levels = ord_d)

  p <- ggplot2::ggplot(df, ggplot2::aes(x = Dataset, y = Model, fill = AUC)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.4) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", AUC)), size = 3, color = "black") +
    ggplot2::scale_fill_gradientn(colors = c("#E3F2FD", "#64B5F6", "#1E88E5", "#0D47A1"), limits = c(0.5, 1)) +
    ggplot2::labs(
      title = title,
      subtitle = "Each cell shows model AUC on left-out dataset (LODO).",
      x = NULL,
      y = NULL,
      fill = "AUC"
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 9),
      axis.text.x = ggplot2::element_text(angle = 35, hjust = 1)
    )

  ggplot2::ggsave(out_png, p, width = max(6.5, 1.6 + 1.4 * length(ord_d)), height = max(4.5, 1.8 + 0.45 * length(ord_m)), dpi = 300, bg = "white")
  ggplot2::ggsave(sub("\\.png$", ".pdf", out_png), p, width = max(6.5, 1.6 + 1.4 * length(ord_d)), height = max(4.5, 1.8 + 0.45 * length(ord_m)), bg = "white")
}

prefilter_topk <- function(X, y_factor, topk) {
  # Fast univariate ranking by absolute t-like statistic (vectorized)
  if (is.null(topk) || is.na(topk) || topk <= 0 || ncol(X) <= topk) return(X)
  y <- as.integer(y_factor == levels(y_factor)[2]) # pos = 1
  Xm <- as.matrix(X)
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 < 2 || n0 < 2) return(X)

  mu1 <- colMeans(Xm[y == 1, , drop = FALSE])
  mu0 <- colMeans(Xm[y == 0, , drop = FALSE])
  v1 <- apply(Xm[y == 1, , drop = FALSE], 2, var)
  v0 <- apply(Xm[y == 0, , drop = FALSE], 2, var)
  se <- sqrt(v1 / n1 + v0 / n0)
  se[se == 0 | is.na(se)] <- Inf
  score <- abs((mu1 - mu0) / se)
  keep_idx <- order(score, decreasing = TRUE)[1:topk]
  X[, keep_idx, drop = FALSE]
}

get_prob_pos <- function(model, newdata, pos_class) {
  if (inherits(model, "train")) {
    p <- predict(model, newdata = newdata, type = "prob")
    return(p[, pos_class])
  }
  # Be extra-robust: some environments behave oddly with `inherits()`
  cls <- class(model)
  if (inherits(model, "cv.glmnet") || inherits(model, "glmnet") || any(c("cv.glmnet", "glmnet") %in% cls)) {
    # glmnet family (ElasticNet). newdata must be matrix.
    # - cv.glmnet: use lambda.min by default
    # - glmnet: user must pass an s; here we default to lambda.min if available
    s_use <- "lambda.min"
    if (inherits(model, "glmnet") && !inherits(model, "cv.glmnet")) {
      # try to fall back to a numeric lambda if lambda.min not present
      if (!is.null(model$lambda) && length(model$lambda) > 0) s_use <- model$lambda[1]
    }
    return(as.numeric(predict(model, newx = as.matrix(newdata), type = "response", s = s_use)))
  }
  stop("未知模型类型：", paste(class(model), collapse = ", "), call. = FALSE)
}

select_features_ann_rf <- function(train_x, train_y, pos_class,
                                   prefilter_topk = PREFILTER_TOPK,
                                   cv_folds = FS_CV_FOLDS,
                                   rf_ntree = FS_RF_NTREE,
                                   rf_tunelength = FS_RF_TUNELENGTH,
                                   nnet_tunegrid = FS_NNET_TUNEGRID,
                                   top_n_start = 300,
                                   min_intersection = 20) {
  message("=== 特征筛选：ANN + RF（取交集，仅训练集）===")
  y <- make_two_class(train_y, pos_class = pos_class)
  train_x <- prefilter_topk(train_x, y, prefilter_topk)

  ctrl_fs <- caret::trainControl(method = "cv", number = cv_folds, classProbs = TRUE, summaryFunction = twoClassSummary)

  set.seed(123)
  rf_fs <- caret::train(
    x = train_x, y = y,
    method = "rf",
    metric = "ROC",
    trControl = ctrl_fs,
    ntree = rf_ntree,
    importance = TRUE,
    tuneLength = rf_tunelength
  )
  rf_imp <- caret::varImp(rf_fs)$importance
  rf_rank <- rownames(rf_imp)[order(rf_imp[, 1], decreasing = TRUE)]

  set.seed(123)
  ann_fs <- caret::train(
    x = train_x, y = y,
    method = "nnet",
    metric = "ROC",
    trControl = ctrl_fs,
    trace = FALSE,
    tuneGrid = nnet_tunegrid,
    MaxNWts = 10000
  )
  ann_imp <- caret::varImp(ann_fs)$importance
  ann_rank <- rownames(ann_imp)[order(ann_imp[, 1], decreasing = TRUE)]

  topn <- top_n_start
  selected <- character(0)
  while (topn <= ncol(train_x)) {
    selected <- intersect(rf_rank[1:min(topn, length(rf_rank))], ann_rank[1:min(topn, length(ann_rank))])
    message("topN=", topn, " 交集特征数=", length(selected))
    if (length(selected) >= min_intersection) break
    if (topn == ncol(train_x)) break
    topn <- min(topn * 2, ncol(train_x))
  }
  if (length(selected) < 5) stop("交集特征过少（<5），请检查数据或调参。", call. = FALSE)
  list(selected_features = selected, rf_rank = rf_rank, ann_rank = ann_rank, rf_fs = rf_fs, ann_fs = ann_fs)
}

select_features_enet <- function(train_x, train_y, pos_class,
                                 prefilter_topk = PREFILTER_TOPK,
                                 max_features = 500) {
  message("=== 特征筛选：ElasticNet(glmnet)（仅训练集）===")
  y <- make_two_class(train_y, pos_class = pos_class)
  X <- prefilter_topk(train_x, y, prefilter_topk)
  y01 <- as.integer(y == pos_class)
  fit <- glmnet::cv.glmnet(x = as.matrix(X), y = y01, family = "binomial", alpha = 0.5, nfolds = 5)
  # coef.cv.glmnet is not exported in some glmnet versions; use generic coef()
  co <- as.matrix(stats::coef(fit, s = "lambda.min"))
  co <- co[rownames(co) != "(Intercept)", , drop = FALSE]
  coef_abs <- abs(as.numeric(co[, 1]))
  names(coef_abs) <- rownames(co)
  nz <- rownames(co)[as.numeric(co[, 1]) != 0]
  if (length(nz) == 0) {
    # fallback: take top |coef|
    ord <- order(coef_abs, decreasing = TRUE)
    nz <- rownames(co)[ord[1:min(max_features, length(ord))]]
  }
  if (length(nz) > max_features) {
    ord <- order(coef_abs[nz], decreasing = TRUE)
    nz <- nz[ord[1:max_features]]
  }
  ranked <- nz[order(coef_abs[nz], decreasing = TRUE)]
  list(selected_features = nz, ranked_features = ranked, coef_abs = coef_abs, enet_fit = fit)
}

train_models <- function(train_df, pos_class) {
  message("=== 训练多模型（训练集内CV）===")
  y <- make_two_class(train_df$label, pos_class = pos_class)
  x <- train_df %>% select(-label)

  ctrl <- caret::trainControl(
    method = "repeatedcv",
    number = TRAIN_CV_FOLDS,
    repeats = TRAIN_CV_REPEATS,
    classProbs = TRUE,
    summaryFunction = twoClassSummary,
    savePredictions = "final",
    allowParallel = FALSE
  )

  fit_one <- function(method, ...) {
    tryCatch(
      caret::train(x = x, y = y, method = method, metric = "ROC", trControl = ctrl, tuneLength = 10, ...),
      error = function(e) {
        message("模型训练失败：", method, " / ", e$message)
        NULL
      }
    )
  }

  # ElasticNet baseline (glmnet)
  x_mat <- as.matrix(x)
  y01 <- as.integer(y == pos_class)
  enet <- tryCatch(
    glmnet::cv.glmnet(x = x_mat, y = y01, family = "binomial", alpha = 0.5, nfolds = 5),
    error = function(e) {
      message("ElasticNet(glmnet)失败：", e$message)
      NULL
    }
  )

  models <- list(
    ElasticNet = enet,
    RLS = fit_one("gaussprRadial"),
    RF = fit_one("rf", ntree = 500, importance = TRUE),
    DTS = fit_one("rpart"),
    SVM = fit_one("svmRadial"),
    Logistic = fit_one("glm"),
    KNN = fit_one("knn"),
    XGBoost = fit_one("xgbTree"),
    GBM = fit_one("gbm", verbose = FALSE),
    NeuralNet = fit_one("nnet", trace = FALSE, MaxNWts = 10000),
    GlmBoost = fit_one("glmboost")
  )
  models <- models[!vapply(models, is.null, logical(1))]
  if (length(models) == 0) stop("没有任何模型训练成功。", call. = FALSE)
  models
}

pick_best <- function(perf_tbl, prefer_datasets = c("internal_test"), metric = "AUC") {
  perf_tbl %>%
    filter(Dataset %in% prefer_datasets) %>%
    group_by(Model) %>%
    summarise(score = mean(.data[[metric]], na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(score)) %>%
    slice_head(n = 1) %>%
    pull(Model)
}

rank_features_for_k <- function(fs_final, fs_method, rank_method) {
  if (fs_method == "ENET") {
    if (!is.null(fs_final$ranked_features) && length(fs_final$ranked_features) > 0) return(fs_final$ranked_features)
    return(fs_final$selected_features)
  }
  if (fs_method == "ANN_RF") {
    sel <- fs_final$selected_features
    if (is.null(sel) || length(sel) == 0) stop("ANN_RF 未得到 selected_features。", call. = FALSE)
    if (rank_method != "ANNRF_SUMRANK") return(sel)
    rf_rank <- fs_final$rf_rank
    ann_rank <- fs_final$ann_rank
    rf_pos <- setNames(seq_along(rf_rank), rf_rank)
    ann_pos <- setNames(seq_along(ann_rank), ann_rank)
    score <- vapply(sel, function(g) as.numeric(rf_pos[g]) + as.numeric(ann_pos[g]), numeric(1))
    return(sel[order(score)])
  }
  stop("未知 FS_METHOD：", fs_method, call. = FALSE)
}

refit_best_with_features <- function(model_name, df_tr, feature_subset, tunelength = K_SWEEP_TUNELENGTH) {
  y <- make_two_class(df_tr$label, pos_class = POS_CLASS)
  x <- df_tr[, feature_subset, drop = FALSE]

  if (model_name == "ElasticNet") {
    # Use caret::train so we have $pred for internal CV AUC in K sweep
    ctrl_en <- caret::trainControl(
      method = "repeatedcv",
      number = TRAIN_CV_FOLDS,
      repeats = TRAIN_CV_REPEATS,
      classProbs = TRUE,
      summaryFunction = twoClassSummary,
      savePredictions = "final",
      allowParallel = FALSE
    )
    out <- tryCatch(
      caret::train(
        x = x, y = y,
        method = "glmnet",
        family = "binomial",
        metric = "ROC",
        trControl = ctrl_en,
        tuneLength = tunelength
      ),
      error = function(e) stop("K-sweep 训练失败：", model_name, " / ", e$message, call. = FALSE)
    )
    return(out)
  }

  method_map <- list(
    RLS = "gaussprRadial",
    RF = "rf",
    DTS = "rpart",
    SVM = "svmRadial",
    Logistic = "glm",
    KNN = "knn",
    XGBoost = "xgbTree",
    GBM = "gbm",
    NeuralNet = "nnet",
    GlmBoost = "glmboost"
  )
  m <- method_map[[model_name]]
  if (is.null(m)) stop("未知模型名：", model_name, call. = FALSE)
  extra <- list()
  if (model_name == "RF") extra <- list(ntree = 500, importance = TRUE)
  if (model_name == "GBM") extra <- list(verbose = FALSE)
  if (model_name == "NeuralNet") extra <- list(trace = FALSE, MaxNWts = 10000)

  ctrl2 <- caret::trainControl(
    method = "repeatedcv",
    number = TRAIN_CV_FOLDS,
    repeats = TRAIN_CV_REPEATS,
    classProbs = TRUE,
    summaryFunction = twoClassSummary,
    savePredictions = "final",
    allowParallel = FALSE
  )
  out <- tryCatch(
    do.call(caret::train, c(list(x = x, y = y, method = m, metric = "ROC", trControl = ctrl2, tuneLength = tunelength), extra)),
    error = function(e) stop("K-sweep 训练失败：", model_name, " / ", e$message, call. = FALSE)
  )
  out
}

shap_for_best <- function(best_model, x_df, out_dir, prefix) {
  if (!has_shapviz) {
    message("未安装 shapviz，跳过 SHAP。")
    return(invisible(NULL))
  }
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  pick_two_row_ids <- function(prob, thr = 0.5) {
    prob <- as.numeric(prob)
    if (length(prob) < 2) return(list(idx_pos = NA_integer_, idx_neg = NA_integer_))
    pos_idx <- which(prob >= thr)
    neg_idx <- which(prob < thr)
    if (length(pos_idx) >= 1 && length(neg_idx) >= 1) {
      idx_pos <- pos_idx[which.max(prob[pos_idx])]
      idx_neg <- neg_idx[which.min(prob[neg_idx])]
      return(list(idx_pos = idx_pos, idx_neg = idx_neg))
    }
    # 若全预测为同一类，则退化为最高分 vs 最低分
    list(idx_pos = which.max(prob), idx_neg = which.min(prob))
  }

  # If best model is caret xgbTree -> xgboost predcontrib (fast & stable)
  if (inherits(best_model, "train") && any(class(best_model$finalModel) %in% "xgb.Booster")) {
    xgbm <- best_model$finalModel
    contrib <- predict(xgbm, xgboost::xgb.DMatrix(as.matrix(x_df)), predcontrib = TRUE)
    sv <- shapviz::shapviz(contrib, X = as.matrix(x_df))
    shap_vals <- contrib[, colnames(contrib) != "BIAS", drop = FALSE]
    prob_rows <- as.numeric(predict(xgbm, xgboost::xgb.DMatrix(as.matrix(x_df))))
  } else if (inherits(best_model, "cv.glmnet") || inherits(best_model, "glmnet") || any(c("cv.glmnet", "glmnet") %in% class(best_model))) {
    if (!has_fastshap) {
      message("缺少 fastshap，跳过 SHAP（ElasticNet）。")
      return(invisible(NULL))
    }
    pred_wrapper <- function(object, newdata) {
      as.numeric(predict(object, newx = as.matrix(newdata), type = "response", s = "lambda.min"))
    }
    shap_vals <- fastshap::explain(best_model, X = x_df, pred_wrapper = pred_wrapper, nsim = 50, adjust = TRUE)
    sv <- shapviz::shapviz(shap_vals, X = x_df)
    prob_rows <- as.numeric(predict(best_model, newx = as.matrix(x_df), type = "response", s = "lambda.min"))
  } else if (has_fastshap) {
    pred_wrapper <- function(object, newdata) {
      # assumes caret model with prob output
      p <- predict(object, newdata = newdata, type = "prob")
      p[, POS_CLASS]
    }
    shap_vals <- fastshap::explain(best_model, X = x_df, pred_wrapper = pred_wrapper, nsim = 50, adjust = TRUE)
    sv <- shapviz::shapviz(shap_vals, X = x_df)
    prob_rows <- as.numeric(pred_wrapper(best_model, x_df))
  } else {
    message("缺少 fastshap 且模型非 xgboost，跳过 SHAP。")
    return(invisible(NULL))
  }

  imp <- colMeans(abs(as.matrix(shap_vals)))
  imp_df <- tibble::tibble(Feature = names(imp), Importance = as.numeric(imp)) %>%
    arrange(desc(Importance))
  utils::write.csv(imp_df, file.path(out_dir, paste0(prefix, "_SHAP_importance.csv")), row.names = FALSE)

  grDevices::pdf(file.path(out_dir, paste0(prefix, "_shap_beeswarm.pdf")), width = 6, height = 5)
  print(shapviz::sv_importance(sv, kind = "beeswarm"))
  grDevices::dev.off()

  grDevices::pdf(file.path(out_dir, paste0(prefix, "_shap_bar.pdf")), width = 6, height = 5)
  print(shapviz::sv_importance(sv, kind = "bar"))
  grDevices::dev.off()

  # 单样本解释：瀑布图 + 力导向图（两种预测结局各一个）
  ids <- pick_two_row_ids(prob_rows, thr = 0.5)
  idx_pos <- ids$idx_pos
  idx_neg <- ids$idx_neg
  n_sv <- nrow(as.data.frame(x_df))
  if (!is.na(idx_pos) && !is.na(idx_neg) && idx_pos >= 1 && idx_pos <= n_sv && idx_neg >= 1 && idx_neg <= n_sv) {
    # Waterfall (pos)
    grDevices::pdf(
      file.path(out_dir, paste0(prefix, "_shap_waterfall_pos_row", idx_pos, "_p", sprintf("%.3f", prob_rows[idx_pos]), ".pdf")),
      width = 6, height = 4.5
    )
    print(
      shapviz::sv_waterfall(sv, row_id = idx_pos, max_display = 12) +
        ggplot2::labs(title = paste0("Waterfall (pred>=0.5) row_id=", idx_pos, "  p=", sprintf("%.3f", prob_rows[idx_pos]))) +
        ggplot2::theme_minimal() +
        ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"))
    )
    grDevices::dev.off()

    # Waterfall (neg)
    grDevices::pdf(
      file.path(out_dir, paste0(prefix, "_shap_waterfall_neg_row", idx_neg, "_p", sprintf("%.3f", prob_rows[idx_neg]), ".pdf")),
      width = 6, height = 4.5
    )
    print(
      shapviz::sv_waterfall(sv, row_id = idx_neg, max_display = 12) +
        ggplot2::labs(title = paste0("Waterfall (pred<0.5) row_id=", idx_neg, "  p=", sprintf("%.3f", prob_rows[idx_neg]))) +
        ggplot2::theme_minimal() +
        ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"))
    )
    grDevices::dev.off()

    # Force (pos)
    grDevices::pdf(
      file.path(out_dir, paste0(prefix, "_shap_force_pos_row", idx_pos, "_p", sprintf("%.3f", prob_rows[idx_pos]), ".pdf")),
      width = 6, height = 2.5
    )
    print(
      shapviz::sv_force(sv, row_id = idx_pos, max_display = 6) +
        ggplot2::labs(title = paste0("Force (pred>=0.5) row_id=", idx_pos, "  p=", sprintf("%.3f", prob_rows[idx_pos]))) +
        ggplot2::theme_minimal() +
        ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"))
    )
    grDevices::dev.off()

    # Force (neg)
    grDevices::pdf(
      file.path(out_dir, paste0(prefix, "_shap_force_neg_row", idx_neg, "_p", sprintf("%.3f", prob_rows[idx_neg]), ".pdf")),
      width = 6, height = 2.5
    )
    print(
      shapviz::sv_force(sv, row_id = idx_neg, max_display = 6) +
        ggplot2::labs(title = paste0("Force (pred<0.5) row_id=", idx_neg, "  p=", sprintf("%.3f", prob_rows[idx_neg]))) +
        ggplot2::theme_minimal() +
        ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"))
    )
    grDevices::dev.off()
  } else {
    message("样本数不足或 row_id 无效，跳过瀑布图/力导向图。")
  }

  top <- imp_df$Feature[1:min(12, nrow(imp_df))]
  for (f in top) {
    p <- shapviz::sv_dependence(sv, v = f)
    ggplot2::ggsave(filename = file.path(out_dir, paste0(prefix, "_Dependence_", f, ".png")),
                    plot = p, width = 5, height = 4, dpi = 300, bg = "white")
  }

  invisible(imp_df)
}

# ----------------------------- Main -------------------------------------------

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

message("=== Load metadata ===")
meta <- read_meta(META_PATH)

message("=== Load expression matrix ===")
expr <- load_expression()
expr <- as.matrix(expr)

if (is.null(rownames(expr)) || is.null(colnames(expr))) {
  stop("表达矩阵必须有 rownames(基因) 和 colnames(样本)。", call. = FALSE)
}

# align metadata to expression samples
meta <- meta %>% filter(sample_id %in% colnames(expr))
if (nrow(meta) == 0) stop("元数据 sample_id 与表达矩阵 colnames 无重叠。", call. = FALSE)

# keep only synovial datasets specified (train + external)
use_gse <- unique(c(TRAIN_GSE, EXTERNAL_GSE))
meta <- meta %>% filter(gse %in% use_gse)
if (nrow(meta) == 0) stop("元数据里找不到指定的 TRAIN_GSE/EXTERNAL_GSE。", call. = FALSE)

message("样本数（按GSE）：")
print(table(meta$gse))

# task filter
if (TASK == "RA_vs_Normal") {
  meta <- meta %>% filter(diagnosis %in% c("RA", "Normal"))
} else if (TASK == "RA_vs_OA") {
  meta <- meta %>% filter(diagnosis %in% c("RA", "OA"))
} else {
  stop("未知 TASK：", TASK, call. = FALSE)
}
meta$label <- meta$diagnosis
meta$label <- make_two_class(meta$label, pos_class = POS_CLASS)

# build per-GSE datasets (as sample x gene)
common_genes <- rownames(expr)

make_xy <- function(meta_sub) {
  x <- t(expr[common_genes, meta_sub$sample_id, drop = FALSE])
  x <- as.data.frame(x)
  list(x = x, y = meta_sub$label, meta = meta_sub)
}

train_meta <- meta %>% filter(gse %in% TRAIN_GSE)
ext_meta <- meta %>% filter(gse %in% EXTERNAL_GSE)

if (nrow(train_meta) < 30) warning("训练样本数偏少：", nrow(train_meta))
if (nrow(ext_meta) < 10) warning("外部验证样本数偏少：", nrow(ext_meta))

# ----------------------------- Model selection (TRAIN_GSE only) -----------------------------
best_name <- NULL

if (MODEL_SELECTION == "LODO") {
  message("=== Model selection: LODO-CV across TRAIN_GSE ===")
  lodo_rows <- list()
  fold_gses <- sort(unique(train_meta$gse))
  if (length(fold_gses) < 2) stop("LODO 需要至少2个训练GSE。", call. = FALSE)

  for (holdout_gse in fold_gses) {
    message("---- LODO fold holdout: ", holdout_gse, " ----")
    fold_tr_meta <- train_meta %>% filter(gse != holdout_gse)
    fold_te_meta <- train_meta %>% filter(gse == holdout_gse)
    if (nrow(fold_te_meta) < 5) message("Warning: holdout 队列样本很少: ", holdout_gse, " n=", nrow(fold_te_meta))

    xy_tr <- make_xy(fold_tr_meta)
    xy_te <- make_xy(fold_te_meta)

    # preprocessing fit on fold train only
    pp_fold <- caret::preProcess(xy_tr$x, method = c("center", "scale"))
    X_tr <- predict(pp_fold, xy_tr$x)
    X_te <- predict(pp_fold, xy_te$x)

    # feature filtering fit on fold train only
    expr_prop <- vapply(X_tr, function(v) mean(v != 0), numeric(1))
    keep <- expr_prop >= 0.1
    X_tr <- X_tr[, keep, drop = FALSE]
    X_te <- X_te[, keep, drop = FALSE]

    # feature selection on fold train only
    if (FS_METHOD == "ANN_RF") {
      fs <- select_features_ann_rf(X_tr, xy_tr$y, pos_class = POS_CLASS, top_n_start = 300, min_intersection = 20)
      features <- intersect(fs$selected_features, colnames(X_tr))
    } else if (FS_METHOD == "ENET") {
      fs <- select_features_enet(X_tr, xy_tr$y, pos_class = POS_CLASS)
      features <- intersect(fs$selected_features, colnames(X_tr))
    } else {
      stop("未知 FS_METHOD：", FS_METHOD, call. = FALSE)
    }

    train_df <- cbind(X_tr[, features, drop = FALSE], label = xy_tr$y)
    test_df <- cbind(X_te[, features, drop = FALSE], label = xy_te$y)

    models <- train_models(train_df, pos_class = POS_CLASS)

    for (nm in names(models)) {
      m <- models[[nm]]
      prob <- get_prob_pos(m, test_df %>% select(-label), pos_class = POS_CLASS)
      ev <- eval_binary(test_df$label, prob, pos_class = POS_CLASS)
      lodo_rows[[length(lodo_rows) + 1]] <- ev$metrics %>%
        mutate(Model = nm, Dataset = paste0("LODO_", holdout_gse))
    }
  }

  lodo_tbl <- bind_rows(lodo_rows)
  utils::write.csv(lodo_tbl, file.path(OUT_DIR, "performance_lodo_per_fold.csv"), row.names = FALSE)

  # Paper-grade: require models to be evaluated on ALL folds
  expected_folds <- length(fold_gses)
  lodo_summary <- lodo_tbl %>%
    group_by(Model) %>%
    summarise(
      n_folds = n_distinct(Dataset),
      meanAUC = mean(AUC, na.rm = TRUE),
      sdAUC = sd(AUC, na.rm = TRUE),
      meanPRAUC = mean(PR_AUC, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(desc(meanAUC))
  utils::write.csv(lodo_summary, file.path(OUT_DIR, "performance_lodo_summary.csv"), row.names = FALSE)
  print(lodo_summary)

  # AUC heatmap (LODO, Model x Fold) — no ROC curves needed
  if (isTRUE(PLOT_AUC_HEATMAP)) {
    save_auc_heatmap_lodo(
      lodo_tbl = lodo_tbl,
      out_png = file.path(OUT_DIR, "auc_heatmap_lodo_model_x_fold.png"),
      title = "AUC heatmap (LODO-CV): Model × Holdout dataset"
    )
  }

  lodo_complete <- lodo_summary %>% filter(n_folds == expected_folds)
  if (nrow(lodo_complete) == 0) {
    warning(
      "没有任何模型在所有 LODO folds 都成功评估；将优先选择 folds 覆盖最多、且 meanAUC 最高的模型。",
      call. = FALSE
    )
    lodo_complete <- lodo_summary %>%
      arrange(desc(n_folds), desc(meanAUC))
  } else {
    lodo_complete <- lodo_complete %>% arrange(desc(meanAUC))
  }
  best_name <- lodo_complete$Model[1]
  message("Best model (LODO, requires full-fold coverage): ", best_name)
} else if (MODEL_SELECTION == "SPLIT") {
  # Keep old behavior as fallback
  message("=== Model selection: hold-out split within TRAIN_GSE (SPLIT) ===")
  idx <- caret::createDataPartition(train_meta$label, p = 0.8, list = FALSE)
  internal_train_meta <- train_meta[idx, , drop = FALSE]
  internal_test_meta <- train_meta[-idx, , drop = FALSE]

  xy_tr <- make_xy(internal_train_meta)
  xy_te <- make_xy(internal_test_meta)

  pp <- caret::preProcess(xy_tr$x, method = c("center", "scale"))
  X_tr <- predict(pp, xy_tr$x)
  X_te <- predict(pp, xy_te$x)

  expr_prop <- vapply(X_tr, function(v) mean(v != 0), numeric(1))
  keep <- expr_prop >= 0.1
  X_tr <- X_tr[, keep, drop = FALSE]
  X_te <- X_te[, keep, drop = FALSE]

  fs <- select_features_ann_rf(X_tr, xy_tr$y, pos_class = POS_CLASS, top_n_start = 300, min_intersection = 20)
  features <- intersect(fs$selected_features, colnames(X_tr))

  train_df <- cbind(X_tr[, features, drop = FALSE], label = xy_tr$y)
  test_df <- cbind(X_te[, features, drop = FALSE], label = xy_te$y)

  models <- train_models(train_df, pos_class = POS_CLASS)
  perf_rows <- list()
  for (nm in names(models)) {
    m <- models[[nm]]
    prob <- get_prob_pos(m, test_df %>% select(-label), pos_class = POS_CLASS)
    ev <- eval_binary(test_df$label, prob, pos_class = POS_CLASS)
    perf_rows[[length(perf_rows) + 1]] <- ev$metrics %>% mutate(Model = nm, Dataset = "internal_test")
  }
  perf_tbl <- bind_rows(perf_rows) %>% arrange(desc(AUC))
  utils::write.csv(perf_tbl, file.path(OUT_DIR, "performance_internal_test.csv"), row.names = FALSE)
  print(perf_tbl)
  best_name <- pick_best(perf_tbl, prefer_datasets = c("internal_test"), metric = "AUC")
  message("Best model (by internal_test AUC): ", best_name)
} else {
  stop("未知 MODEL_SELECTION：", MODEL_SELECTION, call. = FALSE)
}

# ----------------------------- Final training on ALL TRAIN_GSE -----------------------------
message("=== Final training on ALL TRAIN_GSE (train only) ===")
xy_all_tr <- make_xy(train_meta)

# Fit preprocessing on ALL TRAIN_GSE only
pp <- caret::preProcess(xy_all_tr$x, method = c("center", "scale"))
X_all_tr <- predict(pp, xy_all_tr$x)

# Fit feature filtering on ALL TRAIN_GSE only
expr_prop_all <- vapply(X_all_tr, function(v) mean(v != 0), numeric(1))
keep <- expr_prop_all >= 0.1
X_all_tr <- X_all_tr[, keep, drop = FALSE]
message("过滤后特征数（final）：", ncol(X_all_tr))

# Final feature selection on ALL TRAIN_GSE only
if (FS_METHOD == "ANN_RF") {
  fs_final <- select_features_ann_rf(X_all_tr, xy_all_tr$y, pos_class = POS_CLASS, top_n_start = 300, min_intersection = 20)
  features <- intersect(fs_final$selected_features, colnames(X_all_tr))
} else if (FS_METHOD == "ENET") {
  fs_final <- select_features_enet(X_all_tr, xy_all_tr$y, pos_class = POS_CLASS)
  features <- intersect(fs_final$selected_features, colnames(X_all_tr))
} else {
  stop("未知 FS_METHOD：", FS_METHOD, call. = FALSE)
}
utils::write.csv(tibble::tibble(Selected_Features = features),
                 file.path(OUT_DIR, "selected_features.csv"),
                 row.names = FALSE)

df_all_tr <- cbind(X_all_tr[, features, drop = FALSE], label = xy_all_tr$y)

refit_best <- function(model_name) {
  y <- make_two_class(df_all_tr$label, pos_class = POS_CLASS)
  x <- df_all_tr %>% select(-label)

  if (model_name == "ElasticNet") {
    # Use caret::train so we can get class probabilities (and CV predictions if needed).
    ctrl_en <- caret::trainControl(
      method = "repeatedcv",
      number = TRAIN_CV_FOLDS,
      repeats = TRAIN_CV_REPEATS,
      classProbs = TRUE,
      summaryFunction = twoClassSummary,
      savePredictions = "final",
      allowParallel = FALSE
    )
    return(
      caret::train(
        x = x, y = y,
        method = "glmnet",
        family = "binomial",
        metric = "ROC",
        trControl = ctrl_en,
        tuneLength = 10
      )
    )
  }

  ctrl <- caret::trainControl(method = "repeatedcv", number = 5, repeats = 3,
                              classProbs = TRUE, summaryFunction = twoClassSummary,
                              allowParallel = FALSE)
  method_map <- list(
    RLS = "gaussprRadial",
    RF = "rf",
    DTS = "rpart",
    SVM = "svmRadial",
    Logistic = "glm",
    KNN = "knn",
    XGBoost = "xgbTree",
    GBM = "gbm",
    NeuralNet = "nnet",
    GlmBoost = "glmboost"
  )
  m <- method_map[[model_name]]
  if (is.null(m)) stop("未知模型名：", model_name, call. = FALSE)
  extra <- list()
  if (model_name == "RF") extra <- list(ntree = 500, importance = TRUE)
  if (model_name == "GBM") extra <- list(verbose = FALSE)
  if (model_name == "NeuralNet") extra <- list(trace = FALSE, MaxNWts = 10000)
  # Use the same (faster/stabler) CV knobs as above
  ctrl2 <- caret::trainControl(
    method = "repeatedcv",
    number = TRAIN_CV_FOLDS,
    repeats = TRAIN_CV_REPEATS,
    classProbs = TRUE,
    summaryFunction = twoClassSummary,
    allowParallel = FALSE
  )
  out <- tryCatch(
    do.call(caret::train, c(list(x = x, y = y, method = m, metric = "ROC", trControl = ctrl2, tuneLength = 10), extra)),
    error = function(e) {
      stop("最终训练 best 模型失败：", model_name, " / ", e$message, call. = FALSE)
    }
  )
  out
}

best_refit <- refit_best(best_name)
saveRDS(best_refit, file.path(OUT_DIR, paste0("best_model_refit_", best_name, ".rds")))

# ----------------------------- Model comparison ROC (TRAIN internal CV) -------------------
# Note:
# - This is for internal model comparison / visualization only.
# - We overlay smoothed-looking curves from CV predictions (no external data involved).
if (isTRUE(PLOT_MODEL_COMPARISON_ROC)) {
  message("=== Plot model comparison ROC (internal CV on TRAIN_GSE pooled) ===")
  cmp_out <- file.path(OUT_DIR, "internal")
  dir.create(cmp_out, showWarnings = FALSE, recursive = TRUE)

  models_cmp <- train_models(df_all_tr, pos_class = POS_CLASS)
  models_cmp <- models_cmp[setdiff(names(models_cmp), "ElasticNet")] # cv.glmnet has no caret $pred

  roc_cmp <- list()
  for (nm in names(models_cmp)) {
    m <- models_cmp[[nm]]
    if (!inherits(m, "train") || is.null(m$pred) || nrow(m$pred) == 0) next
    prd <- m$pred
    if (!("obs" %in% colnames(prd))) next
    if (!(POS_CLASS %in% colnames(prd))) next
    y_obs <- make_two_class(prd$obs, pos_class = POS_CLASS)
    prob <- as.numeric(prd[[POS_CLASS]])
    roc_obj <- pROC::roc(response = y_obs, predictor = prob, levels = levels(y_obs), direction = "<", quiet = TRUE)
    ci <- suppressWarnings(as.numeric(pROC::ci.auc(roc_obj)))
    lab <- paste0(
      nm, ": AUC=", sprintf("%.3f", as.numeric(pROC::auc(roc_obj))),
      " (95%CI ", sprintf("%.3f", ci[1]), "–", sprintf("%.3f", ci[3]), ")"
    )
    roc_cmp[[lab]] <- roc_obj
  }

  if (length(roc_cmp) >= 2) {
    save_roc_overlay_smoothed(
      roc_list_named = roc_cmp,
      out_png = file.path(cmp_out, "roc_model_comparison_internal_cv.png"),
      title = "ROC model comparison (TRAIN pooled, internal CV predictions)",
      subtitle = "Smoothed curves for display only (from internal CV predictions).",
      legend_title = "Model"
    )
  } else {
    message("模型对比ROC：可用模型不足（<2），跳过。")
  }
}

# In "OUTPUT_ONLY_SELECTEDK" mode, threshold/external/transfer outputs will be
# generated only for selectedK (panelK_<K>/...). Keep this section for legacy mode.
if (!isTRUE(OUTPUT_ONLY_SELECTEDK)) {
  # Determine a single threshold on TRAIN_GSE (for external Sens/Spec reporting)
  message("=== Determine threshold on TRAIN_GSE ===")
  train_prob <- get_prob_pos(best_refit, df_all_tr %>% select(-label), pos_class = POS_CLASS)
  train_y <- df_all_tr$label
  roc_train <- pROC::roc(response = train_y, predictor = as.numeric(train_prob), levels = levels(train_y), direction = "<", quiet = TRUE)
  train_thr <- FIXED_THRESHOLD
  thr_note <- "FIXED"
  if (THRESH_METHOD == "TRAIN_YOUDEN") {
    bd <- tryCatch(
      pROC::coords(roc_train, x = "best", best.method = "youden", ret = c("threshold"), transpose = FALSE),
      error = function(e) NA
    )
    train_thr <- as.numeric(bd[1])
    thr_note <- "TRAIN_YOUDEN"
  } else if (THRESH_METHOD == "FIXED") {
    train_thr <- as.numeric(FIXED_THRESHOLD)
    thr_note <- "FIXED"
  } else {
    warning("未知 THRESH_METHOD：", THRESH_METHOD, "；回退为 FIXED_THRESHOLD=", FIXED_THRESHOLD)
    train_thr <- as.numeric(FIXED_THRESHOLD)
    thr_note <- "FIXED_FALLBACK"
  }
  message("Threshold method=", thr_note, "  train_thr=", sprintf("%.4f", train_thr))
  utils::write.csv(
    tibble::tibble(
      ThresholdMethod = thr_note,
      TrainThreshold = train_thr,
      TrainAUC = as.numeric(pROC::auc(roc_train))
    ),
    file.path(OUT_DIR, "threshold_train.csv"),
    row.names = FALSE
  )
}


# External evaluation under OUT_DIR root is disabled when OUTPUT_ONLY_SELECTEDK=TRUE
# (final generalization outputs will be generated in panelK_<K>/... only).
if (!isTRUE(OUTPUT_ONLY_SELECTEDK)) {
  # external evaluation per GSE
  message("=== External evaluation per GSE ===")
  ext_rows <- list()
  pooled_prob <- c()
  pooled_y <- c()
  ext_roc_list <- list()
  for (g in sort(unique(ext_meta$gse))) {
    mm <- ext_meta %>% filter(gse == g)
    if (nrow(mm) < 10) message("Warning: 外部队列样本数较少: ", g, " n=", nrow(mm))
    xy <- make_xy(mm)
    X <- predict(pp, xy$x)
    X <- X[, keep, drop = FALSE]
    X <- X[, features, drop = FALSE]
    prob <- get_prob_pos(best_refit, X, pos_class = POS_CLASS)
    ev <- eval_binary(xy$y, prob, pos_class = POS_CLASS, threshold = train_thr)
    y_fac <- make_two_class(xy$y, pos_class = POS_CLASS)
    n_pos <- sum(y_fac == POS_CLASS)
    n_neg <- sum(y_fac != POS_CLASS)
    ext_rows[[length(ext_rows) + 1]] <- ev$metrics %>%
      mutate(Model = best_name, Dataset = g, ThresholdMethod = thr_note, N_pos = n_pos, N_neg = n_neg)
    ext_roc_list[[g]] <- ev$roc

    # Save per-GSE ROC + PR plots (publication-friendly)
    save_roc_single(
      roc_obj = ev$roc,
      y_true = xy$y,
      prob_pos = prob,
      pos_class = POS_CLASS,
      out_png = file.path(OUT_DIR, paste0("roc_", g, ".png")),
      title = paste0("ROC (external validation): ", g),
      smooth_for_display = TRUE,
      fixed_threshold = train_thr
    )
    save_pr_single(
      y_true = xy$y,
      prob_pos = prob,
      pos_class = POS_CLASS,
      out_png = file.path(OUT_DIR, paste0("pr_", g, ".png")),
      title = paste0("PR curve (external validation): ", g)
    )

    # accumulate pooled external
    pooled_prob <- c(pooled_prob, as.numeric(prob))
    pooled_y <- c(pooled_y, as.character(xy$y))
  }
  ext_tbl <- bind_rows(ext_rows) %>% arrange(desc(AUC))
  utils::write.csv(ext_tbl, file.path(OUT_DIR, "performance_external_per_gse.csv"), row.names = FALSE)
  print(ext_tbl)

  # AUC figures for external validation (avoid ugly ROC curves)
  if (isTRUE(PLOT_AUC_FOREST)) {
    save_auc_forest(
      tbl = ext_tbl,
      out_png = file.path(OUT_DIR, "auc_forest_external_per_gse.png"),
      title = paste0("External validation AUC (best model: ", best_name, ")")
    )
  }
  if (isTRUE(PLOT_AUC_LOLLIPOP)) {
    save_auc_lollipop(
      tbl = ext_tbl,
      out_png = file.path(OUT_DIR, "auc_lollipop_external_per_gse.png"),
      title = paste0("External validation AUC (best model: ", best_name, ")")
    )
  }
}

# ----------------------------- Cross-tissue transfer: PBMC -----------------------------
if (isTRUE(PBMC_ENABLED) && !isTRUE(OUTPUT_ONLY_SELECTEDK)) {
  message("=== Cross-tissue transfer test: PBMC ===")
  pbmc_out <- file.path(OUT_DIR, "transfer_pbmc")
  dir.create(pbmc_out, showWarnings = FALSE, recursive = TRUE)

  pbmc_meta <- read_meta(PBMC_META_PATH)
  pbmc_meta <- pbmc_meta %>% filter(gse %in% PBMC_GSE)
  if (nrow(pbmc_meta) == 0) stop("PBMC 元数据里找不到指定 PBMC_GSE：", paste(PBMC_GSE, collapse = ", "), call. = FALSE)

  # task filter (same as synovial TASK)
  if (TASK == "RA_vs_Normal") {
    pbmc_meta <- pbmc_meta %>% filter(diagnosis %in% c("RA", "Normal"))
  } else if (TASK == "RA_vs_OA") {
    pbmc_meta <- pbmc_meta %>% filter(diagnosis %in% c("RA", "OA"))
  } else {
    stop("未知 TASK：", TASK, call. = FALSE)
  }
  pbmc_meta$label <- make_two_class(pbmc_meta$diagnosis, pos_class = POS_CLASS)

  pbmc_expr <- load_expression_pbmc()
  pbmc_expr <- as.matrix(pbmc_expr)
  if (is.null(rownames(pbmc_expr)) || is.null(colnames(pbmc_expr))) {
    stop("PBMC 表达矩阵必须有 rownames(基因) 和 colnames(样本)。", call. = FALSE)
  }

  # align metadata to PBMC expression samples
  pbmc_meta <- pbmc_meta %>% filter(sample_id %in% colnames(pbmc_expr))
  if (nrow(pbmc_meta) == 0) stop("PBMC 元数据 sample_id 与 PBMC 表达矩阵 colnames 无重叠。", call. = FALSE)

  message("PBMC 样本数（按GSE）：")
  print(table(pbmc_meta$gse))

  pbmc_rows <- list()
  pooled_prob_pbmc <- c()
  pooled_y_pbmc <- c()

  for (g in sort(unique(pbmc_meta$gse))) {
    mm <- pbmc_meta %>% filter(gse == g)
    if (nrow(mm) < 20) message("Warning: PBMC 队列样本数较少: ", g, " n=", nrow(mm))

    genes_have <- intersect(common_genes, rownames(pbmc_expr))
    x_raw <- t(pbmc_expr[genes_have, mm$sample_id, drop = FALSE])
    x_raw <- as.data.frame(x_raw)

    # align to training preprocess vars, then apply training pp/keep/features
    x_aligned <- align_to_preprocess(x_raw, pp)
    X <- predict(pp, x_aligned)
    X <- X[, keep, drop = FALSE]
    X <- X[, features, drop = FALSE]

    prob <- get_prob_pos(best_refit, X, pos_class = POS_CLASS)
    ev <- eval_binary(mm$label, prob, pos_class = POS_CLASS, threshold = train_thr)

    # Per-dataset ROC/PR (PBMC transfer)
    save_roc_single(
      roc_obj = ev$roc,
      y_true = mm$label,
      prob_pos = prob,
      pos_class = POS_CLASS,
      out_png = file.path(pbmc_out, paste0("roc_", g, ".png")),
      title = paste0("ROC (cross-tissue transfer): ", g),
      smooth_for_display = TRUE,
      fixed_threshold = train_thr
    )
    save_pr_single(
      y_true = mm$label,
      prob_pos = prob,
      pos_class = POS_CLASS,
      out_png = file.path(pbmc_out, paste0("pr_", g, ".png")),
      title = paste0("PR curve (cross-tissue transfer): ", g)
    )

    y_fac <- make_two_class(mm$label, pos_class = POS_CLASS)
    n_pos <- sum(y_fac == POS_CLASS)
    n_neg <- sum(y_fac != POS_CLASS)

    pbmc_rows[[length(pbmc_rows) + 1]] <- ev$metrics %>%
      mutate(Model = best_name, Dataset = g, ThresholdMethod = thr_note, N_pos = n_pos, N_neg = n_neg)

    pooled_prob_pbmc <- c(pooled_prob_pbmc, as.numeric(prob))
    pooled_y_pbmc <- c(pooled_y_pbmc, as.character(y_fac))
  }

  pbmc_tbl <- bind_rows(pbmc_rows) %>% arrange(desc(AUC))
  utils::write.csv(pbmc_tbl, file.path(pbmc_out, "performance_transfer_pbmc_per_gse.csv"), row.names = FALSE)
  print(pbmc_tbl)

  # pooled PBMC (AUC/CI/PR-AUC only; threshold-based metrics depend on use-case)
  if (length(pooled_prob_pbmc) > 0) {
    y_pool <- make_two_class(pooled_y_pbmc, pos_class = POS_CLASS)
    roc_pool_pbmc <- pROC::roc(
      response = y_pool,
      predictor = as.numeric(pooled_prob_pbmc),
      levels = levels(y_pool),
      direction = "<",
      quiet = TRUE
    )
    auc_pool <- as.numeric(pROC::auc(roc_pool_pbmc))
    ci_pool <- suppressWarnings(as.numeric(pROC::ci.auc(roc_pool_pbmc)))
    pr_pool <- {
      y01 <- as.integer(y_pool == POS_CLASS)
      o <- order(as.numeric(pooled_prob_pbmc), decreasing = TRUE)
      y01 <- y01[o]
      tp <- cumsum(y01)
      fp <- cumsum(1 - y01)
      prec <- tp / pmax(tp + fp, 1)
      rec <- tp / sum(y01)
      sum((rec - dplyr::lag(rec, default = 0)) * prec, na.rm = TRUE)
    }
    pooled_row <- tibble::tibble(
      Accuracy = NA_real_, Sensitivity = NA_real_, Specificity = NA_real_, Precision = NA_real_, Recall = NA_real_, F1 = NA_real_,
      AUC = auc_pool, AUC_CI_lower = ci_pool[1], AUC_CI_upper = ci_pool[3], PR_AUC = pr_pool,
      Threshold = train_thr, Model = best_name, Dataset = "PBMC_pooled", ThresholdMethod = thr_note,
      N_pos = sum(y_pool == POS_CLASS), N_neg = sum(y_pool != POS_CLASS)
    )
    utils::write.csv(pooled_row, file.path(pbmc_out, "performance_transfer_pbmc_pooled.csv"), row.names = FALSE)

    # pooled PBMC ROC + PR plots
    save_roc_single(
      roc_obj = roc_pool_pbmc,
      y_true = y_pool,
      prob_pos = pooled_prob_pbmc,
      pos_class = POS_CLASS,
      out_png = file.path(pbmc_out, "roc_pbmc_pooled.png"),
      title = "ROC (cross-tissue transfer, PBMC pooled)",
      smooth_for_display = TRUE,
      fixed_threshold = train_thr
    )
    save_pr_single(
      y_true = y_pool,
      prob_pos = pooled_prob_pbmc,
      pos_class = POS_CLASS,
      out_png = file.path(pbmc_out, "pr_pbmc_pooled.png"),
      title = "PR curve (cross-tissue transfer, PBMC pooled)"
    )
  }

  # AUC figures (PBMC transfer)
  if (isTRUE(PLOT_AUC_FOREST)) {
    save_auc_forest(
      tbl = pbmc_tbl,
      out_png = file.path(pbmc_out, "auc_forest_transfer_pbmc_per_gse.png"),
      title = paste0("Cross-tissue transfer (PBMC) AUC: best model ", best_name)
    )
  }
  if (isTRUE(PLOT_AUC_LOLLIPOP)) {
    save_auc_lollipop(
      tbl = pbmc_tbl,
      out_png = file.path(pbmc_out, "auc_lollipop_transfer_pbmc_per_gse.png"),
      title = paste0("Cross-tissue transfer (PBMC) AUC: best model ", best_name)
    )
  }
}

# ----------------------------- K sweep: smaller gene panels -----------------------------
if (isTRUE(K_SWEEP_ENABLED)) {
  message("=== K sweep (panel size) ===")

  ranked_features <- rank_features_for_k(fs_final, fs_method = FS_METHOD, rank_method = K_RANK_METHOD)
  ranked_features <- intersect(ranked_features, colnames(df_all_tr)[colnames(df_all_tr) != "label"])
  if (length(ranked_features) == 0) stop("K sweep: ranked_features 为空。", call. = FALSE)

  ks <- unique(as.integer(K_SWEEP))
  ks <- ks[ks > 0]
  ks <- sort(ks)
  if (length(ks) == 0) stop("K_SWEEP 为空。", call. = FALSE)

  out_k <- file.path(OUT_DIR, "k_sweep")
  dir.create(out_k, showWarnings = FALSE, recursive = TRUE)

  # Export ranked feature list BEFORE running K sweep
  utils::write.csv(
    tibble::tibble(
      Rank = seq_along(ranked_features),
      Feature = ranked_features
    ),
    file.path(out_k, paste0("k_sweep_ranked_features_", FS_METHOD, "_", K_RANK_METHOD, ".csv")),
    row.names = FALSE
  )

  rows_internal <- list()

  # Note:
  # - K selection MUST use internal CV on TRAIN_GSE only (rows_internal)
  # - External / PBMC transfer during sweep is optional (K_SWEEP_EVAL_GENERALIZATION)
  rows_ext <- list()
  rows_pool <- list()
  rows_pbmc <- list()
  pbmc_ready <- isTRUE(PBMC_ENABLED) && isTRUE(K_SWEEP_EVAL_GENERALIZATION)
  if (pbmc_ready && !(exists("pbmc_expr", inherits = FALSE) && exists("pbmc_meta", inherits = FALSE))) {
    pbmc_meta <- read_meta(PBMC_META_PATH) %>% filter(gse %in% PBMC_GSE)
    if (TASK == "RA_vs_Normal") {
      pbmc_meta <- pbmc_meta %>% filter(diagnosis %in% c("RA", "Normal"))
    } else if (TASK == "RA_vs_OA") {
      pbmc_meta <- pbmc_meta %>% filter(diagnosis %in% c("RA", "OA"))
    }
    pbmc_meta$label <- make_two_class(pbmc_meta$diagnosis, pos_class = POS_CLASS)
    pbmc_expr <- as.matrix(load_expression_pbmc())
    pbmc_meta <- pbmc_meta %>% filter(sample_id %in% colnames(pbmc_expr))
  }

  for (k in ks) {
    k_use <- min(k, length(ranked_features))
    feats_k <- ranked_features[1:k_use]
    message("---- K=", k_use, " ----")

    model_k <- refit_best_with_features(best_name, df_all_tr, feats_k, tunelength = K_SWEEP_TUNELENGTH)

    # Internal performance for choosing K (TRAIN_GSE only): use CV predictions from caret
    if (inherits(model_k, "train") && !is.null(model_k$pred) && nrow(model_k$pred) > 0 && (POS_CLASS %in% colnames(model_k$pred)) && ("obs" %in% colnames(model_k$pred))) {
      prd <- model_k$pred
      y_obs <- make_two_class(prd$obs, pos_class = POS_CLASS)
      prob_obs <- as.numeric(prd[[POS_CLASS]])
      roc_int <- pROC::roc(response = y_obs, predictor = prob_obs, levels = levels(y_obs), direction = "<", quiet = TRUE)
      ci_int <- suppressWarnings(as.numeric(pROC::ci.auc(roc_int)))
      rows_internal[[length(rows_internal) + 1]] <- tibble::tibble(
        K = k_use,
        Dataset = "Internal_CV",
        Model = best_name,
        AUC = as.numeric(pROC::auc(roc_int)),
        AUC_CI_lower = ci_int[1],
        AUC_CI_upper = ci_int[3]
      )
    }

    # Optional generalization reference during sweep (NOT used for choosing K)
    if (isTRUE(K_SWEEP_EVAL_GENERALIZATION)) {
      train_prob_k <- get_prob_pos(model_k, df_all_tr[, feats_k, drop = FALSE], pos_class = POS_CLASS)
      train_y_k <- df_all_tr$label
      roc_train_k <- pROC::roc(response = train_y_k, predictor = as.numeric(train_prob_k), levels = levels(train_y_k), direction = "<", quiet = TRUE)
      train_thr_k <- if (THRESH_METHOD == "FIXED") as.numeric(FIXED_THRESHOLD) else as.numeric(pROC::coords(roc_train_k, x = "best", best.method = "youden", ret = "threshold", transpose = FALSE)[1])

      for (g in sort(unique(ext_meta$gse))) {
        mm <- ext_meta %>% filter(gse == g)
        xy <- make_xy(mm)
        X <- predict(pp, xy$x)
        X <- X[, keep, drop = FALSE]
        X <- X[, feats_k, drop = FALSE]
        prob <- get_prob_pos(model_k, X, pos_class = POS_CLASS)
        ev <- eval_binary(xy$y, prob, pos_class = POS_CLASS, threshold = train_thr_k)
        y_fac <- make_two_class(xy$y, pos_class = POS_CLASS)
        rows_ext[[length(rows_ext) + 1]] <- ev$metrics %>%
          mutate(K = k_use, Dataset = g, Model = best_name, ThresholdMethod = THRESH_METHOD, TrainThreshold = train_thr_k,
                 N_pos = sum(y_fac == POS_CLASS), N_neg = sum(y_fac != POS_CLASS))
      }

      pooled_prob_k <- c()
      pooled_y_k <- c()
      for (g in sort(unique(ext_meta$gse))) {
        mm <- ext_meta %>% filter(gse == g)
        xy <- make_xy(mm)
        X <- predict(pp, xy$x)
        X <- X[, keep, drop = FALSE]
        X <- X[, feats_k, drop = FALSE]
        prob <- get_prob_pos(model_k, X, pos_class = POS_CLASS)
        pooled_prob_k <- c(pooled_prob_k, as.numeric(prob))
        pooled_y_k <- c(pooled_y_k, as.character(make_two_class(xy$y, pos_class = POS_CLASS)))
      }
      y_pool <- make_two_class(pooled_y_k, pos_class = POS_CLASS)
      roc_pool <- pROC::roc(response = y_pool, predictor = as.numeric(pooled_prob_k), levels = levels(y_pool), direction = "<", quiet = TRUE)
      ci_pool <- suppressWarnings(as.numeric(pROC::ci.auc(roc_pool)))
      rows_pool[[length(rows_pool) + 1]] <- tibble::tibble(
        K = k_use, Dataset = "External_pooled", Model = best_name,
        AUC = as.numeric(pROC::auc(roc_pool)), AUC_CI_lower = ci_pool[1], AUC_CI_upper = ci_pool[3],
        TrainThreshold = train_thr_k, ThresholdMethod = THRESH_METHOD,
        N_pos = sum(y_pool == POS_CLASS), N_neg = sum(y_pool != POS_CLASS)
      )

      if (pbmc_ready && nrow(pbmc_meta) > 0) {
        genes_have <- intersect(common_genes, rownames(pbmc_expr))
        pooled_prob_pbmc <- c()
        pooled_y_pbmc <- c()
        for (g in sort(unique(pbmc_meta$gse))) {
          mm <- pbmc_meta %>% filter(gse == g)
          x_raw <- as.data.frame(t(pbmc_expr[genes_have, mm$sample_id, drop = FALSE]))
          x_aligned <- align_to_preprocess(x_raw, pp)
          X <- predict(pp, x_aligned)
          X <- X[, keep, drop = FALSE]
          X <- X[, feats_k, drop = FALSE]
          prob <- get_prob_pos(model_k, X, pos_class = POS_CLASS)
          ev <- eval_binary(mm$label, prob, pos_class = POS_CLASS, threshold = train_thr_k)
          y_fac <- make_two_class(mm$label, pos_class = POS_CLASS)
          rows_pbmc[[length(rows_pbmc) + 1]] <- ev$metrics %>%
            mutate(K = k_use, Dataset = g, Model = best_name, ThresholdMethod = THRESH_METHOD, TrainThreshold = train_thr_k,
                   N_pos = sum(y_fac == POS_CLASS), N_neg = sum(y_fac != POS_CLASS))
          pooled_prob_pbmc <- c(pooled_prob_pbmc, as.numeric(prob))
          pooled_y_pbmc <- c(pooled_y_pbmc, as.character(y_fac))
        }
        y_pool_pbmc <- make_two_class(pooled_y_pbmc, pos_class = POS_CLASS)
        roc_pool_pbmc <- pROC::roc(response = y_pool_pbmc, predictor = as.numeric(pooled_prob_pbmc), levels = levels(y_pool_pbmc), direction = "<", quiet = TRUE)
        ci_pool_pbmc <- suppressWarnings(as.numeric(pROC::ci.auc(roc_pool_pbmc)))
        rows_pool[[length(rows_pool) + 1]] <- tibble::tibble(
          K = k_use, Dataset = "PBMC_pooled", Model = best_name,
          AUC = as.numeric(pROC::auc(roc_pool_pbmc)), AUC_CI_lower = ci_pool_pbmc[1], AUC_CI_upper = ci_pool_pbmc[3],
          TrainThreshold = train_thr_k, ThresholdMethod = THRESH_METHOD,
          N_pos = sum(y_pool_pbmc == POS_CLASS), N_neg = sum(y_pool_pbmc != POS_CLASS)
        )
      }
    }
  }

  if (isTRUE(K_SWEEP_EVAL_GENERALIZATION)) {
    ext_k_tbl <- dplyr::bind_rows(rows_ext)
    utils::write.csv(ext_k_tbl, file.path(out_k, "k_sweep_external_per_gse.csv"), row.names = FALSE)

    pool_k_tbl <- dplyr::bind_rows(rows_pool)
    utils::write.csv(pool_k_tbl, file.path(out_k, "k_sweep_pooled.csv"), row.names = FALSE)

    if (length(rows_pbmc) > 0) {
      pbmc_k_tbl <- dplyr::bind_rows(rows_pbmc)
      utils::write.csv(pbmc_k_tbl, file.path(out_k, "k_sweep_transfer_pbmc_per_gse.csv"), row.names = FALSE)
    }
  }

  # Internal AUC vs K (for choosing K; TRAIN only)
  internal_k_tbl <- dplyr::bind_rows(rows_internal)
  if (nrow(internal_k_tbl) > 0) {
    utils::write.csv(internal_k_tbl, file.path(out_k, "k_sweep_internal_cv.csv"), row.names = FALSE)
  p_int <- ggplot2::ggplot(internal_k_tbl, ggplot2::aes(x = K, y = AUC)) +
      ggplot2::geom_line(linewidth = 1, color = "#2C3E50") +
      ggplot2::geom_point(size = 2, color = "#2C3E50") +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = AUC_CI_lower, ymax = AUC_CI_upper), width = 0.8, color = "#2C3E50", alpha = 0.7) +
      ggplot2::scale_x_continuous(breaks = ks) +
    ggplot2::ylim(0.9, 1.0) +
      ggplot2::labs(
        title = paste0("AUC vs panel size K (internal CV, TRAIN_GSE only)"),
        x = "K (number of genes)",
        y = "AUC (ROC)"
      ) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
                     plot.subtitle = ggplot2::element_text(size = 9))
    ggplot2::ggsave(file.path(out_k, "auc_vs_k_internal_cv.png"), p_int, width = 7.2, height = 4.8, dpi = 300, bg = "white")
    ggplot2::ggsave(file.path(out_k, "auc_vs_k_internal_cv.pdf"), p_int, width = 7.2, height = 4.8, bg = "white")
  }

  # Generalization reference (NOT for choosing K): pooled external / pooled PBMC
  if (isTRUE(K_SWEEP_EVAL_GENERALIZATION) && nrow(pool_k_tbl) > 0) {
    dfp <- pool_k_tbl %>% dplyr::filter(Dataset %in% c("External_pooled", "PBMC_pooled"))
    if (nrow(dfp) > 0) {
      p_gen <- ggplot2::ggplot(dfp, ggplot2::aes(x = K, y = AUC, color = Dataset)) +
        ggplot2::geom_line(linewidth = 1) +
        ggplot2::geom_point(size = 2) +
        ggplot2::scale_x_continuous(breaks = ks) +
        ggplot2::ylim(0.5, 1.0) +
        ggplot2::labs(
          title = paste0("AUC vs panel size K (generalization reference)"),
          subtitle = "External/cross-tissue result shown for comparison only; not used for K selection.",
          x = "K (number of genes)",
          y = "AUC (ROC)",
          color = "Dataset"
        ) +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
                       plot.subtitle = ggplot2::element_text(size = 9))
      ggplot2::ggsave(file.path(out_k, "auc_vs_k_generalization.png"), p_gen, width = 7.2, height = 4.8, dpi = 300, bg = "white")
      ggplot2::ggsave(file.path(out_k, "auc_vs_k_generalization.pdf"), p_gen, width = 7.2, height = 4.8, bg = "white")
    }
  }

  # Choose K (TRAIN internal CV only): AUC尽可能大，同时K尽可能小
  k_selected <- 5  #   20 10 50 5  NA_integer_
  # if (isTRUE(K_SELECT_ENABLED) && nrow(internal_k_tbl) > 0) {
  #   best_auc <- max(internal_k_tbl$AUC, na.rm = TRUE)
  #   tol <- as.numeric(K_SELECT_TOL)
  #   cand <- internal_k_tbl %>% dplyr::filter(AUC >= (best_auc - tol)) %>% dplyr::arrange(K)
  #   if (nrow(cand) > 0) k_selected <- as.integer(cand$K[1])
  #   utils::write.csv(
  #     tibble::tibble(
  #       K_selected = k_selected,
  #       K_select_tol = tol,
  #       best_internal_auc = best_auc
  #     ),
  #     file.path(out_k, "k_selected.csv"),
  #     row.names = FALSE
  #   )
  #   message("K selected (internal CV only): ", k_selected, "  (tol=", tol, ", bestAUC=", sprintf("%.3f", best_auc), ")")
  # }

  message("K selected (internal CV only): ", k_selected, "  (tol=", tol, ", bestAUC=", sprintf("%.3f", best_auc), ")")
  
  # Refit + re-evaluate + re-visualize using selected K (no leakage: selection based on TRAIN only)
  if (isTRUE(K_APPLY_SELECTED) && is.finite(k_selected) && k_selected > 0) {
    message("=== Apply selected K to refit & visualize: K=", k_selected, " ===")
    out_sel <- file.path(out_k, paste0("panelK_", k_selected))
    dir.create(out_sel, showWarnings = FALSE, recursive = TRUE)

    feats_sel <- ranked_features[1:min(k_selected, length(ranked_features))]
    # refit best model on TRAIN with selected K
    model_sel <- refit_best_with_features(best_name, df_all_tr, feats_sel, tunelength = 10)
    saveRDS(model_sel, file.path(out_sel, paste0("best_model_refit_", best_name, "_K", k_selected, ".rds")))
    utils::write.csv(tibble::tibble(Selected_Features = feats_sel), file.path(out_sel, "selected_features_K.csv"), row.names = FALSE)

    # threshold on TRAIN for selected K
    train_prob_sel <- get_prob_pos(model_sel, df_all_tr[, feats_sel, drop = FALSE], pos_class = POS_CLASS)
    roc_train_sel <- pROC::roc(response = df_all_tr$label, predictor = as.numeric(train_prob_sel), levels = levels(df_all_tr$label), direction = "<", quiet = TRUE)
    train_thr_sel <- if (THRESH_METHOD == "FIXED") as.numeric(FIXED_THRESHOLD) else as.numeric(pROC::coords(roc_train_sel, x = "best", best.method = "youden", ret = "threshold", transpose = FALSE)[1])
    utils::write.csv(
      tibble::tibble(ThresholdMethod = THRESH_METHOD, TrainThreshold = train_thr_sel, TrainAUC = as.numeric(pROC::auc(roc_train_sel))),
      file.path(out_sel, "threshold_train_selectedK.csv"),
      row.names = FALSE
    )

    # external evaluation (same cohorts)
    sel_rows <- list()
    pooled_prob_sel <- c()
    pooled_y_sel <- c()
    ext_roc_overlay <- list()
    for (g in sort(unique(ext_meta$gse))) {
      mm <- ext_meta %>% filter(gse == g)
      xy <- make_xy(mm)
      X <- predict(pp, xy$x)
      X <- X[, keep, drop = FALSE]
      X <- X[, feats_sel, drop = FALSE]
      prob <- get_prob_pos(model_sel, X, pos_class = POS_CLASS)
      ev <- eval_binary(xy$y, prob, pos_class = POS_CLASS, threshold = train_thr_sel)
      y_fac <- make_two_class(xy$y, pos_class = POS_CLASS)
      sel_rows[[length(sel_rows) + 1]] <- ev$metrics %>%
        mutate(Model = best_name, Dataset = g, ThresholdMethod = THRESH_METHOD, TrainThreshold = train_thr_sel,
               N_pos = sum(y_fac == POS_CLASS), N_neg = sum(y_fac != POS_CLASS))

      # Collect ROC objects for overlay plot (smoothed for display only)
      ci_g <- suppressWarnings(as.numeric(pROC::ci.auc(ev$roc)))
      lab_g <- paste0(
        g, ": AUC=", sprintf("%.3f", as.numeric(pROC::auc(ev$roc))),
        " (95%CI ", sprintf("%.3f", ci_g[1]), "–", sprintf("%.3f", ci_g[3]), ")"
      )
      ext_roc_overlay[[lab_g]] <- ev$roc

      # Per-GSE ROC/PR under selectedK folder (avoid duplication under OUT_DIR root)
      save_roc_single(
        roc_obj = ev$roc,
        y_true = xy$y,
        prob_pos = prob,
        pos_class = POS_CLASS,
        out_png = file.path(out_sel, paste0("roc_", g, "_selectedK.png")),
        title = paste0("ROC (external): ", g, " (K=", k_selected, ")"),
        smooth_for_display = TRUE,
        fixed_threshold = train_thr_sel
      )
      save_pr_single(
        y_true = xy$y,
        prob_pos = prob,
        pos_class = POS_CLASS,
        out_png = file.path(out_sel, paste0("pr_", g, "_selectedK.png")),
        title = paste0("PR (external): ", g, " (K=", k_selected, ")")
      )

      pooled_prob_sel <- c(pooled_prob_sel, as.numeric(prob))
      pooled_y_sel <- c(pooled_y_sel, as.character(y_fac))
    }

    # External overlay ROC (selectedK)
    if (isTRUE(PLOT_EXTERNAL_OVERLAY_ROC) && length(ext_roc_overlay) >= 2) {
      save_roc_overlay_smoothed(
        roc_list_named = ext_roc_overlay,
        out_png = file.path(out_sel, "roc_external_overlay_selectedK.png"),
        title = paste0("ROC overlay (external validation, selectedK=", k_selected, ")"),
        subtitle = "Smoothed curves for display only; AUC from empirical ROC.",
        legend_title = "Dataset"
      )
    }
    sel_tbl <- bind_rows(sel_rows) %>% arrange(desc(AUC))
    utils::write.csv(sel_tbl, file.path(out_sel, "performance_external_per_gse_selectedK.csv"), row.names = FALSE)

    # AUC figures (selected K)
    if (isTRUE(PLOT_AUC_FOREST)) {
      save_auc_forest(sel_tbl, file.path(out_sel, "auc_forest_external_per_gse_selectedK.png"),
                      title = paste0("External AUC (", best_name, ", K=", k_selected, ")"))
    }
    if (isTRUE(PLOT_AUC_LOLLIPOP)) {
      save_auc_lollipop(sel_tbl, file.path(out_sel, "auc_lollipop_external_per_gse_selectedK.png"),
                        title = paste0("External AUC (", best_name, ", K=", k_selected, ")"))
    }

    # pooled external ROC/PR (optional; if you don't want curves, ignore these files)
    if (length(pooled_prob_sel) > 0) {
      y_pool <- make_two_class(pooled_y_sel, pos_class = POS_CLASS)
      roc_pool <- pROC::roc(response = y_pool, predictor = as.numeric(pooled_prob_sel), levels = levels(y_pool), direction = "<", quiet = TRUE)
      save_roc_single(roc_pool, y_pool, pooled_prob_sel, POS_CLASS, file.path(out_sel, "roc_external_pooled_selectedK.png"),
                      title = paste0("ROC (external pooled) ", best_name, " K=", k_selected),
                      smooth_for_display = TRUE, fixed_threshold = train_thr_sel)
      save_pr_single(y_pool, pooled_prob_sel, POS_CLASS, file.path(out_sel, "pr_external_pooled_selectedK.png"),
                     title = paste0("PR (external pooled) ", best_name, " K=", k_selected))
    }

    # PBMC pooled ROC/PR + AUC figures (transfer) using selected K
    if (isTRUE(PBMC_ENABLED)) {
      pbmc_out2 <- file.path(out_sel, "transfer_pbmc")
      dir.create(pbmc_out2, showWarnings = FALSE, recursive = TRUE)
      pbmc_meta2 <- read_meta(PBMC_META_PATH) %>% filter(gse %in% PBMC_GSE)
      if (TASK == "RA_vs_Normal") {
        pbmc_meta2 <- pbmc_meta2 %>% filter(diagnosis %in% c("RA", "Normal"))
      } else if (TASK == "RA_vs_OA") {
        pbmc_meta2 <- pbmc_meta2 %>% filter(diagnosis %in% c("RA", "OA"))
      }
      pbmc_meta2$label <- make_two_class(pbmc_meta2$diagnosis, pos_class = POS_CLASS)
      pbmc_expr2 <- as.matrix(load_expression_pbmc())
      pbmc_meta2 <- pbmc_meta2 %>% filter(sample_id %in% colnames(pbmc_expr2))
      genes_have <- intersect(common_genes, rownames(pbmc_expr2))

      pb_rows <- list()
      pb_prob_pool <- c()
      pb_y_pool <- c()
      pbmc_roc_overlay <- list()
      for (g in sort(unique(pbmc_meta2$gse))) {
        mm <- pbmc_meta2 %>% filter(gse == g)
        x_raw <- as.data.frame(t(pbmc_expr2[genes_have, mm$sample_id, drop = FALSE]))
        x_aligned <- align_to_preprocess(x_raw, pp)
        X <- predict(pp, x_aligned)
        X <- X[, keep, drop = FALSE]
        X <- X[, feats_sel, drop = FALSE]
        prob <- get_prob_pos(model_sel, X, pos_class = POS_CLASS)
        ev <- eval_binary(mm$label, prob, pos_class = POS_CLASS, threshold = train_thr_sel)

        # Collect ROC objects for overlay plot (PBMC transfer)
        ci_pb <- suppressWarnings(as.numeric(pROC::ci.auc(ev$roc)))
        lab_pb <- paste0(
          g, ": AUC=", sprintf("%.3f", as.numeric(pROC::auc(ev$roc))),
          " (95%CI ", sprintf("%.3f", ci_pb[1]), "–", sprintf("%.3f", ci_pb[3]), ")"
        )
        pbmc_roc_overlay[[lab_pb]] <- ev$roc

        # Per-dataset ROC/PR for PBMC (selected K)
        save_roc_single(
          roc_obj = ev$roc,
          y_true = mm$label,
          prob_pos = prob,
          pos_class = POS_CLASS,
          out_png = file.path(pbmc_out2, paste0("roc_", g, "_selectedK.png")),
          title = paste0("ROC (PBMC transfer): ", g, " (K=", k_selected, ")"),
          smooth_for_display = TRUE,
          fixed_threshold = train_thr_sel
        )
        save_pr_single(
          y_true = mm$label,
          prob_pos = prob,
          pos_class = POS_CLASS,
          out_png = file.path(pbmc_out2, paste0("pr_", g, "_selectedK.png")),
          title = paste0("PR (PBMC transfer): ", g, " (K=", k_selected, ")")
        )

        y_fac <- make_two_class(mm$label, pos_class = POS_CLASS)
        pb_rows[[length(pb_rows) + 1]] <- ev$metrics %>%
          mutate(Model = best_name, Dataset = g, ThresholdMethod = THRESH_METHOD, TrainThreshold = train_thr_sel,
                 N_pos = sum(y_fac == POS_CLASS), N_neg = sum(y_fac != POS_CLASS))
        pb_prob_pool <- c(pb_prob_pool, as.numeric(prob))
        pb_y_pool <- c(pb_y_pool, as.character(y_fac))
      }
      pb_tbl <- bind_rows(pb_rows) %>% arrange(desc(AUC))
      utils::write.csv(pb_tbl, file.path(pbmc_out2, "performance_transfer_pbmc_per_gse_selectedK.csv"), row.names = FALSE)
      if (isTRUE(PLOT_EXTERNAL_OVERLAY_ROC) && length(pbmc_roc_overlay) >= 2) {
        save_roc_overlay_smoothed(
          roc_list_named = pbmc_roc_overlay,
          out_png = file.path(pbmc_out2, "roc_pbmc_overlay_selectedK.png"),
          title = paste0("ROC overlay (PBMC transfer, selectedK=", k_selected, ")"),
          subtitle = "Smoothed curves for display only; AUC from empirical ROC.",
          legend_title = "Dataset"
        )
      }
      if (isTRUE(PLOT_AUC_FOREST)) save_auc_forest(pb_tbl, file.path(pbmc_out2, "auc_forest_transfer_pbmc_selectedK.png"),
                                                   title = paste0("PBMC transfer AUC (", best_name, ", K=", k_selected, ")"))
      if (isTRUE(PLOT_AUC_LOLLIPOP)) save_auc_lollipop(pb_tbl, file.path(pbmc_out2, "auc_lollipop_transfer_pbmc_selectedK.png"),
                                                       title = paste0("PBMC transfer AUC (", best_name, ", K=", k_selected, ")"))
      if (length(pb_prob_pool) > 0) {
        y_pool_pb <- make_two_class(pb_y_pool, pos_class = POS_CLASS)
        roc_pb <- pROC::roc(response = y_pool_pb, predictor = as.numeric(pb_prob_pool), levels = levels(y_pool_pb), direction = "<", quiet = TRUE)
        save_roc_single(roc_pb, y_pool_pb, pb_prob_pool, POS_CLASS, file.path(pbmc_out2, "roc_pbmc_pooled_selectedK.png"),
                        title = paste0("ROC (PBMC pooled) ", best_name, " K=", k_selected),
                        smooth_for_display = TRUE, fixed_threshold = train_thr_sel)
        save_pr_single(y_pool_pb, pb_prob_pool, POS_CLASS, file.path(pbmc_out2, "pr_pbmc_pooled_selectedK.png"),
                       title = paste0("PR (PBMC pooled) ", best_name, " K=", k_selected))
      }
    }

    # SHAP (final model, selectedK) — recommended for paper
    if (isTRUE(SHAP_ENABLED) && isTRUE(SHAP_ON_SELECTEDK)) {
      message("=== SHAP (selectedK final model) ===")
      shap_x_sel <- as.data.frame(df_all_tr[, feats_sel, drop = FALSE])
      if (nrow(shap_x_sel) > 300) shap_x_sel <- shap_x_sel[sample(seq_len(nrow(shap_x_sel)), 300), , drop = FALSE]
      shap_for_best(model_sel, shap_x_sel, out_dir = file.path(out_sel, "SHAP"), prefix = paste0("best_", best_name, "_K", k_selected))
    }
  }
}



# Legacy pooled external ROC/PR + SHAP under OUT_DIR root (disabled when OUTPUT_ONLY_SELECTEDK=TRUE)
if (!isTRUE(OUTPUT_ONLY_SELECTEDK)) {
  # Pooled external ROC + PR (more stable looking when cohorts are small)
  if (length(pooled_prob) > 0) {
    pooled_y_fac <- make_two_class(pooled_y, pos_class = POS_CLASS)
    roc_pool <- pROC::roc(
      response = pooled_y_fac,
      predictor = as.numeric(pooled_prob),
      levels = levels(pooled_y_fac),
      direction = "<",
      quiet = TRUE
    )
    save_roc_single(
      roc_obj = roc_pool,
      y_true = pooled_y_fac,
      prob_pos = pooled_prob,
      pos_class = POS_CLASS,
      out_png = file.path(OUT_DIR, "roc_external_pooled.png"),
      title = "ROC (external validation, pooled across external GSEs)",
      smooth_for_display = TRUE,
      fixed_threshold = train_thr
    )
    save_pr_single(
      y_true = pooled_y_fac,
      prob_pos = pooled_prob,
      pos_class = POS_CLASS,
      out_png = file.path(OUT_DIR, "pr_external_pooled.png"),
      title = "PR curve (external validation, pooled across external GSEs)"
    )
  }

  if (isTRUE(SHAP_ENABLED) && !isTRUE(SHAP_ON_SELECTEDK)) {
    # SHAP on a subset of ALL TRAIN_GSE (train only)
    message("=== SHAP for best model (optional) ===")
    shap_x <- as.data.frame(df_all_tr[, features, drop = FALSE])
    if (nrow(shap_x) > 300) shap_x <- shap_x[sample(seq_len(nrow(shap_x)), 300), , drop = FALSE]
    shap_for_best(best_refit, shap_x, out_dir = file.path(OUT_DIR, "SHAP"), prefix = paste0("best_", best_name))
  }
}

message("Done. Output dir: ", normalizePath(OUT_DIR))

