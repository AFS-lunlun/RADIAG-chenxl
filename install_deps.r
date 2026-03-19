# 自动安装脚本
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

cran_packages <- c("tidyverse", "caret", "randomForest", "xgboost", "pROC", 
                   "e1071", "gbm", "reshape2", "patchwork", "ggsci", "viridis", "igraph")

bioc_packages <- c("limma", "edgeR", "sva", "preprocessCore", "GEOquery", 
                   "ComplexHeatmap", "circlize", "Seurat")

install.packages(cran_packages)
BiocManager::install(bioc_packages)

# 特殊包安装
if (!require("CellChat")) devtools::install_github("sqjin/CellChat")
if (!require("monocle")) BiocManager::install("monocle")