# RA-Bioinformatics-Pipeline: From Bulk to Single-Cell Analysis

这是一个用于类风湿性关节炎（Rheumatoid Arthritis, RA）研究的综合生物信息学分析工作流。该项目集成了大批量转录组（Bulk RNA-seq）的批次校正、机器学习诊断模型构建，以及单细胞转录组（scRNA-seq）的细胞通讯与拟时序分析。

## 项目结构

本仓库包含以下核心分析模块：

1.  **批次效应处理 (`03-model-1-combat.R`)**
    * 使用 `sva (ComBat)` 算法校正多中心数据集间的批次效应。
    * 执行 PCA 可视化评估校正效果。
    * 对表达矩阵进行分位数归一化处理。

2.  **机器学习诊断模型 (`03-model-2-diagnosis_synovial_ml.R`)**
    * 构建 RA vs Normal 的滑膜组织诊断模型。
    * 涵盖多种算法：ElasticNet, RF, SVM, XGBoost, NeuralNet 等。
    * 包含外部验证集评估（ROC-AUC, PR-AUC）及 SHAP 解释性分析。

3.  **单细胞细胞通讯分析 (`step4_cellchat.R`)**
    * 基于 `CellChat` 构建 RA 与健康对照（HC）组的细胞互作网络。
    * 识别关键的配体-受体对及信号通路改变。

4.  **单细胞拟时序分析 (`step5_monocle2.R`)**
    * 使用 `Monocle2` 对特定细胞群（如成纤维细胞、血管细胞）进行分化轨迹重建。
    * 包含针对新版 `igraph` 的兼容性修复补丁。

## 运行环境

### 软件要求
- R 版本 >= 4.0.0
- 建议使用 RStudio 运行

### 数据准备
- 请确保数据路径与脚本中的 `readRDS` 或 `load` 路径一致。
- 部分脚本涉及特定的公共数据集（如 GSE89408 等）。

## 使用指南

1. **克隆仓库**:
   ```bash
   git clone [https://github.com/YourUsername/YourRepoName.git](https://github.com/YourUsername/YourRepoName.git)