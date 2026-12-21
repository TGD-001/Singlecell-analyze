install.packages("Cairo", repos = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/")
q()
install.packages(c("ggrastr", "blme"), repos = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/")
q()
library(Seurat)
library(ggplot2)
library(MetaNeighbor)
library(SingleCellExperiment)
library(dplyr)
library(qs)
seurat_obj <- qread("./R/R_01_GS_combin/G&S_integration_annotation.qs")
seurat_obj <- qread("./R/R_01_GS_combin/G&S_integration_annotation.qs")
seurat_obj <- qread("/histor/wangxh/tangguodong/singlecell/data/GS_combin.bak/R/R_01_GS_combin/G&S_integration_annotation.qs")
DefaultAssay(seurat_obj) <- 'SCT'
Idents(seurat_obj)
Idents(seurat_obj) <- seurat_obj@meta.data$new_celltype
table(Idents(seurat_obj))
exprs_lo <- GetAssayData(seurat_obj)
meta_lo <- seurat_obj@meta.data
new_colData <- data.frame(
  study_id = c(rep('locust', ncol(exprs_lo)), cell_type = c(Idents(seurat_obj))


)
new_colData <- data.frame(
  study_id = c(rep('locust', ncol(exprs_lo))),
  cell_type = c(Idents(seurat_obj))
)
sce_combined <- SingleCellExperiment(assays = list(RNA = exprs_lo), colData = new_colData)

sce_combined

var_genes <- variableGenes(dat = sce_combined, exp_labels = sce_combined$study_id)

celltype_NV <- MetaNeighborUS(var_genes = var_genes,
                              dat = sce_combined,
                              study_id = sce_combined$study_id,
                              cell_type = sce_combined$cell_type,
                              fast_version = TRUE)
head(celltype_NV)
getwd()
setwd("/histor/wangxh/tangguodong/singlecell/data/GS_combin.bak/")
getwd()
png("heatmap_integrated_3.png", width = 24, height = 24, units = "in", res = 300)
plotHeatmapPretrained(aurocs = celltype_NV, cex = 1.5, margins = c(25, 25))
dev.off()

plotHeatmapPretrained(aurocs = celltype_NV, cex = 1.5, margins = c(25, 25))
plotHeatmapPretrained(aurocs = celltype_NV, cex = 1, margins = c(25, 25))
plotHeatmap(celltype_NV,cex=0.5)
help(plotHeatmap)
library(pheatmap)
pheatmap(celltype_NV, 
         cluster_rows = TRUE,    # 开启左侧的行聚类树
         cluster_cols = TRUE,    # 开启上方的列聚类树
         treeheight_row = 50,    # 调整左侧树的高度
         treeheight_col = 50,    # 调整上方树的高度
         fontsize = 12,          # 调整字体大小
         main = "NULL")  
plotHeatmap(celltype_NV,cex=1)
help(plotHeatmap)
library(ComplexHeatmap)
Heatmap(celltype_NV, 
        name = "AUROC",              # 图例名称
        cluster_rows = TRUE,         # 行聚类
        cluster_columns = TRUE,      # 列聚类
        row_dend_side = "left",      # 行聚类树放左边 (默认)
        column_dend_side = "top",    # 列聚类树放上方 (默认)
        row_names_side = "right",    # 行名放右边 (和你的原图一致)
        column_names_side = "bottom")
plotHeatmap(celltype_NV,cex=1)
plotHeatmap(celltype_NV,cex=0.8)
q()
savehistory()
savehistory(file = "MetaNeighbor_history.R")
