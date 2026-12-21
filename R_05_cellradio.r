library(scproportion)
library(Seurat)
library(ggplot2)

outfolder <-"./R/R_02_Integration/"

seurat_obj <- readRDS("./R/R_02_Integration/integration_annotation.rds")

# 标准检测（平衡灵敏度和特异性）,结合样本量信息，适合组间比较
p_standard <- plot_cluster_proportion(seurat_obj,
                                     outlier_method = "error_bar",
                                     outlier_threshold = 2,
                                     outlier_color = "red")
# 严格检测（高可信度异常）,IQR 方法（四分位距法）,   适用于非正态分布数据
p_strict <- plot_cluster_proportion(seurat_obj,
                                   outlier_method = "iqr",
                                   outlier_threshold = 3,
                                   outlier_color = "darkred")

ggsave(paste0(outfolder,"cell_proportion_standard.pdf"), p_standard, width = 12, height = 8)
ggsave(paste0(outfolder,"cell_proportion_strict.pdf"), p_strict, width = 12, height = 8)

