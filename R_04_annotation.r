library(Seurat)
library(ggplot2)

outfolder <-"./R/R_02_Integration/"
seurat_obj <- readRDS("./R/R_02_Integration/integration_SCT_CCA.rds")
# 1. 获取当前的聚类结果（比如分辨率resolution = 0.2时的结果）
cluster_ids <- seurat_obj@meta.data$SCT_snn_res.0.2
# 2. 创建一个命名字符向量，将每个聚类编号映射到具体的细胞类型
cluster_to_celltype <- c(
  "0" = "Plasma", 
  "1" = "Myocyte", 
  "2" = "oenocytoids",
  "3" = "oenocytoids_COMP+", 
  "4" = "Adipocyte", 
  "5" = "Myocyte_Pnpla8+",
  "6" = "Plasma_Ten-m+", 
  "7" = "Tracheal", 
  "8" = "MTJ",
  "9" = "Prohemocyte", 
  "10" = "Plasma_GRP+",
  "11" = "Glial", 
  "12" = "NMJ",
  "13" = "Plasma_tbx1-a+"
)
# 将聚类编号映射为细胞类型，并添加到元数据中
seurat_obj@meta.data$celltype <- cluster_to_celltype[as.character(cluster_ids)]
# 将新创建的细胞类型列设置为默认标识
Idents(seurat_obj) <- seurat_obj@meta.data$celltype
# 验证结果
print(table(seurat_obj@meta.data$celltype))
#画图展示
pdf(paste0(outfolder, "Dimplot_inte_annot_umap.pdf"), width = 20, height = 15)
p1 <- DimPlot(seurat_obj, reduction = "umap", label = TRUE, pt.size = 1) +ggtitle("UMAP Integration annotation")+
  theme(plot.title = element_text(size = 20),  # 调整图标题字体大小
        axis.title = element_text(size = 16),  # 调整坐标轴标题字体大小
        legend.text = element_text(size = 12), # 图例文字大小
        axis.text = element_text(size = 14))   # 调整坐标轴刻度标签字体
print(p1)
dev.off()

saveRDS(seurat_obj, file = paste0(outfolder, "integration_annotation.rds"))
