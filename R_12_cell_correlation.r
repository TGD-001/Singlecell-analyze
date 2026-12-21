library(Seurat)
library(ggplot2)

outfolder <-"./R/R_06_subcell/"
group_name <- "G14"

seurat_obj <- readRDS("./R/R_02_Integration/integration_annotation.rds")
target_cells <- subset(seurat_obj, subset = group %in% c(group_name))
Idents(target_cells)<- target_cells$celltype
av.exp<- AverageExpression(target_cells)$SCT

features=VariableFeatures(seurat_obj)
av.exp<- av.exp[which(row.names(av.exp)%in% features),]
av.exp <- as.matrix(av.exp)
av.exp <- cor(av.exp, method = "spearman")

# 只替换第一个 "-" 为 "_"（关键！）
colnames(av.exp) <- sub("-", "_", colnames(av.exp))
rownames(av.exp) <- sub("-", "_", rownames(av.exp))

original_order <- c("Myocyte", "Myocyte_Pnpla8+", "MTJ", "NMJ", "Adipocyte", "Tracheal","Glial","Prohemocyte","oenocytoids","oenocytoids_COMP+","Plasma","Plasma_Ten-m+","Plasma_GRP+","Plasma_tbx1-a+")
av.exp <- av.exp[original_order, original_order]

# 绘制热图，关闭聚类并固定顺序
p <- pheatmap::pheatmap(
  av.exp,
  cluster_rows = FALSE,   # 关闭行聚类
  cluster_cols = FALSE,   # 关闭列聚类
  treeheight_row = 0,     # 隐藏行聚类树
  treeheight_col = 0,     # 隐藏列聚类树
  labels_row = original_order,  # 按原始顺序显示行名
  labels_col = original_order,  # 按原始顺序显示列名
  color = rev(RColorBrewer::brewer.pal(n = 10, name = "RdBu")),
  display_numbers = TRUE, # 可选：显示相关系数数值
  number_color = "black"  # 数值颜色
)
ggsave(paste0(outfolder, group_name, "cell_correlation.pdf"), p, width = 12, height = 8)

