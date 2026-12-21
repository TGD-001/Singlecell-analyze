library(Seurat)
library(pheatmap) # 绘制热图核心包
library(RColorBrewer) # 配色辅助
library(ggplot2)

#各细胞类型各类型差异基因表达热图（自动聚类）

outfolder <- "./R/R_07_DEG/subcell_deg/"
infolder <- "./R/R_07_DEG/"
seurat_obj <- readRDS("./R/R_02_Integration/integration_annotation.rds")
unique_subcells <- unique(seurat_obj$celltype)

read_degs_rownames <- function(file_path) {
  if (file.exists(file_path)) {
    # 文件存在：读取并提取行名
    degs <- read.delim(file_path, sep = "\t", row.names = 1, check.names = FALSE)
    #degs <- degs[abs(degs$avg_log2FC) > 0.5, ]
    return(rownames(degs))
    } else {
    # 文件不存在：返回空向量
    message(paste("警告：文件不存在", file_path))
    return(character(0))  # 空字符向量
   }
}

for (subcell in unique_subcells) {
  sc.target <- subset(seurat_obj, subset = celltype %in% c(subcell))
  
  up_21_14_file <- paste0(infolder, "up_", subcell, "_21_14_degs.tsv")
  up_28_14_file <- paste0(infolder, "up_", subcell, "_28_14_degs.tsv")
  up_28_21_file <- paste0(infolder, "up_", subcell, "_28_21_degs.tsv")

  down_21_14_file <- paste0(infolder, "down_", subcell, "_21_14_degs.tsv")
  down_28_14_file <- paste0(infolder, "down_", subcell, "_28_14_degs.tsv")
  down_28_21_file <- paste0(infolder, "down_", subcell, "_28_21_degs.tsv")

  up_21_14_degs <- read_degs_rownames(up_21_14_file)
  up_28_14_degs <- read_degs_rownames(up_28_14_file)
  up_28_21_degs <- read_degs_rownames(up_28_21_file)

  down_21_14_degs <- read_degs_rownames(down_21_14_file)
  down_28_14_degs <- read_degs_rownames(down_28_14_file)
  down_28_21_degs <- read_degs_rownames(down_28_21_file)

  # 合并所有集合
  all_degs <- Reduce(union, list(up_21_14_degs, up_28_14_degs, up_28_21_degs, down_21_14_degs, down_28_14_degs,down_28_21_degs))

  # 查看总数量
  print(length(all_degs))
  
  expr_matrix <- GetAssayData(sc.target, slot = "data")[all_degs, ]
  
  # 1. 合并表达矩阵与处理信息，按处理分组计算均值
  # 先将表达矩阵转换为数据框，添加细胞ID列
  expr_df <- as.data.frame(t(expr_matrix)) # 转置为 细胞×基因
  expr_df$cell_id <- rownames(expr_df)
  
  meta_df <- sc.target@meta.data[, c("group"), drop = FALSE]
  meta_df$cell_id <- rownames(meta_df)  

  # 合并处理信息
  expr_df <- merge(expr_df, meta_df, by = "cell_id")
  
  # 按处理分组，计算每个基因的均值（基因×处理）
  expr_treatment_mean <- aggregate(. ~ group, data = expr_df[, -1], FUN = mean)
  # 整理为热图所需格式（行：基因，列：处理）
  expr_mean_matrix <- as.matrix(t(expr_treatment_mean[, -1]))
  colnames(expr_mean_matrix) <- expr_treatment_mean$group
  #rownames(expr_mean_matrix) <- all_degs

  # 2. 可选：行标准化（便于可视化）
  expr_mean_matrix_scaled <- t(scale(t(expr_mean_matrix)))
  expr_mean_matrix_scaled[is.na(expr_mean_matrix_scaled) | is.infinite(expr_mean_matrix_scaled)] <- 0

  color_pal <- colorRampPalette(brewer.pal(9, "RdBu")[9:1])(100) # 蓝红渐变（反向，高表达红色）

  # 绘制热图（按处理均值，无细胞异质性干扰）
  p <- pheatmap(
   mat = expr_mean_matrix_scaled, # 处理均值标准化矩阵（基因×处理）
   color = color_pal,
   show_colnames = TRUE, # 显示处理名称（核心，三种处理）
   show_rownames = FALSE, # 显示基因名
   main = paste(subcell,"DEG的平均表达热图"),
   fontsize_row = 10,
   fontsize_col = 12,
   fontsize = 10,
   cluster_rows = TRUE,
   cluster_cols = FALSE, # 处理列不聚类，保持固定顺序
   border_color = NA,
  )
  ggsave(paste0(outfolder,subcell,"_all_DEG.pdf"), p, width = 12, height = 8)
}















