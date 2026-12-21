library(Seurat)
library(ggplot2)
library(pheatmap) # 绘制热图核心包
library(RColorBrewer) # 配色辅助
library(tidyverse)

#细胞级别的基因表达热图

outfolder <- "./R/R_07_DEG/subcell_deg/celltype_pattern/"
infolder <- "./R/R_07_DEG/subcell_deg/"
seurat_obj <- readRDS("./R/R_02_Integration/integration_annotation.rds")
unique_subcells <- unique(seurat_obj$celltype

cell_degs <- list()

for (subcell in unique_subcells) {
  file_path<- paste0(infolder,subcell,"_merged_genes.csv")  
  degs <- read.delim(file_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE) 
  filtered_rows <- degs[degs[, 1] %in% c("up_up", "up_stable"), ]
  gene_list <- filtered_rows[, 2]
  cell_degs[[subcell]] <- gene_list
}

  expr_matrix <- GetAssayData(sc.target, slot = "data")[merged_genes, ]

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

  color_pal <- colorRampPalette(brewer.pal(9, "Reds"))(100)
  
   # 2. 可选：行标准化（便于可视化）
  expr_mean_matrix_scaled <- t(scale(t(expr_mean_matrix)))
  expr_mean_matrix_scaled[is.na(expr_mean_matrix_scaled) | is.infinite(expr_mean_matrix_scaled)] <- 0

  color_pal <- colorRampPalette(brewer.pal(9, "Reds"))(100)

  # 为每个基因标记来源集合
  gene_sets <- list(up_up_genes = up_up_genes, up_stable_genes = up_stable_genes, stable_up_genes = stable_up_genes,small_up_genes = small_up_genes, down_down_genes = down_down_genes, down_stable_genes = down_stable_genes,stable_down_genes = stable_down_genes,small_down_genes = small_down_genes, up_down_genes = up_down_genes, down_up_genes = down_up_genes)

  gene_source <- character(length(merged_genes))
  for (set_name in names(gene_sets)) {
    genes_in_set <- gene_sets[[set_name]]
    gene_source[merged_genes %in% genes_in_set] <- set_name
   }

  # 构建行注释数据框
  row_annot <- data.frame(exp_pattern = gene_source)
  rownames(row_annot) <- merged_genes

  # 绘制热图（按处理均值，无细胞异质性干扰）
  p <- pheatmap(
  mat = expr_mean_matrix_scaled,
  color = color_pal,
  show_colnames = TRUE,
  show_rownames = FALSE,
  main = paste(subcell, "Average Expression Heatmap of DEGs"),
  fontsize_row = 10,
  fontsize_col = 12,
  fontsize = 10,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  border_color = NA,
  angle_col = 315,
  # 新增：添加行注释
  annotation_row = row_annot,
  # 可选：自定义注释的配色
  annotation_colors = list(exp_pattern = c(up_up_genes = "#E64B35", up_stable_genes = "#3C5488",stable_up_genes = "#4DBBD5",small_up_genes = "#A1C9F4",
    down_down_genes = "#8491B4", down_stable_genes = "#DC0000",stable_down_genes = "#F39B7F",small_down_genes = "#008080", up_down_genes = "#7E6148",down_up_genes = "#B09C85")))
   ggsave(paste0(outfolder,subcell,"_all_DEG.pdf"), p, width = 12, height = 8)
}










