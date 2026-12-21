library(Seurat)
library(ggplot2)
library(pheatmap) # 绘制热图核心包
library(RColorBrewer) # 配色辅助
library(tidyverse)

#伪bulk基因表达热图

outfolder <- "./R/R_07_DEG/subcell_deg/"
infolder <- "./R/R_07_DEG/"
seurat_obj <- readRDS("./R/R_02_Integration/integration_annotation.rds")
unique_subcells <- unique(seurat_obj$celltype)
all_genes <- rownames(seurat_obj[["RNA"]])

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
  up_28_21_file <- paste0(infolder, "up_", subcell, "_28_21_degs.tsv")
  up_28_14_file <- paste0(infolder, "up_", subcell, "_28_14_degs.tsv")  

  down_21_14_file <- paste0(infolder, "down_", subcell, "_21_14_degs.tsv")
  down_28_21_file <- paste0(infolder, "down_", subcell, "_28_21_degs.tsv")
  down_28_14_file <- paste0(infolder, "down_", subcell, "_28_14_degs.tsv")

  up_21_14_degs <- read_degs_rownames(up_21_14_file)
  up_28_21_degs <- read_degs_rownames(up_28_21_file)
  up_28_14_degs <- read_degs_rownames(up_28_14_file)  
 
  down_21_14_degs <- read_degs_rownames(down_21_14_file)
  down_28_21_degs <- read_degs_rownames(down_28_21_file)
  down_28_14_degs <- read_degs_rownames(down_28_14_file) 

  stable_21_14_genes <- setdiff(all_genes,Reduce(union, list(up_21_14_degs,down_21_14_degs)))
  stable_28_21_genes <- setdiff(all_genes,Reduce(union, list(up_28_21_degs,down_28_21_degs)))

  up_up_genes <- intersect(up_21_14_degs,up_28_21_degs)
  up_stable_genes <- intersect(up_21_14_degs,stable_28_21_genes)
  up_down_genes <- intersect(up_21_14_degs,down_28_21_degs)
  small_up_genes <- Reduce(intersect, list(stable_21_14_genes, stable_28_21_genes, up_28_14_degs))

  stable_up_genes <- intersect(stable_21_14_genes,up_28_21_degs)
  stable_down_genes <- intersect(stable_21_14_genes,down_28_21_degs)
  
  down_up_genes <- intersect(down_21_14_degs,up_28_21_degs)
  down_stable_genes <- intersect(down_21_14_degs,stable_28_21_genes)
  down_down_genes <- intersect(down_21_14_degs,down_28_21_degs)
  small_down_genes <- Reduce(intersect, list(stable_21_14_genes, stable_28_21_genes, down_28_14_degs))

  gene_sets <- list(
  "up_up"          = up_up_genes,
  "up_stable"      = up_stable_genes,
  "stable_up"      = stable_up_genes,
  "small_up"       = small_up_genes,
  "down_down"      = down_down_genes,
  "down_stable"    = down_stable_genes,
  "stable_down"    = stable_down_genes,
  "small_down"     = small_down_genes,
  "up_down"        = up_down_genes,
  "down_up"        = down_up_genes
  )  

  # 2. 转换为带来源注释的数据框
  annotated_genes <- map_dfr(gene_sets, ~tibble(gene = .x), .id = "source")

  # 3. 保存为 TSV 文件（方便后续用 Excel/GraphPad 打开）
  write.table(annotated_genes,paste0(outfolder,subcell, "_merged_genes.xlsx"), row.names = FALSE,sep = "\t",quote = FALSE)
  merged_genes <- c(up_up_genes,up_stable_genes, stable_up_genes,small_up_genes, down_down_genes,down_stable_genes,stable_down_genes,small_down_genes, up_down_genes,down_up_genes)  
  print(paste0("各集合并集元素个数是：",length(merged_genes)))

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

 


