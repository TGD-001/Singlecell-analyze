library(Seurat)
library(ggplot2)
library(dplyr) 

outfolder <- "./R/R_04_same_time_28_DEG/"
dir.create(outfolder, recursive = TRUE)  # 确保输出文件夹存在

# 1. 读取Seurat对象，提取**唯一的细胞类型列表**
seurat_obj <- readRDS("./R/R_01_GS_combin/G&S_integration_annotation.rds")
seurat_obj$celltype.group <- paste(seurat_obj$new_celltype,seurat_obj$group,sep = "_")

unique_celltypes <- unique(seurat_obj$new_celltype)  # 去重，得到所有细胞类型

cell_count <- table(seurat_obj@meta.data$celltype.group)
print(cell_count)

# 2. 一次性预处理SCT数据（循环外执行）
seurat_obj <- PrepSCTFindMarkers(seurat_obj)

# 3. 生成"细胞类型_处理组"的组合列
Idents(seurat_obj) <- "celltype.group"

# 4. 循环唯一的细胞类型（而非每个细胞）
for (celltype in unique_celltypes) {
  # 定义分组标识
  ident1 <- paste0(celltype, "_G28")
  ident2 <- paste0(celltype, "_S28")
  
  # 检查分组是否存在（避免报错）
  if (!all(c(ident1, ident2) %in% levels(seurat_obj))) {
    message(paste("分组", ident1, "/", ident2, "不存在，跳过"))
    next
  }
  
  # 找差异基因
  markers <- FindMarkers(
    seurat_obj, 
    ident.1 = ident1, ident.2 = ident2, 
    verbose = FALSE
  )
  
  # 筛选：显著差异（p_val_adj<0.05）+ 表达比例 + 倍数变化
  up_regulated <- markers[
    markers$avg_log2FC > 0.25 & 
    markers$pct.1 > 0.1 & 
    markers$p_val_adj < 0.05, 
  ] %>% arrange(desc(avg_log2FC)) # 降序排序

  down_regulated <- markers[
    markers$avg_log2FC < -0.25 & 
    markers$pct.2 > 0.1 & 
    markers$p_val_adj < 0.05, 
  ] %>% arrange(avg_log2FC) # 升序排序（avg_log2FC越小越靠前）
  
  # 保存结果
  if (nrow(up_regulated) > 0) {
    write.table(
      up_regulated, 
      file = paste0(outfolder, "up_", celltype, "_G28_S28_degs.tsv"),
      sep = "\t", row.names = TRUE, quote = FALSE
    )
  }
  if (nrow(down_regulated) > 0) {
    write.table(
      down_regulated, 
      file = paste0(outfolder, "down_", celltype, "_G28_S28_degs.tsv"),
      sep = "\t", row.names = TRUE, quote = FALSE
    )
  }
}
