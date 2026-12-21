library(Seurat)
library(tidyverse)
library(dplyr)
library(tidyr)
library(ggplot2)
library(clustree)
library(presto)

outfolder <-"./R/R_O3_findmarker/"
object.combined <- readRDS("R/R_02_Integration/integration_SCT_CCA.rds")
object.combined <- PrepSCTFindMarkers(object.combined)
FM.markers <- FindAllMarkers(object.combined, only.pos = TRUE)
All_markers <- FM.markers %>% group_by(cluster)
write.table(All_markers[All_markers$p_val_adj <= 0.05 & All_markers$avg_log2FC > 0.5 & All_markers$pct.1 > 0.1,],
 file = paste0(outfolder,"all_markers.xls") , sep = "\t", col.names = TRUE, row.names = F, quote = F)
#肌肉细胞之间比较
target_cluster_list <- c(1, 5)
for (single_cluster in target_cluster_list) {
  # 步骤1：提取当前目标簇之外的所有剩余cluster（自动生成对比组）
  compare_clusters <- setdiff(target_cluster_list, single_cluster)
  # 步骤3：核心——运行FindMarkers（单个簇 vs 多个簇组合）
  markers <- FindMarkers( object = object.combined, ident.1 = single_cluster, ident.2 = compare_clusters, only.pos = TRUE, verbose = FALSE)%>% arrange(desc(avg_log2FC))

  write.table(markers[markers$p_val_adj <= 0.05 & markers$avg_log2FC > 0.5 & markers$pct.1 > 0.1,],
 file = paste0(outfolder,"cluster", single_cluster,"_markers.xls") , sep = "\t", col.names = TRUE, row.names = TRUE, quote = F)
}




#血淋巴cluster之间的比较
target_cluster_list <- c(0, 2, 3, 6, 9, 10, 13)
for (single_cluster in target_cluster_list) {
  # 步骤1：提取当前目标簇之外的所有剩余cluster（自动生成对比组）
  compare_clusters <- setdiff(target_cluster_list, single_cluster)
  # 步骤3：核心——运行FindMarkers（单个簇 vs 多个簇组合）
  markers <- FindMarkers( object = object.combined, ident.1 = single_cluster, ident.2 = compare_clusters, only.pos = TRUE, verbose = FALSE)%>% arrange(desc(avg_log2FC))
  
  write.table(markers[markers$p_val_adj <= 0.05 & markers$avg_log2FC > 0.5 & markers$pct.1 > 0.1,],
 file = paste0(outfolder,"cluster", single_cluster,"_markers.xls") , sep = "\t", col.names = TRUE, row.names = TRUE, quote = F)
}

