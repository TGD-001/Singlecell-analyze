library(Seurat)
library(dplyr)
library(ggplot2)
library(clustree)

dim_range <- 1:5
resolution_arg = 0.2
outfolder <-"./R/R_06_subcell/"
subcell <- "muscle"

seurat_obj <- readRDS("./R/R_02_Integration/integration_annotation.rds")
sub_cells <- subset(seurat_obj, subset = celltype %in% c("Myocyte","Myocyte_Pnpla8+"))

target_cells <- sub_cells
DefaultAssay(target_cells) <- "RNA"
target_cells <- SCTransform(target_cells)
target_cells <- RunPCA(target_cells)

target_cells <- FindNeighbors(target_cells, reduction = "pca", dims = dim_range)
#聚类树
for (res in c(0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1)) {
  target_cells <- FindClusters(target_cells, graph.name = "SCT_snn", resolution = res, algorithm = 1)
  }
p2_tree <- clustree(target_cells@meta.data,  prefix = "SCT_snn_res.")
pdf(paste0(outfolder,subcell, "_tree.pdf"), width = 12, height = 10)
print(p2_tree)
dev.off()

target_cells <- FindClusters(target_cells, resolution = resolution_arg)
target_cells <- RunUMAP(target_cells, dims = dim_range, reduction = "pca")

#合并muscle的1、2cluster
#target_cells$seurat_clusters[target_cells$seurat_clusters == "2"] <- "1"
#Idents(target_cells) <- "seurat_clusters"

p <- DimPlot(target_cells, reduction = "umap", label = TRUE, pt.size = 1)
ggsave(paste0(outfolder, subcell, "_cluster.pdf"), p, width = 12, height = 8)
p <- DimPlot(target_cells, reduction = "umap", label=TRUE, split.by = "orig.ident", ncol = 3, pt.size = 1)
ggsave(paste0(outfolder,subcell, "_orig_split.pdf"), p, width = 12, height = 8)
p <- DimPlot(target_cells, reduction = "umap", label=TRUE, split.by = "celltype", ncol = 3, pt.size = 1)
ggsave(paste0(outfolder,subcell, "_celltype_split.pdf"), p, width = 12, height = 8)
p <- DimPlot(target_cells, reduction = "umap", group.by = "celltype", label = TRUE, pt.size = 1)
ggsave(paste0(outfolder,subcell, "_celltype.pdf"), p, width = 12, height = 8)
p <- DimPlot(target_cells, reduction = "umap", group.by = "orig.ident", label = TRUE, pt.size = 1)
ggsave(paste0(outfolder,subcell, "_orig.pdf"), p, width = 12, height = 8)

target_cells <- PrepSCTFindMarkers(target_cells)
All_markers <- FindAllMarkers(target_cells, assay = "SCT", only.pos = TRUE)
write.table(All_markers[All_markers$p_val_adj <= 0.05 & All_markers$avg_log2FC > 0.5 & All_markers$pct.1 > 0.1,],
 file = paste0(outfolder,subcell,"_all_markers.xls") , sep = "\t", col.names = TRUE, row.names = F, quote = F)

saveRDS(target_cells, file = paste0(outfolder,subcell, "SCT.rds"))

