library(Seurat)
library(slingshot)
library(SingleCellExperiment)
library(tidyverse)
library(ggplot2)
library(qs)
library(RColorBrewer)   # 配色方案（轨迹/细胞类型着色）
library(ggsci)        # 科研级配色（如npg、jco等）
library(ggpubr)      

outfolder <-"/histor/wangxh/tangguodong/singlecell/data/GS_combin.bak/R/R_11_slingshot/"
celltype <- "Prohemocyte_Plasma"
start.cluster <- "4"

seurat_obj <- qread("/histor/wangxh/tangguodong/singlecell/data/GS_combin.bak/R/R_06_subcell/Prohemocyte_Plasma.qs")
#seurat_obj <- JoinLayers(seurat_obj)

p <- DimPlot(seurat_obj, reduction = "umap", label = TRUE, pt.size = 1)
ggsave(paste0(outfolder, celltype,"_UMAP.pdf"), p, width = 12, height = 8)

p <- DimPlot(seurat_obj, reduction = "umap", group.by = "new_celltype", label = TRUE, pt.size = 1)
ggsave(paste0(outfolder, celltype,"_celltype_UMAP.pdf"), p, width = 12, height = 8)


subExperiment <- as.SingleCellExperiment(seurat_obj, assay = "RNA")
sling <- slingshot(subExperiment,
  clusterLabels = "seurat_clusters",       # 基于细胞类型推断轨迹（也可直接用细胞ID）
  reducedDim = "UMAP",            # 基于UMAP结果（tSNE也可，UMAP更保留全局结构）
  start.clus = start.cluster,   # 【重要】根据先验知识指定起点（如干/祖细胞）
  end.clus = NULL                # 不指定终点，让算法自动识别（多分支时常用）
)

SlingshotDataSet(sling)

pdf(file = paste0(outfolder,celltype, "_Pseudotime_UMAP.pdf"), width = 6, height = 5)
# 2. 在这里运行你截图里的所有绘图代码
colors <- colorRampPalette(brewer.pal(11, "Spectral")[-6])(100)
plotcol <- colors[cut(sling$slingPseudotime_1, breaks = 100)]
plotcol[is.na(plotcol)] <- "grey"
plot(
  reducedDims(sling)$UMAP,
  col = plotcol,
  pch = 15,
  asp = 1
)
lines(SlingshotDataSet(sling), lwd = 2, col = brewer.pal(9, "Set1"))
legend(
  "left",
  legend = "Lineage1 (Pseudotime)",
  col = unique(brewer.pal(6, "Set1")),
  inset = 0.8,
  pch = 16
)
dev.off()

sling@colData %>% colnames() %>% grep(pattern = "^sling", x = ., value = TRUE) -> slingshot_res_colnames
slingshot_res_colnames
for (cn in slingshot_res_colnames) {
 seurat_obj[[cn]] <- sling@colData[, cn]
}

qsave(seurat_obj,paste0(outfolder,celltype,"_seurat_sling.qs"))
qsave(sling,paste0(outfolder,celltype,"_sling.qs"))















