library(Seurat) 
library(tidyverse)
library(dplyr)
library(patchwork)

outfolder <-"./R/R_08_cell_identity/"

object.combined <- readRDS("./R/R_02_Integration/integration_annotation.rds")
seurat_obj<- subset(object.combined, subset = group %in% c("S21"))
unique_celltypes <- unique(seurat_obj$celltype)
unique_celltypes <- setdiff(unique_celltypes, c("double1", "double2"))

DefaultAssay(seurat_obj) <- "RNA"
seurat_obj <- JoinLayers(seurat_obj)
seurat_obj <- NormalizeData(seurat_obj)
Idents(seurat_obj) <- "celltype"
markers <- FindAllMarkers(seurat_obj, only.pos = TRUE)

write.table(markers[markers$p_val_adj <= 0.05 & markers$avg_log2FC > 0.5 & markers$pct.1 > 0.1,],
 file = paste0(outfolder,"S21_markers.xls") , sep = "\t", col.names = TRUE, row.names = F, quote = F)

# 初始化一个空列表，用来存放所有图
plot_list <- list()

for (subcell in unique_celltypes) {
    target_cells <- subset(object.combined, subset = celltype %in% c(subcell))
    top30_markers <- markers %>%
    filter(cluster == subcell) %>%  # 筛选Plasma的行
    arrange(desc(avg_log2FC)) %>%     # 按avg_log2FC从高到低排序
    slice_head(n = 30) %>%            # 取前50行
    pull(gene)                        # 提取gene列

    target_cells <- AddModuleScore(target_cells,features= list(top30_markers),ctrl=100, name=paste0(subcell,"_top30_markers"))
    #target_cells <- AddModuleScore(target_cells,features= list(top30_markers),ctrl=100,nbin = 10, name=paste0(subcell,"_top30_markers"))
    p <- VlnPlot(target_cells,features = paste0(subcell,"_top30_markers1"), pt.size = 0,group.by = "group")
    ggsave(paste0(outfolder, subcell, "_genesore.pdf"), p, width = 12, height = 8)
    plot_list[[subcell]] <- p
}

new_levels <- c("Myocyte", "Myocyte_Pnpla8+", "MTJ", "NMJ", "Adipocyte", "Tracheal","Glial","Prohemocyte","oenocytoids","Plasma","Plasma_Ten-m+")
plot_list <- plot_list[new_levels]

combined_plot <- wrap_plots(plot_list, ncol = 4) +
  plot_annotation(title = "AddModuleScore") &  # 用 & 表示对所有子图生效
  theme(
    plot.title = element_text(size = 10, face = "bold"),  # 调整子图标题大小
    axis.title = element_text(size = 9),
    axis.text = element_text(size = 8),
    legend.text = element_text(size = 7),  # 缩小图例文字
    legend.title = element_text(size = 8)
  )

ggsave(paste0(outfolder,"all_cell_genesore.png"), combined_plot, width = 20, height = 18, dpi = 300)
