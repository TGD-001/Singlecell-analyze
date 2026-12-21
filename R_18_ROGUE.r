library(ROGUE)
library(Seurat)
library(tidyverse)
library(ggplot2)

outfolder <- "/histor/wangxh/tangguodong/singlecell/data/GS_combin/R/R_ROGUE/"

seurat_obj <- readRDS("/histor/wangxh/tangguodong/singlecell/data/GS_combin/R/R_01_GS_combin/G&S_integration_annotation.rds")
expr <- GetAssayData(seurat_obj, assay = "SCT", layer = "counts")
expr <- as.matrix(expr)
label <- seurat_obj@meta.data

expr <- matr.filter(expr, min.genes = 10, min.cell = 10)
ent.res <- SE_fun(expr)
p <-  SEplot(ent.res)
ggsave(paste0(outfolder,"ent.res.pdf"), p, width = 15, height = 8)

rogue.res <- rogue(expr, labels = label$new_celltype, samples = label$orig.ident, platform = 'UMI', span = 0.6)
write.table(rogue.res, file = paste0(outfolder,"rogue.res.tsv"), sep = "\t", row.names = TRUE, quote = FALSE)

p <- rogue.boxplot(rogue.res) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(paste0(outfolder,"rogue.boxplot.pdf"), p, width = 15, height = 8)






