library(Seurat)

outfolder <-"./R/R_02_Integration/"
cluster <- c("1")

seurat_obj <- readRDS("./R/R_02_Integration/integration_SCT_CCA.rds")
target_cells <- subset(seurat_obj, subset = seurat_clusters %in% c(cluster))
Idents(target_cells)<- target_cells$orig.ident
av.exp<- AverageExpression(target_cells)$SCT

write.table(av.exp,file = paste0(outfolder,"muscle_bulk_exp.tsv"),sep = "\t", row.names = TRUE, quote = FALSE)

